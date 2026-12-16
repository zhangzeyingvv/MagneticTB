//! Explicit, numerical-only ordered kernel intersection. Never an exact fallback.
//!
//! Input is evaluated afresh from exact cyclotomic coefficients at each precision.
//! Decimal candidates carry provenance and cannot be used as exact matrices.

use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::{Duration, Instant};

use astro_float::{BigFloat, Consts, Radix, RoundingMode};
use cyclotomic_nullspace::{
    CyclotomicContext, Element, ExactError, ExactMatrix, ExactResult, Rational,
};

const WORK_BITS: usize = 192;
const VERIFY_BITS: usize = 256;
pub const WORK_PRECISION_SCHEDULE: [usize; 4] = [192, 256, 320, 384];
const GUARD_TOLERANCE: &str = "1e-30";
const RM: RoundingMode = RoundingMode::ToEven;
pub const NUMERICAL_WARNING: &str = "NumericalReconstruction returns numerically validated candidates, not exact identities or an exact nullity certificate (ExactVerified=false).";

fn failed(stage: &str) -> ExactError {
    ExactError::new("NumericalReconstructionFailed", stage)
}

fn insufficient(stage: &str) -> ExactError {
    ExactError::new("NumericalPrecisionInsufficient", stage)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct NumericalDiagnostics {
    pub relative_residuals: Vec<String>,
    pub projector_distance: String,
    pub candidate_numerical_rank: usize,
    pub normalization_coordinate_indices: Vec<usize>,
    pub iteration_singular_value_cutoffs: Vec<Option<String>>,
    pub svd_sweeps: Vec<usize>,
    pub working_binary_bits: usize,
    pub attempted_working_bits: Vec<usize>,
    pub warnings: Vec<String>,
    pub svd_input_cleaned_entries: Vec<usize>,
    pub qr_input_cleaned_entries: usize,
    pub svd_quality: Vec<BTreeMap<String, String>>,
    pub qr_quality: BTreeMap<String, String>,
}

/// Decimal snapshot of a numerical candidate, NOT a cyclotomic exact matrix.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ApproximateMatrix {
    rows: usize,
    columns: usize,
    entries: Vec<(String, String)>,
}

impl ApproximateMatrix {
    #[must_use]
    pub const fn rows(&self) -> usize {
        self.rows
    }
    #[must_use]
    pub const fn columns(&self) -> usize {
        self.columns
    }
    #[must_use]
    pub fn decimal_entries(&self) -> &[(String, String)] {
        &self.entries
    }
    #[must_use]
    pub fn transpose(&self) -> Self {
        Self {
            rows: self.columns,
            columns: self.rows,
            entries: (0..self.columns)
                .flat_map(|c| {
                    (0..self.rows).map(move |r| self.entries[r * self.columns + c].clone())
                })
                .collect(),
        }
    }

    /// Internal deterministic carrier for propagation, not an exact certification.
    /// Callers MUST retain this matrix's numerical provenance on every result.
    pub fn snapshot_for_numerical_propagation(
        &self,
        context: &Arc<CyclotomicContext>,
    ) -> ExactResult<ExactMatrix> {
        let mut constants = Consts::new().map_err(|_| failed("ConstantsInitialization"))?;
        let mut entries = Vec::with_capacity(self.entries.len());
        for (re, im) in &self.entries {
            let mut value = Element::from_polynomial(
                Arc::clone(context),
                &[decimal_rational(re, &mut constants)?],
            )?;
            let imaginary = decimal_rational(im, &mut constants)?;
            if !imaginary.is_zero() {
                value = value.add(&Element::root_of_unity(context, 4, 1)?.scale(&imaginary)?)?;
            }
            entries.push(value);
        }
        ExactMatrix::new(Arc::clone(context), self.rows, self.columns, entries)
    }
}

// Parse the already rounded decimal text, without a binary64 intermediary.
fn decimal_rational(text: &str, constants: &mut Consts) -> ExactResult<Rational> {
    let value = finite(BigFloat::parse(
        text,
        Radix::Dec,
        VERIFY_BITS,
        RM,
        constants,
    ))?;
    if value.is_zero() {
        return Ok(Rational::zero());
    }
    // format() uses a decimal exponent. Convert the text itself, not the parsed
    // BigFloat's binary mantissa, so the published snapshot is exactly preserved.
    let (mantissa, exponent) = text.split_once(['e', 'E']).unwrap_or((text, "0"));
    let exponent: i64 = exponent
        .parse()
        .map_err(|_| failed("InvalidCandidateDecimal"))?;
    let negative = mantissa.starts_with('-');
    let unsigned = mantissa.trim_start_matches(['-', '+']);
    let places = unsigned.split_once('.').map_or(0, |(_, rest)| rest.len());
    let mut digits = unsigned.replace('.', "");
    if !digits.bytes().all(|c| c.is_ascii_digit()) {
        return Err(failed("InvalidCandidateDecimal"));
    }
    let shift =
        exponent - i64::try_from(places).map_err(|_| failed("CandidateExponentOverflow"))?;
    if shift.unsigned_abs() > 100_000 {
        return Err(failed("CandidateExponentOverflow"));
    }
    let denominator = if shift >= 0 {
        digits.push_str(&"0".repeat(usize::try_from(shift).expect("bounded positive exponent")));
        "1".to_owned()
    } else {
        format!(
            "1{}",
            "0".repeat(usize::try_from(-shift).expect("bounded exponent"))
        )
    };
    if negative {
        digits.insert(0, '-');
    }
    Rational::parse(&digits, &denominator)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct NumericalKernelResult {
    pub basis_matrix: ApproximateMatrix,
    pub nullspace_rows: ApproximateMatrix,
    pub iteration_nullities: Vec<usize>,
    pub diagnostics: NumericalDiagnostics,
}

#[derive(Clone, Debug)]
struct Complex {
    re: BigFloat,
    im: BigFloat,
}
impl Complex {
    fn zero(p: usize) -> Self {
        Self {
            re: BigFloat::new(p),
            im: BigFloat::new(p),
        }
    }
    fn one(p: usize) -> Self {
        Self {
            re: BigFloat::from_word(1, p),
            im: BigFloat::new(p),
        }
    }
    fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    fn norm2(&self, p: usize) -> BigFloat {
        self.re
            .mul(&self.re, p, RM)
            .add(&self.im.mul(&self.im, p, RM), p, RM)
    }
    fn conjugate(&self) -> Self {
        Self {
            re: self.re.clone(),
            im: self.im.neg(),
        }
    }
    fn add(&self, b: &Self, p: usize) -> Self {
        Self {
            re: self.re.add(&b.re, p, RM),
            im: self.im.add(&b.im, p, RM),
        }
    }
    fn sub(&self, b: &Self, p: usize) -> Self {
        Self {
            re: self.re.sub(&b.re, p, RM),
            im: self.im.sub(&b.im, p, RM),
        }
    }
    fn scale(&self, b: &BigFloat, p: usize) -> Self {
        Self {
            re: self.re.mul(b, p, RM),
            im: self.im.mul(b, p, RM),
        }
    }
    fn mul(&self, b: &Self, p: usize) -> Self {
        if self.is_zero() || b.is_zero() {
            return Self::zero(p);
        }
        Self {
            re: self
                .re
                .mul(&b.re, p, RM)
                .sub(&self.im.mul(&b.im, p, RM), p, RM),
            im: self
                .re
                .mul(&b.im, p, RM)
                .add(&self.im.mul(&b.re, p, RM), p, RM),
        }
    }
    fn div(&self, b: &Self, p: usize) -> Self {
        let n = b.norm2(p);
        let value = self.mul(&b.conjugate(), p);
        Self {
            re: value.re.div(&n, p, RM),
            im: value.im.div(&n, p, RM),
        }
    }
}

fn finite(value: BigFloat) -> ExactResult<BigFloat> {
    if value.is_nan() || value.is_inf() {
        Err(failed(&format!(
            "NonFiniteInputOrArithmetic: {:?}",
            value.err()
        )))
    } else {
        Ok(value)
    }
}

struct Arithmetic {
    p: usize,
    constants: Consts,
    roots: Vec<Complex>,
    rational_cache: BTreeMap<Rational, BigFloat>,
    tolerance: BigFloat,
    guard: BigFloat,
    roundoff: BigFloat,
    rounded_input_count: usize,
    deadline: Instant,
}

impl Arithmetic {
    fn new(context: &CyclotomicContext, p: usize, deadline: Instant) -> ExactResult<Self> {
        let mut constants = Consts::new().map_err(|_| failed("ConstantsInitialization"))?;
        let tolerance = finite(BigFloat::parse("1e-25", Radix::Dec, p, RM, &mut constants))?;
        let guard = finite(BigFloat::parse(
            GUARD_TOLERANCE,
            Radix::Dec,
            p,
            RM,
            &mut constants,
        ))?;
        // Conservative operation budget, not a claim of interval certification.
        let roundoff = (0..p.saturating_sub(16)).fold(BigFloat::from_word(1, p), |v, _| {
            v.div(&BigFloat::from_word(2, p), p, RM)
        });
        let angle_unit = constants
            .pi(p, RM)
            .mul(&BigFloat::from_word(2, p), p, RM)
            .div(
                &BigFloat::from_word(
                    u64::try_from(context.conductor).map_err(|_| failed("ConductorOverflow"))?,
                    p,
                ),
                p,
                RM,
            );
        let mut roots = Vec::with_capacity(context.degree);
        for index in 0..context.degree {
            let angle = angle_unit.mul(
                &BigFloat::from_word(
                    u64::try_from(index).map_err(|_| failed("ConductorOverflow"))?,
                    p,
                ),
                p,
                RM,
            );
            roots.push(Complex {
                re: finite(angle.cos(p, RM, &mut constants))?,
                im: finite(angle.sin(p, RM, &mut constants))?,
            });
        }
        Ok(Self {
            p,
            constants,
            roots,
            rational_cache: BTreeMap::new(),
            tolerance,
            guard,
            roundoff,
            rounded_input_count: 0,
            deadline,
        })
    }
    fn check(&self) -> ExactResult<()> {
        if Instant::now() >= self.deadline {
            Err(failed("TimeLimit: 30 seconds"))
        } else {
            Ok(())
        }
    }
    fn guard_error(&self, stage: &str, error: &BigFloat) -> ExactResult<()> {
        finite(error.clone())?;
        if error.cmp(&self.guard).is_none_or(|c| c > 0) {
            Err(insufficient(stage))
        } else {
            Ok(())
        }
    }
    fn relative_error(&self, error: BigFloat, norm: &BigFloat) -> ExactResult<BigFloat> {
        if norm.is_zero() {
            finite(error)
        } else {
            finite(error.div(norm, self.p, RM))
        }
    }
    fn rational(&mut self, value: &Rational) -> ExactResult<BigFloat> {
        if value.is_zero() {
            return Ok(BigFloat::new(self.p));
        }
        if let Some(result) = self.rational_cache.get(value) {
            return Ok(result.clone());
        }
        let numerator = BigFloat::parse(
            &value.numerator_string(),
            Radix::Dec,
            self.p,
            RM,
            &mut self.constants,
        );
        let denominator = BigFloat::parse(
            &value.denominator_string(),
            Radix::Dec,
            self.p,
            RM,
            &mut self.constants,
        );
        let result = finite(numerator.div(&denominator, self.p, RM))?;
        self.rational_cache.insert(value.clone(), result.clone());
        Ok(result)
    }
    fn element(&mut self, value: &Element) -> ExactResult<Complex> {
        let mut result = Complex::zero(self.p);
        let mut absolute_sum = BigFloat::new(self.p);
        for (index, coefficient) in value.coefficients().iter().enumerate() {
            if !coefficient.is_zero() {
                let scalar = self.rational(coefficient)?;
                absolute_sum = absolute_sum.add(&scalar.abs(), self.p, RM);
                result = result.add(&self.roots[index].scale(&scalar, self.p), self.p);
            }
        }
        let magnitude = finite(result.norm2(self.p).sqrt(self.p, RM))?;
        if !absolute_sum.is_zero()
            && absolute_sum
                .mul(&self.roundoff, self.p, RM)
                .cmp(&magnitude.mul(&self.guard, self.p, RM))
                .is_none_or(|c| c > 0)
        {
            return Err(insufficient("ExactInputEvaluationCancellation"));
        }
        if result.re.inexact() || result.im.inexact() {
            self.rounded_input_count += 1;
        }
        Ok(result)
    }
    fn matrix(&mut self, source: &ExactMatrix) -> ExactResult<Matrix> {
        let mut data = Vec::with_capacity(source.entries().len());
        for value in source.entries() {
            self.check()?;
            data.push(self.element(value)?);
        }
        Ok(Matrix {
            rows: source.rows(),
            cols: source.columns(),
            data,
        })
    }
    fn decimal(&mut self, value: &BigFloat) -> ExactResult<String> {
        finite(value.clone())?
            .format(Radix::Dec, RM, &mut self.constants)
            .map_err(|_| failed("DecimalSerialization"))
    }
    fn candidate(&mut self, matrix: &Matrix) -> ExactResult<ApproximateMatrix> {
        let mut entries = Vec::with_capacity(matrix.data.len());
        for value in &matrix.data {
            // Preserve coordinates after the two explicitly scoped work-matrix cleanups.
            let re = self.decimal(&value.re)?;
            let im = self.decimal(&value.im)?;
            entries.push((re, im));
        }
        Ok(ApproximateMatrix {
            rows: matrix.rows,
            columns: matrix.cols,
            entries,
        })
    }
    fn read_candidate(&mut self, matrix: &ApproximateMatrix) -> ExactResult<Matrix> {
        let data = matrix
            .entries
            .iter()
            .map(|(re, im)| {
                Ok(Complex {
                    re: finite(BigFloat::parse(
                        re,
                        Radix::Dec,
                        self.p,
                        RM,
                        &mut self.constants,
                    ))?,
                    im: finite(BigFloat::parse(
                        im,
                        Radix::Dec,
                        self.p,
                        RM,
                        &mut self.constants,
                    ))?,
                })
            })
            .collect::<ExactResult<Vec<_>>>()?;
        Ok(Matrix {
            rows: matrix.rows,
            cols: matrix.columns,
            data,
        })
    }
}

#[derive(Clone)]
struct Matrix {
    rows: usize,
    cols: usize,
    data: Vec<Complex>,
}

include!("numerical/decompositions.rs");
impl Matrix {
    fn zero(rows: usize, cols: usize, p: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![Complex::zero(p); rows * cols],
        }
    }
    fn identity(n: usize, p: usize) -> Self {
        let mut m = Self::zero(n, n, p);
        for i in 0..n {
            m.data[i * n + i] = Complex::one(p);
        }
        m
    }
    fn at(&self, r: usize, c: usize) -> &Complex {
        &self.data[r * self.cols + c]
    }
    fn transpose(&self, conjugate: bool) -> Self {
        Self {
            rows: self.cols,
            cols: self.rows,
            data: (0..self.cols)
                .flat_map(|c| {
                    (0..self.rows).map(move |r| {
                        if conjugate {
                            self.at(r, c).conjugate()
                        } else {
                            self.at(r, c).clone()
                        }
                    })
                })
                .collect(),
        }
    }
    fn norm(&self, p: usize) -> ExactResult<BigFloat> {
        let sum = self
            .data
            .iter()
            .fold(BigFloat::new(p), |sum, v| sum.add(&v.norm2(p), p, RM));
        finite(sum.sqrt(p, RM))
    }
    fn clean_work_noise(&mut self, cutoff: &BigFloat, a: &Arithmetic) -> ExactResult<usize> {
        let squared = finite(cutoff.mul(cutoff, a.p, RM))?;
        let mut count = 0;
        for value in &mut self.data {
            a.check()?;
            if !value.is_zero()
                && finite(value.norm2(a.p))?
                    .cmp(&squared)
                    .is_some_and(|c| c <= 0)
            {
                *value = Complex::zero(a.p);
                count += 1;
            }
        }
        Ok(count)
    }
    fn difference_norm(&self, other: &Self, a: &Arithmetic) -> ExactResult<BigFloat> {
        if self.rows != other.rows || self.cols != other.cols {
            return Err(failed("QualityCheckShape"));
        }
        Self {
            rows: self.rows,
            cols: self.cols,
            data: self
                .data
                .iter()
                .zip(&other.data)
                .map(|(x, y)| x.sub(y, a.p))
                .collect(),
        }
        .norm(a.p)
    }
    fn orthogonality_error(&self, a: &Arithmetic) -> ExactResult<BigFloat> {
        self.transpose(true)
            .multiply(self, a)?
            .difference_norm(&Self::identity(self.cols, a.p), a)
    }
    fn multiply(&self, b: &Self, a: &Arithmetic) -> ExactResult<Self> {
        if self.cols != b.rows {
            return Err(failed("InternalMatrixShape"));
        }
        let mut out = Self::zero(self.rows, b.cols, a.p);
        for r in 0..self.rows {
            a.check()?;
            for k in 0..self.cols {
                if self.at(r, k).is_zero() {
                    continue;
                }
                for c in 0..b.cols {
                    let i = r * b.cols + c;
                    out.data[i] = out.data[i].add(&self.at(r, k).mul(b.at(k, c), a.p), a.p);
                }
            }
        }
        out.norm(a.p)?;
        Ok(out)
    }
}

/// Explicit opt-in; only exact input, fixed precision/tolerance, no fallback.
pub fn numerical_reconstruction(
    context: &Arc<CyclotomicContext>,
    blocks: &[ExactMatrix],
    dimension: usize,
) -> ExactResult<NumericalKernelResult> {
    let deadline = Instant::now() + Duration::from_secs(30);
    if dimension == 0
        || blocks
            .iter()
            .any(|b| b.columns() != dimension || b.context() != context)
    {
        return Err(failed("InvalidConstraintShapeOrContext"));
    }
    precision_schedule(&WORK_PRECISION_SCHEDULE, deadline, |p| {
        numerical_attempt(context, blocks, dimension, p, deadline)
    })
}

fn precision_schedule(
    schedule: &[usize],
    deadline: Instant,
    mut attempt: impl FnMut(usize) -> ExactResult<NumericalKernelResult>,
) -> ExactResult<NumericalKernelResult> {
    let mut attempted = Vec::new();
    let mut warnings = Vec::new();
    for &p in schedule {
        if Instant::now() >= deadline {
            return Err(failed("TimeLimit: 30 seconds"));
        }
        attempted.push(p);
        match attempt(p) {
            Ok(mut result) => {
                result.diagnostics.working_binary_bits = p;
                result.diagnostics.attempted_working_bits = attempted;
                warnings.append(&mut result.diagnostics.warnings);
                result.diagnostics.warnings = warnings;
                return Ok(result);
            }
            Err(error) if error.tag() == "NumericalPrecisionInsufficient" => {
                warnings.push(format!("PrecisionRestart: {p} bit rejected ({error}); rebuild from original exact input"));
            }
            Err(error) => return Err(error),
        }
    }
    Err(failed(&format!(
        "EffectivePrecisionExhausted: {}",
        warnings.join("; ")
    )))
}

fn numerical_attempt(
    context: &Arc<CyclotomicContext>,
    blocks: &[ExactMatrix],
    dimension: usize,
    p: usize,
    deadline: Instant,
) -> ExactResult<NumericalKernelResult> {
    let mut arithmetic = Arithmetic::new(context, p, deadline)?;
    let mut basis = Matrix::identity(dimension, p);
    let mut nullities = vec![dimension];
    let mut cutoffs = Vec::with_capacity(blocks.len());
    let mut sweeps = Vec::with_capacity(blocks.len() + 1);
    let mut cleaned = Vec::with_capacity(blocks.len());
    let mut qualities = Vec::with_capacity(blocks.len() + 1);
    for block in blocks {
        arithmetic.check()?;
        if basis.cols != 0 {
            let matrix = arithmetic.matrix(block)?;
            // Threshold is relative to the ORIGINAL block, not cancellation noise.
            let cutoff = matrix.norm(p)?.mul(&arithmetic.tolerance, p, RM);
            let mut restricted = matrix.multiply(&basis, &arithmetic)?;
            cleaned.push(restricted.clean_work_noise(&cutoff, &arithmetic)?);
            let decomposition = restricted.full_right_svd(&mut arithmetic)?;
            let rank = decomposition.rank(&cutoff);
            qualities.push(decomposition.quality(&restricted, rank, &mut arithmetic)?);
            if decomposition.right.rows != basis.cols || decomposition.right.cols != basis.cols {
                return Err(failed("IncompleteRightSingularBasis"));
            }
            basis = basis.multiply(&decomposition.right.columns(rank, basis.cols), &arithmetic)?;
            arithmetic.guard_error(
                "AccumulatedBasisOrthogonality",
                &basis.orthogonality_error(&arithmetic)?,
            )?;
            sweeps.push(decomposition.sweeps);
            cutoffs.push(Some(arithmetic.decimal(&cutoff)?));
        } else {
            cutoffs.push(None);
            sweeps.push(0);
            cleaned.push(0);
        }
        nullities.push(basis.cols);
    }
    let mut qr_input = basis.transpose(true);
    let qr_cutoff = basis.norm(p)?.mul(&arithmetic.tolerance, p, RM);
    let qr_cleaned = qr_input.clean_work_noise(&qr_cutoff, &arithmetic)?;
    let (canonical, coordinates, qr_quality) = qr_input.pivoted_qr_rows(&mut arithmetic)?;
    // QR normalizes B^H. Candidates are C^H columns; the API's NullSpaceRows
    // remains their ordinary transpose, NOT C (which would conjugate the kernel).
    let candidate_columns = canonical.transpose(true);
    let candidates = arithmetic.candidate(&candidate_columns.transpose(false))?;
    let mut diagnostics = validate_candidates(context, blocks, &basis, &candidates, deadline)?;
    sweeps.append(&mut diagnostics.svd_sweeps);
    diagnostics.svd_sweeps = sweeps;
    diagnostics.normalization_coordinate_indices = coordinates;
    diagnostics.iteration_singular_value_cutoffs = cutoffs;
    qualities.append(&mut diagnostics.svd_quality);
    diagnostics.svd_quality = qualities;
    diagnostics.qr_quality = qr_quality;
    diagnostics.svd_input_cleaned_entries = cleaned;
    diagnostics.qr_input_cleaned_entries = qr_cleaned;
    diagnostics.warnings.push(format!("WorkMatrixNoiseCleanup: SVD {:?}, QR {qr_cleaned} entries; original exact blocks unchanged",diagnostics.svd_input_cleaned_entries));
    diagnostics.warnings.push(format!("RoundedArithmetic: {} exact input values rounded at {p} bits; validated numerically, not exactly",arithmetic.rounded_input_count));
    Ok(NumericalKernelResult {
        basis_matrix: candidates.transpose(),
        nullspace_rows: candidates,
        iteration_nullities: nullities,
        diagnostics,
    })
}

fn validate_candidates(
    context: &Arc<CyclotomicContext>,
    blocks: &[ExactMatrix],
    original: &Matrix,
    candidates: &ApproximateMatrix,
    deadline: Instant,
) -> ExactResult<NumericalDiagnostics> {
    let mut a = Arithmetic::new(context, VERIFY_BITS, deadline)?;
    let candidate = a.read_candidate(candidates)?;
    let decomposition = candidate.transpose(false).full_right_svd(&mut a)?;
    let cutoff = decomposition.singular_values.first().map_or_else(
        || BigFloat::new(VERIFY_BITS),
        |largest| largest.mul(&a.tolerance, VERIFY_BITS, RM),
    );
    let rank = decomposition.rank(&cutoff);
    if candidate.rows != original.cols || candidate.cols != original.rows || rank != candidate.rows
    {
        return Err(failed("ReconstructionLostRank"));
    }
    let quality = decomposition.quality(&candidate.transpose(false), rank, &mut a)?;
    let q = decomposition.left_columns(rank, &a)?;
    // The original 50-digit computation is NOT relabelled as 70-digit input;
    // its projector is compared at higher arithmetic precision only.
    let original_q = original;
    let projector = q.multiply(&q.transpose(true), &a)?;
    let original_projector = original_q.multiply(&original_q.transpose(true), &a)?;
    let difference = Matrix {
        rows: projector.rows,
        cols: projector.cols,
        data: projector
            .data
            .iter()
            .zip(&original_projector.data)
            .map(|(x, y)| x.sub(y, VERIFY_BITS))
            .collect(),
    };
    let distance = difference.norm(VERIFY_BITS)?;
    if distance.cmp(&a.tolerance).is_none_or(|c| c > 0) {
        return Err(failed(&format!(
            "NumericalValidationFailed: projector distance {}",
            a.decimal(&distance)?
        )));
    }
    let mut relative_residuals = Vec::with_capacity(blocks.len());
    for block in blocks {
        a.check()?;
        // Evaluate the original exact input independently, not padded work data.
        let matrix = a.matrix(block)?;
        let norm = matrix.norm(VERIFY_BITS)?;
        let residual = matrix.multiply(&q, &a)?.norm(VERIFY_BITS)?;
        let relative = if norm.is_zero() {
            residual
        } else {
            finite(residual.div(&norm, VERIFY_BITS, RM))?
        };
        if relative.cmp(&a.tolerance).is_none_or(|c| c > 0) {
            return Err(failed("NumericalValidationFailed: relative residual"));
        }
        relative_residuals.push(a.decimal(&relative)?);
    }
    a.check()?;
    Ok(NumericalDiagnostics {
        relative_residuals,
        projector_distance: a.decimal(&distance)?,
        candidate_numerical_rank: rank,
        normalization_coordinate_indices: vec![],
        iteration_singular_value_cutoffs: vec![],
        svd_sweeps: vec![decomposition.sweeps],
        working_binary_bits: 0,
        attempted_working_bits: vec![],
        warnings: vec![],
        svd_input_cleaned_entries: vec![],
        qr_input_cleaned_entries: 0,
        svd_quality: vec![quality],
        qr_quality: BTreeMap::new(),
    })
}

/// Fixed 70-digit numerical comparison for propagated candidate coefficients.
pub fn numerical_matrix_equal(left: &ExactMatrix, right: &ExactMatrix) -> ExactResult<bool> {
    if left.rows() != right.rows()
        || left.columns() != right.columns()
        || left.context() != right.context()
    {
        return Ok(false);
    }
    let mut a = Arithmetic::new(
        left.context(),
        VERIFY_BITS,
        Instant::now() + Duration::from_secs(30),
    )?;
    let l = a.matrix(left)?;
    let r = a.matrix(right)?;
    let mut scale = l.norm(VERIFY_BITS)?;
    let other = r.norm(VERIFY_BITS)?;
    if other.cmp(&scale).is_some_and(|c| c > 0) {
        scale = other;
    }
    let delta = Matrix {
        rows: l.rows,
        cols: l.cols,
        data: l
            .data
            .iter()
            .zip(&r.data)
            .map(|(x, y)| x.sub(y, VERIFY_BITS))
            .collect(),
    };
    let norm = delta.norm(VERIFY_BITS)?;
    if scale.is_zero() {
        return Ok(norm.is_zero());
    }
    Ok(norm
        .div(&scale, VERIFY_BITS, RM)
        .cmp(&a.tolerance)
        .is_some_and(|c| c <= 0))
}

/// Serialize a propagated rational carrier explicitly as numerical decimals.
pub fn decimal_snapshot(matrix: &ExactMatrix) -> ExactResult<ApproximateMatrix> {
    let mut a = Arithmetic::new(
        matrix.context(),
        VERIFY_BITS,
        Instant::now() + Duration::from_secs(30),
    )?;
    let m = a.matrix(matrix)?;
    let entries = m
        .data
        .iter()
        .map(|v| Ok((a.decimal(&v.re)?, a.decimal(&v.im)?)))
        .collect::<ExactResult<Vec<_>>>()?;
    Ok(ApproximateMatrix {
        rows: m.rows,
        columns: m.cols,
        entries,
    })
}
