//! Native raw backends for exact sparse/dense RREF, null-space, and common-kernel solves.

use crate::error::{ExactResult, fail};
use crate::exact::{
    CyclotomicContext, Element, IntegerPolynomial, Polynomial, Rational, polynomial_extended_gcd,
    polynomial_mod, polynomial_pad,
};
use crate::matrix::ExactMatrix;
use num_bigint::BigInt;
use num_traits::{One, Zero};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::sync::{Arc, Mutex, OnceLock};

const INVERSE_CACHE_MAXIMUM_ENTRIES: usize = 4096;
const ADAPTIVE_INITIAL_DENSE_ROWS: usize = 20;
const ADAPTIVE_MINIMUM_DENSE_ROWS: usize = 8;
const ADAPTIVE_MAXIMUM_DENSE_ROWS: usize = 40;
const ADAPTIVE_MAXIMUM_BLOCK_ROWS: usize = 40;

pub(crate) fn try_vec_with_capacity<T>(len: usize, detail: &str) -> ExactResult<Vec<T>> {
    let mut vec = Vec::new();
    vec.try_reserve_exact(len)
        .map_err(|_| crate::ExactError::new("MalformedSerialization", detail))?;
    Ok(vec)
}

pub(crate) fn try_vec_filled<T: Clone>(len: usize, value: T, detail: &str) -> ExactResult<Vec<T>> {
    let mut vec = try_vec_with_capacity(len, detail)?;
    vec.resize(len, value);
    Ok(vec)
}

pub(crate) type Coefficient = Vec<Rational>;
pub(crate) type SparseRow<S> = Vec<(usize, S)>;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) enum CoefficientFieldKind {
    FullCyclotomicField,
    MaximalRealSubfield,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct CoefficientFieldContext {
    pub field_kind: CoefficientFieldKind,
    pub field_id: String,
    pub degree: usize,
    pub defining_polynomial: Polynomial,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct RawMatrix<S> {
    pub rows: usize,
    pub columns: usize,
    pub data: Vec<S>,
}

impl<S> RawMatrix<S> {
    fn new(rows: usize, columns: usize, data: Vec<S>) -> ExactResult<Self> {
        let expected = rows.checked_mul(columns).ok_or_else(|| {
            crate::ExactError::new("MalformedSerialization", "raw matrix shape overflows")
        })?;
        if data.len() != expected {
            return fail(
                "MalformedSerialization",
                "raw matrix entry count differs from shape",
            );
        }
        Ok(Self {
            rows,
            columns,
            data,
        })
    }

    fn at(&self, row: usize, column: usize) -> &S {
        &self.data[row * self.columns + column]
    }
}

pub(crate) type RationalRawMatrix = RawMatrix<Rational>;
pub(crate) type CoefficientRawMatrix = RawMatrix<Coefficient>;

#[derive(Clone, Debug)]
pub(crate) struct RawRrefResult<S> {
    pub reduced: RawMatrix<S>,
    pub pivot_columns: Vec<usize>,
    pub free_columns: Vec<usize>,
    pub rank: usize,
    pub nullity: usize,
}

#[derive(Clone, Debug)]
pub(crate) struct RawKernelResult<S> {
    pub rref: RawRrefResult<S>,
    pub nullspace_rows: RawMatrix<S>,
    pub basis_matrix: RawMatrix<S>,
}

#[derive(Clone, Debug)]
pub(crate) struct RawCommonKernelResult<S> {
    pub basis_matrix: RawMatrix<S>,
    pub iteration_nullities: Vec<usize>,
    pub rank: usize,
    pub nullity: usize,
    pub exact_residual_verified: bool,
}

#[derive(Clone, Debug)]
pub(crate) struct CoefficientWorkPlan {
    pub public_context: Arc<CyclotomicContext>,
    pub field_context: Arc<CoefficientFieldContext>,
    pub coordinate_dimension: usize,
    pub raw_constraints: Vec<CoefficientRawMatrix>,
    pub lift_matrix: Vec<Rational>,
    pub lift_rows: usize,
    pub lift_columns: usize,
    pub method: String,
}

trait RawDomain {
    type Scalar: Clone + Eq;

    fn zero(&self) -> Self::Scalar;
    fn one(&self) -> Self::Scalar;
    fn is_zero(&self, value: &Self::Scalar) -> bool;
    fn add(&mut self, left: &Self::Scalar, right: &Self::Scalar) -> ExactResult<Self::Scalar>;
    fn subtract(&mut self, left: &Self::Scalar, right: &Self::Scalar) -> ExactResult<Self::Scalar>;
    fn multiply(&mut self, left: &Self::Scalar, right: &Self::Scalar) -> ExactResult<Self::Scalar>;
    fn add_product(
        &mut self,
        target: &Self::Scalar,
        left: &Self::Scalar,
        right: &Self::Scalar,
    ) -> ExactResult<Self::Scalar> {
        if self.is_zero(left) || self.is_zero(right) {
            return Ok(target.clone());
        }
        let product = self.multiply(left, right)?;
        self.add(target, &product)
    }
    fn subtract_product(
        &mut self,
        target: &Self::Scalar,
        left: &Self::Scalar,
        right: &Self::Scalar,
    ) -> ExactResult<Self::Scalar> {
        if self.is_zero(left) || self.is_zero(right) {
            return Ok(target.clone());
        }
        let product = self.multiply(left, right)?;
        self.subtract(target, &product)
    }
    fn inverse(&mut self, value: &Self::Scalar) -> ExactResult<Self::Scalar>;
    fn negate(&self, value: &Self::Scalar) -> Self::Scalar;

    fn matrix_product(
        &mut self,
        left: &RawMatrix<Self::Scalar>,
        right: &RawMatrix<Self::Scalar>,
        count: usize,
    ) -> ExactResult<Vec<Self::Scalar>> {
        sparse_matrix_product(self, left, right, count)
    }
}

fn sparse_matrix_product<D: RawDomain + ?Sized>(
    domain: &mut D,
    left: &RawMatrix<D::Scalar>,
    right: &RawMatrix<D::Scalar>,
    count: usize,
) -> ExactResult<Vec<D::Scalar>> {
    let mut data = try_vec_filled(count, domain.zero(), "raw product shape overflows")?;
    if count == 0 || left.columns == 0 {
        return Ok(data);
    }
    let right_nz: Vec<Vec<(usize, &D::Scalar)>> = (0..right.rows)
        .map(|row| {
            (0..right.columns)
                .filter_map(|col| {
                    let val = right.at(row, col);
                    (!domain.is_zero(val)).then_some((col, val))
                })
                .collect()
        })
        .collect();
    for row in 0..left.rows {
        let row_offset = row * right.columns;
        for (inner, r_row) in right_nz.iter().enumerate() {
            if r_row.is_empty() {
                continue;
            }
            let left_value = left.at(row, inner);
            if domain.is_zero(left_value) {
                continue;
            }
            for &(column, right_value) in r_row {
                let offset = row_offset + column;
                data[offset] = domain.add_product(&data[offset], left_value, right_value)?;
            }
        }
    }
    Ok(data)
}

struct RationalDomain;

impl RawDomain for RationalDomain {
    type Scalar = Rational;

    fn zero(&self) -> Rational {
        Rational::zero()
    }
    fn one(&self) -> Rational {
        Rational::one()
    }
    fn is_zero(&self, value: &Rational) -> bool {
        value.is_zero()
    }
    fn add(&mut self, left: &Rational, right: &Rational) -> ExactResult<Rational> {
        Ok(left.add(right))
    }
    fn subtract(&mut self, left: &Rational, right: &Rational) -> ExactResult<Rational> {
        Ok(left.subtract(right))
    }
    fn multiply(&mut self, left: &Rational, right: &Rational) -> ExactResult<Rational> {
        Ok(left.multiply(right))
    }
    fn inverse(&mut self, value: &Rational) -> ExactResult<Rational> {
        Rational::one().divide(value)
    }
    fn negate(&self, value: &Rational) -> Rational {
        value.negate()
    }
}

type InverseCache = HashMap<String, HashMap<String, Coefficient>>;

fn inverse_cache() -> &'static Mutex<InverseCache> {
    static CACHE: OnceLock<Mutex<InverseCache>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn coefficient_cache_key(value: &[Rational]) -> String {
    let mut key = String::new();
    for coefficient in value {
        key.push_str(&coefficient.numerator_string());
        key.push('/');
        key.push_str(&coefficient.denominator_string());
        key.push(';');
    }
    key
}

fn reduce_integer_polynomial(value: &mut IntegerPolynomial, integer_modulus: &[BigInt]) {
    let degree = integer_modulus.len();
    let convolution = &mut value.numerators;
    for exponent in (degree..convolution.len()).rev() {
        let factor = convolution[exponent].clone();
        if factor.is_zero() {
            continue;
        }
        let shift = exponent - degree;
        for index in 0..degree {
            if integer_modulus[index].is_one() {
                convolution[shift + index] -= &factor;
            } else if !integer_modulus[index].is_zero() {
                convolution[shift + index] -= &factor * &integer_modulus[index];
            }
        }
    }
    convolution.truncate(degree);
}

struct CoefficientDomain {
    context: Arc<CoefficientFieldContext>,
    modulus_nonzero: Vec<(usize, Rational)>,
}

impl CoefficientDomain {
    fn new(context: Arc<CoefficientFieldContext>) -> Self {
        let modulus_nonzero = context
            .defining_polynomial
            .iter()
            .take(context.degree)
            .enumerate()
            .filter(|(_, coeff)| !coeff.is_zero())
            .map(|(index, coeff)| (index, coeff.clone()))
            .collect();
        Self {
            context,
            modulus_nonzero,
        }
    }

    fn multiply_slice(&self, left: &[Rational], right: &[Rational]) -> ExactResult<Coefficient> {
        let degree = self.context.degree;
        if degree == 0 {
            return Ok(Vec::new());
        }
        if left.iter().all(Rational::is_zero) || right.iter().all(Rational::is_zero) {
            return Ok(vec![Rational::zero(); degree]);
        }
        if left.iter().skip(1).all(Rational::is_zero) {
            let s = &left[0];
            if s.is_one() {
                return Ok(right.to_vec());
            }
            return Ok(right.iter().map(|v| s.multiply(v)).collect());
        }
        if right.iter().skip(1).all(Rational::is_zero) {
            let s = &right[0];
            if s.is_one() {
                return Ok(left.to_vec());
            }
            return Ok(left.iter().map(|v| s.multiply(v)).collect());
        }
        let mut conv = vec![Rational::zero(); 2 * degree - 1];
        for (i, a) in left.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in right.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let prod = a.multiply(b);
                conv[i + j] = conv[i + j].add(&prod);
            }
        }
        let modulus = &self.context.defining_polynomial;
        if modulus.len() != degree + 1 || !modulus[degree].is_one() {
            let reduced = polynomial_mod(&conv, modulus)?;
            return polynomial_pad(&reduced, degree);
        }
        for exp in (degree..conv.len()).rev() {
            if conv[exp].is_zero() {
                continue;
            }
            let factor = conv[exp].clone();
            let shift = exp - degree;
            for (k, m_coeff) in &self.modulus_nonzero {
                let term = factor.multiply(m_coeff);
                conv[shift + k] = conv[shift + k].subtract(&term);
            }
        }
        conv.truncate(degree);
        Ok(conv)
    }
}

impl RawDomain for CoefficientDomain {
    type Scalar = Coefficient;

    fn zero(&self) -> Coefficient {
        vec![Rational::zero(); self.context.degree]
    }

    fn one(&self) -> Coefficient {
        let mut result = self.zero();
        result[0] = Rational::one();
        result
    }

    fn is_zero(&self, value: &Coefficient) -> bool {
        value.iter().all(Rational::is_zero)
    }

    fn add(&mut self, left: &Coefficient, right: &Coefficient) -> ExactResult<Coefficient> {
        if self.is_zero(left) {
            return Ok(right.clone());
        }
        if self.is_zero(right) {
            return Ok(left.clone());
        }
        Ok(left
            .iter()
            .zip(right)
            .map(|(left_value, right_value)| left_value.add(right_value))
            .collect())
    }

    fn subtract(&mut self, left: &Coefficient, right: &Coefficient) -> ExactResult<Coefficient> {
        if self.is_zero(right) {
            return Ok(left.clone());
        }
        if self.is_zero(left) {
            return Ok(self.negate(right));
        }
        Ok(left
            .iter()
            .zip(right)
            .map(|(left_value, right_value)| left_value.subtract(right_value))
            .collect())
    }

    fn multiply(&mut self, left: &Coefficient, right: &Coefficient) -> ExactResult<Coefficient> {
        self.multiply_slice(left, right)
    }

    fn inverse(&mut self, value: &Coefficient) -> ExactResult<Coefficient> {
        if self.is_zero(value) {
            return fail("DivisionByZero", "cannot invert zero coefficient value");
        }
        if value.iter().skip(1).all(Rational::is_zero) {
            let mut result = self.zero();
            result[0] = Rational::one().divide(&value[0])?;
            return Ok(result);
        }
        let key = coefficient_cache_key(value);
        if let Some(cached) = inverse_cache()
            .lock()
            .expect("inverse cache mutex poisoned")
            .get(&self.context.field_id)
            .and_then(|field| field.get(&key))
            .cloned()
        {
            return Ok(cached);
        }
        let extended = polynomial_extended_gcd(value, &self.context.defining_polynomial)?;
        if extended.gcd != vec![Rational::one()] {
            return fail(
                "SingularPolynomialElement",
                "coefficient value is not invertible",
            );
        }
        let result = polynomial_pad(&extended.left_coefficient, self.context.degree)?;
        let mut cache = inverse_cache()
            .lock()
            .expect("inverse cache mutex poisoned");
        let field = cache.entry(self.context.field_id.clone()).or_default();
        if field.len() < INVERSE_CACHE_MAXIMUM_ENTRIES {
            field.insert(key, result.clone());
        }
        Ok(result)
    }

    fn negate(&self, value: &Coefficient) -> Coefficient {
        value.iter().map(Rational::negate).collect()
    }

    fn matrix_product(
        &mut self,
        left: &CoefficientRawMatrix,
        right: &CoefficientRawMatrix,
        count: usize,
    ) -> ExactResult<Vec<Coefficient>> {
        // Clear denominators once per input entry, not once per multiply-add.
        // Dot products stay in the same polynomial basis and are reduced modulo
        // the same defining polynomial exactly once at their output boundary.
        if count == 0
            || left.columns == 0
            || !left
                .data
                .iter()
                .chain(&right.data)
                .flatten()
                .any(Rational::is_big)
        {
            return sparse_matrix_product(self, left, right, count);
        }
        let modulus = &self.context.defining_polynomial;
        if modulus.len() != self.context.degree + 1
            || !modulus[self.context.degree].is_one()
            || !modulus.iter().all(Rational::is_integer)
        {
            return sparse_matrix_product(self, left, right, count);
        }
        let integer_modulus: Vec<BigInt> = modulus[..self.context.degree]
            .iter()
            .map(|v| v.to_big_rational().to_integer())
            .collect();
        let prepare = |matrix: &CoefficientRawMatrix| {
            matrix
                .data
                .iter()
                .map(|value| {
                    let integer = IntegerPolynomial::from_rationals(value);
                    (!integer.is_zero()).then_some(integer)
                })
                .collect::<Vec<_>>()
        };
        let left_integer = prepare(left);
        let right_integer = prepare(right);
        let mut data = try_vec_with_capacity(count, "raw product shape overflows")?;
        for row in 0..left.rows {
            for column in 0..right.columns {
                let mut sum = IntegerPolynomial::zero(2 * self.context.degree - 1);
                for inner in 0..left.columns {
                    if let (Some(lhs), Some(rhs)) = (
                        &left_integer[row * left.columns + inner],
                        &right_integer[inner * right.columns + column],
                    ) {
                        sum.add_assign(lhs.product(rhs), false);
                    }
                }
                reduce_integer_polynomial(&mut sum, &integer_modulus);
                data.push(sum.into_rationals()?);
            }
        }
        Ok(data)
    }
}

fn raw_identity<D: RawDomain>(domain: &D, dimension: usize) -> ExactResult<RawMatrix<D::Scalar>> {
    let count = dimension.checked_mul(dimension).ok_or_else(|| {
        crate::ExactError::new("MalformedSerialization", "identity shape overflows")
    })?;
    let mut data = try_vec_filled(count, domain.zero(), "identity shape overflows")?;
    let one = domain.one();
    for index in 0..dimension {
        data[index * dimension + index] = one.clone();
    }
    RawMatrix::new(dimension, dimension, data)
}

fn raw_transpose<D: RawDomain>(
    _domain: &D,
    matrix: &RawMatrix<D::Scalar>,
) -> ExactResult<RawMatrix<D::Scalar>> {
    if matrix.rows == 0 || matrix.columns == 0 {
        return RawMatrix::new(matrix.columns, matrix.rows, Vec::new());
    }
    let mut data = try_vec_with_capacity(matrix.data.len(), "raw transpose shape overflows")?;
    for column in 0..matrix.columns {
        for row in 0..matrix.rows {
            data.push(matrix.at(row, column).clone());
        }
    }
    RawMatrix::new(matrix.columns, matrix.rows, data)
}

fn raw_multiply<D: RawDomain>(
    domain: &mut D,
    left: &RawMatrix<D::Scalar>,
    right: &RawMatrix<D::Scalar>,
) -> ExactResult<RawMatrix<D::Scalar>> {
    if left.columns != right.rows {
        return fail(
            "DimensionMismatch",
            "raw matrix multiplication dimensions differ",
        );
    }
    let count = left.rows.checked_mul(right.columns).ok_or_else(|| {
        crate::ExactError::new("MalformedSerialization", "raw product shape overflows")
    })?;
    let data = domain.matrix_product(left, right, count)?;
    RawMatrix::new(left.rows, right.columns, data)
}

/// Reusable $O(\text{nnz})$ sparse row accumulator for exact Gaussian elimination.
struct SparseWorkspace<S> {
    values: Vec<S>,
    present: Vec<bool>,
    heap: BinaryHeap<Reverse<usize>>,
}

impl<S: Clone> SparseWorkspace<S> {
    fn new(columns: usize, zero: S) -> ExactResult<Self> {
        let values = try_vec_filled(columns, zero, "sparse workspace dimension overflows")?;
        let present = try_vec_filled(columns, false, "sparse workspace dimension overflows")?;
        Ok(Self {
            values,
            present,
            heap: BinaryHeap::new(),
        })
    }

    fn insert_row<D: RawDomain<Scalar = S>>(
        &mut self,
        domain: &mut D,
        row: &[(usize, S)],
        pivots: &mut [Option<SparseRow<S>>],
    ) -> ExactResult<bool> {
        for (col, val) in row {
            if domain.is_zero(val) {
                continue;
            }
            if self.present[*col] {
                self.values[*col] = domain.add(&self.values[*col], val)?;
            } else {
                self.present[*col] = true;
                self.values[*col] = val.clone();
                self.heap.push(Reverse(*col));
            }
        }
        let mut remaining: SparseRow<S> = Vec::new();
        while let Some(Reverse(col)) = self.heap.pop() {
            self.present[col] = false;
            let coeff = std::mem::replace(&mut self.values[col], domain.zero());
            if domain.is_zero(&coeff) {
                continue;
            }
            if let Some(pivot_row) = &pivots[col] {
                for (pcol, pval) in &pivot_row[1..] {
                    if self.present[*pcol] {
                        self.values[*pcol] =
                            domain.subtract_product(&self.values[*pcol], &coeff, pval)?;
                    } else {
                        self.present[*pcol] = true;
                        let prod = domain.multiply(&coeff, pval)?;
                        self.values[*pcol] = domain.negate(&prod);
                        self.heap.push(Reverse(*pcol));
                    }
                }
            } else {
                remaining.push((col, coeff));
            }
        }
        if remaining.is_empty() {
            return Ok(false);
        }
        let lead = remaining[0].0;
        let inv = domain.inverse(&remaining[0].1)?;
        remaining[0].1 = domain.one();
        for (_, val) in &mut remaining[1..] {
            *val = domain.multiply(val, &inv)?;
        }
        pivots[lead] = Some(remaining);
        Ok(true)
    }

    fn back_substitute<D: RawDomain<Scalar = S>>(
        &mut self,
        domain: &mut D,
        pivots: &mut [Option<SparseRow<S>>],
    ) -> ExactResult<()> {
        let cols = pivots.len();
        for lead in (0..cols).rev() {
            let Some(row) = pivots[lead].take() else {
                continue;
            };
            if row.len() == 1 {
                pivots[lead] = Some(row);
                continue;
            }
            for (col, val) in row.into_iter().skip(1) {
                if !domain.is_zero(&val) {
                    self.present[col] = true;
                    self.values[col] = val;
                    self.heap.push(Reverse(col));
                }
            }
            let mut reduced: SparseRow<S> = vec![(lead, domain.one())];
            while let Some(Reverse(col)) = self.heap.pop() {
                self.present[col] = false;
                let coeff = std::mem::replace(&mut self.values[col], domain.zero());
                if domain.is_zero(&coeff) {
                    continue;
                }
                if let Some(pivot_row) = &pivots[col] {
                    for (pcol, pval) in &pivot_row[1..] {
                        if self.present[*pcol] {
                            self.values[*pcol] =
                                domain.subtract_product(&self.values[*pcol], &coeff, pval)?;
                        } else {
                            self.present[*pcol] = true;
                            let prod = domain.multiply(&coeff, pval)?;
                            self.values[*pcol] = domain.negate(&prod);
                            self.heap.push(Reverse(*pcol));
                        }
                    }
                } else {
                    reduced.push((col, coeff));
                }
            }
            pivots[lead] = Some(reduced);
        }
        Ok(())
    }
}

struct SparseRrefDecomposition<S> {
    pivots: Vec<Option<SparseRow<S>>>,
    pivot_columns: Vec<usize>,
    free_columns: Vec<usize>,
}

fn sparse_rank_from_blocks<D: RawDomain>(
    domain: &mut D,
    columns: usize,
    blocks: &[Vec<SparseRow<D::Scalar>>],
) -> ExactResult<usize> {
    let mut pivots: Vec<Option<SparseRow<D::Scalar>>> =
        try_vec_filled(columns, None, "sparse pivot table dimension overflows")?;
    let mut workspace = SparseWorkspace::new(columns, domain.zero())?;
    let mut rank = 0usize;
    for block in blocks {
        if rank == columns {
            break;
        }
        for row in block {
            if row.is_empty() {
                continue;
            }
            if workspace.insert_row(domain, row, &mut pivots)? {
                rank += 1;
                if rank == columns {
                    break;
                }
            }
        }
    }
    Ok(rank)
}

fn sparse_rref_from_blocks<D: RawDomain>(
    domain: &mut D,
    columns: usize,
    blocks: &[Vec<SparseRow<D::Scalar>>],
) -> ExactResult<(SparseRrefDecomposition<D::Scalar>, Vec<usize>)> {
    let mut pivots: Vec<Option<SparseRow<D::Scalar>>> =
        try_vec_filled(columns, None, "sparse pivot table dimension overflows")?;
    let mut workspace = SparseWorkspace::new(columns, domain.zero())?;
    let mut rank = 0usize;
    let history_len = blocks.len().checked_add(1).ok_or_else(|| {
        crate::ExactError::new("MalformedSerialization", "block history length overflows")
    })?;
    let mut iteration_nullities =
        try_vec_with_capacity(history_len, "block history length overflows")?;
    iteration_nullities.push(columns);
    for block in blocks {
        if rank < columns {
            for row in block {
                if row.is_empty() {
                    continue;
                }
                if workspace.insert_row(domain, row, &mut pivots)? {
                    rank += 1;
                    if rank == columns {
                        break;
                    }
                }
            }
        }
        iteration_nullities.push(columns - rank);
    }
    workspace.back_substitute(domain, &mut pivots)?;
    let mut pivot_columns = try_vec_with_capacity(rank, "sparse pivot column list overflows")?;
    let mut free_columns =
        try_vec_with_capacity(columns - rank, "sparse free column list overflows")?;
    for (col, slot) in pivots.iter().enumerate() {
        if slot.is_some() {
            pivot_columns.push(col);
        } else {
            free_columns.push(col);
        }
    }
    Ok((
        SparseRrefDecomposition {
            pivots,
            pivot_columns,
            free_columns,
        },
        iteration_nullities,
    ))
}

fn build_basis_from_sparse_rref<D: RawDomain>(
    domain: &D,
    columns: usize,
    decomp: &SparseRrefDecomposition<D::Scalar>,
) -> ExactResult<RawMatrix<D::Scalar>> {
    let nullity = decomp.free_columns.len();
    let count = columns.checked_mul(nullity).ok_or_else(|| {
        crate::ExactError::new("MalformedSerialization", "basis matrix shape overflows")
    })?;
    let mut data = try_vec_filled(count, domain.zero(), "basis matrix shape overflows")?;
    if nullity == 0 {
        return RawMatrix::new(columns, 0, data);
    }
    let mut free_index = try_vec_filled(columns, usize::MAX, "basis matrix shape overflows")?;
    for (k, &fcol) in decomp.free_columns.iter().enumerate() {
        free_index[fcol] = k;
        data[fcol * nullity + k] = domain.one();
    }
    for &pcol in &decomp.pivot_columns {
        if let Some(pivot_row) = &decomp.pivots[pcol] {
            for &(fcol, ref val) in &pivot_row[1..] {
                let k = free_index[fcol];
                data[pcol * nullity + k] = domain.negate(val);
            }
        }
    }
    RawMatrix::new(columns, nullity, data)
}

fn verify_sparse_residual<D: RawDomain>(
    domain: &mut D,
    blocks: &[Vec<SparseRow<D::Scalar>>],
    basis: &RawMatrix<D::Scalar>,
) -> ExactResult<bool> {
    let nullity = basis.columns;
    if nullity == 0 {
        return Ok(true);
    }
    let mut basis_rows: Vec<Vec<(usize, &D::Scalar)>> =
        try_vec_with_capacity(basis.rows, "basis row index overflows")?;
    for row in 0..basis.rows {
        basis_rows.push(
            (0..nullity)
                .filter_map(|k| {
                    let val = basis.at(row, k);
                    (!domain.is_zero(val)).then_some((k, val))
                })
                .collect(),
        );
    }
    let mut accum = try_vec_filled(nullity, domain.zero(), "residual buffer overflows")?;
    let mut touched_flag = try_vec_filled(nullity, false, "residual buffer overflows")?;
    let mut touched = Vec::new();
    for block in blocks {
        for row in block {
            for &(col, ref a_val) in row {
                if domain.is_zero(a_val) {
                    continue;
                }
                for &(k, b_val) in &basis_rows[col] {
                    if !touched_flag[k] {
                        touched_flag[k] = true;
                        touched.push(k);
                    }
                    accum[k] = domain.add_product(&accum[k], a_val, b_val)?;
                }
            }
            let mut ok = true;
            for k in touched.drain(..) {
                touched_flag[k] = false;
                let val = std::mem::replace(&mut accum[k], domain.zero());
                if !domain.is_zero(&val) {
                    ok = false;
                }
            }
            if !ok {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn raw_zero_q<D: RawDomain>(domain: &D, matrix: &RawMatrix<D::Scalar>) -> bool {
    matrix.data.iter().all(|value| domain.is_zero(value))
}

fn prepared_unique_rows<D: RawDomain>(
    domain: &D,
    matrix: &RawMatrix<D::Scalar>,
    sort_by_sparsity: bool,
) -> Vec<Vec<D::Scalar>> {
    if matrix.rows == 0 || matrix.columns == 0 {
        return Vec::new();
    }
    let mut rows = Vec::new();
    for row in 0..matrix.rows {
        let current: Vec<D::Scalar> = (0..matrix.columns)
            .map(|column| matrix.at(row, column).clone())
            .collect();
        if current.iter().all(|value| domain.is_zero(value)) || rows.contains(&current) {
            continue;
        }
        rows.push(current);
    }
    if sort_by_sparsity {
        rows.sort_by_key(|row| row.iter().filter(|value| !domain.is_zero(value)).count());
    }
    rows
}

fn raw_rref<D: RawDomain>(
    domain: &mut D,
    matrix: &RawMatrix<D::Scalar>,
    prepared_rows: bool,
) -> ExactResult<RawRrefResult<D::Scalar>> {
    let total_entries = matrix.rows.checked_mul(matrix.columns).ok_or_else(|| {
        crate::ExactError::new("MalformedSerialization", "rref matrix shape overflows")
    })?;
    let mut free_columns =
        try_vec_with_capacity(matrix.columns, "rref column dimension overflows")?;
    let mut data = try_vec_with_capacity(total_entries, "rref matrix shape overflows")?;
    let mut rows: Vec<Vec<D::Scalar>> = if matrix.rows == 0 || matrix.columns == 0 {
        Vec::new()
    } else if prepared_rows {
        (0..matrix.rows)
            .map(|row| {
                (0..matrix.columns)
                    .map(|column| matrix.at(row, column).clone())
                    .collect()
            })
            .collect()
    } else {
        prepared_unique_rows(domain, matrix, false)
    };
    let mut pivot_row = 0usize;
    let mut pivot_columns = Vec::new();
    for column in 0..matrix.columns {
        if pivot_row >= rows.len() {
            break;
        }
        let Some(found_row) =
            (pivot_row..rows.len()).find(|&candidate| !domain.is_zero(&rows[candidate][column]))
        else {
            continue;
        };
        rows.swap(pivot_row, found_row);
        let inverse = domain.inverse(&rows[pivot_row][column])?;
        for value in rows[pivot_row].iter_mut().skip(column + 1) {
            if !domain.is_zero(value) {
                *value = domain.multiply(value, &inverse)?;
            }
        }
        rows[pivot_row][column] = domain.one();
        let pivot_values = rows[pivot_row].clone();
        for (candidate, candidate_values) in rows.iter_mut().enumerate() {
            if candidate == pivot_row {
                continue;
            }
            let factor = candidate_values[column].clone();
            if domain.is_zero(&factor) {
                continue;
            }
            for (current, value) in candidate_values.iter_mut().enumerate().skip(column + 1) {
                if !domain.is_zero(&pivot_values[current]) {
                    *value = domain.subtract_product(value, &factor, &pivot_values[current])?;
                }
            }
            candidate_values[column] = domain.zero();
        }
        pivot_columns.push(column);
        pivot_row += 1;
    }
    for column in 0..matrix.columns {
        if !pivot_columns.contains(&column) {
            free_columns.push(column);
        }
    }
    data.extend(rows.into_iter().flatten());
    data.resize(total_entries, domain.zero());
    let reduced = RawMatrix::new(matrix.rows, matrix.columns, data)?;
    let rank = pivot_columns.len();
    let nullity = free_columns.len();
    Ok(RawRrefResult {
        reduced,
        pivot_columns,
        free_columns,
        rank,
        nullity,
    })
}

fn raw_null_space<D: RawDomain>(
    domain: &mut D,
    matrix: &RawMatrix<D::Scalar>,
    verify_residual: bool,
    prepared_rows: bool,
) -> ExactResult<RawKernelResult<D::Scalar>> {
    let rref = raw_rref(domain, matrix, prepared_rows)?;
    let nullspace_entries = rref
        .free_columns
        .len()
        .checked_mul(matrix.columns)
        .ok_or_else(|| {
            crate::ExactError::new("MalformedSerialization", "nullspace matrix shape overflows")
        })?;
    let mut row_data =
        try_vec_with_capacity(nullspace_entries, "nullspace matrix shape overflows")?;
    for &free_column in &rref.free_columns {
        let mut vector =
            try_vec_filled(matrix.columns, domain.zero(), "nullspace vector overflows")?;
        vector[free_column] = domain.one();
        for (pivot_index, &pivot_column) in rref.pivot_columns.iter().enumerate() {
            vector[pivot_column] = domain.negate(rref.reduced.at(pivot_index, free_column));
        }
        row_data.extend(vector);
    }
    let nullspace_rows = RawMatrix::new(rref.free_columns.len(), matrix.columns, row_data)?;
    let basis_matrix = raw_transpose(domain, &nullspace_rows)?;
    if verify_residual {
        let residual = raw_multiply(domain, matrix, &basis_matrix)?;
        if !raw_zero_q(domain, &residual) {
            return fail(
                "ResidualVerificationFailed",
                "raw null-space residual is nonzero",
            );
        }
    }
    Ok(RawKernelResult {
        rref,
        nullspace_rows,
        basis_matrix,
    })
}

fn adaptive_next_dense_rows(current: usize, rank_gain: usize, potential_rank_gain: usize) -> usize {
    if potential_rank_gain == 0 {
        current
    } else if rank_gain == 0 {
        ADAPTIVE_MAXIMUM_DENSE_ROWS.min(2 * current)
    } else if 3 * rank_gain >= 2 * potential_rank_gain {
        ADAPTIVE_MINIMUM_DENSE_ROWS.max(3 * current / 4)
    } else if 4 * rank_gain <= potential_rank_gain {
        ADAPTIVE_MAXIMUM_DENSE_ROWS.min((3 * current).div_ceil(2))
    } else {
        current
    }
}

#[allow(clippy::too_many_lines)]
fn raw_common_kernel<D: RawDomain>(
    domain: &mut D,
    coordinate_dimension: usize,
    constraints: &[RawMatrix<D::Scalar>],
) -> ExactResult<RawCommonKernelResult<D::Scalar>> {
    let mut basis = raw_identity(domain, coordinate_dimension)?;
    let mut iteration_nullities = vec![coordinate_dimension];
    let mut identity_basis = true;
    for constraint in constraints {
        if constraint.columns != coordinate_dimension {
            return fail("DimensionMismatch", "raw constraint column count differs");
        }
        if basis.columns == 0 {
            iteration_nullities.push(0);
            continue;
        }
        let rows = prepared_unique_rows(domain, constraint, true);
        let mut row_start = 0usize;
        let mut target_dense_rows = ADAPTIVE_INITIAL_DENSE_ROWS;
        while row_start < rows.len() && basis.columns > 0 {
            let previous_columns = basis.columns;
            let remaining = rows.len() - row_start;
            let dimension_limit =
                ADAPTIVE_MINIMUM_DENSE_ROWS.max(previous_columns.saturating_mul(2));
            let max_rows = ADAPTIVE_MAXIMUM_BLOCK_ROWS
                .min(dimension_limit)
                .min(remaining);
            let effective_dense_rows = target_dense_rows.min(dimension_limit);
            let target_weight = effective_dense_rows
                .saturating_mul(constraint.columns.max(1))
                .max(1);
            let mut row_count = 0usize;
            let mut nonzero_weight = 0usize;
            let mut block_data = Vec::new();
            while row_count < max_rows && (row_count == 0 || nonzero_weight < target_weight) {
                let row = &rows[row_start + row_count];
                nonzero_weight += row.iter().filter(|value| !domain.is_zero(value)).count();
                block_data.extend(row.iter().cloned());
                row_count += 1;
            }
            let block = RawMatrix::new(row_count, constraint.columns, block_data)?;
            let restricted = if identity_basis {
                block
            } else {
                raw_multiply(domain, &block, &basis)?
            };
            let mut rank_gain = 0usize;
            if !raw_zero_q(domain, &restricted) {
                let kernel = raw_null_space(domain, &restricted, false, true)?;
                let updated = if identity_basis {
                    kernel.basis_matrix
                } else {
                    raw_multiply(domain, &basis, &kernel.basis_matrix)?
                };
                if updated.columns > previous_columns {
                    return fail(
                        "ResidualVerificationFailed",
                        "common-kernel nullity increased",
                    );
                }
                rank_gain = previous_columns - updated.columns;
                basis = updated;
                if rank_gain > 0 {
                    identity_basis = false;
                }
            }
            target_dense_rows = adaptive_next_dense_rows(
                target_dense_rows,
                rank_gain,
                row_count.min(previous_columns),
            );
            row_start += row_count;
        }
        iteration_nullities.push(basis.columns);
    }
    for constraint in constraints {
        let residual = raw_multiply(domain, constraint, &basis)?;
        if !raw_zero_q(domain, &residual) {
            return fail(
                "ResidualVerificationFailed",
                "raw common-kernel residual is nonzero",
            );
        }
    }
    let nullity = basis.columns;
    Ok(RawCommonKernelResult {
        basis_matrix: basis,
        iteration_nullities,
        rank: coordinate_dimension - nullity,
        nullity,
        exact_residual_verified: true,
    })
}

fn sparse_common_kernel<D: RawDomain>(
    domain: &mut D,
    coordinate_dimension: usize,
    blocks: &[Vec<SparseRow<D::Scalar>>],
) -> ExactResult<RawCommonKernelResult<D::Scalar>> {
    let (decomp, iteration_nullities) =
        sparse_rref_from_blocks(domain, coordinate_dimension, blocks)?;
    let basis_matrix = build_basis_from_sparse_rref(domain, coordinate_dimension, &decomp)?;
    if !verify_sparse_residual(domain, blocks, &basis_matrix)? {
        return fail(
            "ResidualVerificationFailed",
            "raw common-kernel residual is nonzero",
        );
    }
    let nullity = decomp.free_columns.len();
    Ok(RawCommonKernelResult {
        basis_matrix,
        iteration_nullities,
        rank: coordinate_dimension - nullity,
        nullity,
        exact_residual_verified: true,
    })
}

pub(crate) fn coefficient_field_from_cyclotomic(
    context: &Arc<CyclotomicContext>,
) -> Arc<CoefficientFieldContext> {
    Arc::new(CoefficientFieldContext {
        field_kind: CoefficientFieldKind::FullCyclotomicField,
        field_id: format!(
            "coefficient:cyclotomic:{}:{}:{}",
            context.conductor,
            context.degree,
            coefficient_cache_key(&context.cyclotomic_polynomial)
        ),
        degree: context.degree,
        defining_polynomial: context.cyclotomic_polynomial.clone(),
    })
}

pub(crate) fn rational_raw_from_exact(matrix: &ExactMatrix) -> ExactResult<RationalRawMatrix> {
    if matrix.context().conductor != 1 {
        return fail("ConductorMismatch", "rational backend requires conductor 1");
    }
    RawMatrix::new(
        matrix.rows(),
        matrix.columns(),
        matrix
            .entries()
            .iter()
            .map(|entry| entry.coefficients()[0].clone())
            .collect(),
    )
}

pub(crate) fn rational_raw_to_exact(
    context: &Arc<CyclotomicContext>,
    matrix: &RationalRawMatrix,
) -> ExactResult<ExactMatrix> {
    let zero = Element::zero(context)?;
    let entries = matrix
        .data
        .iter()
        .map(|value| {
            if value.is_zero() {
                Ok(zero.clone())
            } else {
                Element::from_polynomial(Arc::clone(context), std::slice::from_ref(value))
            }
        })
        .collect::<ExactResult<Vec<_>>>()?;
    ExactMatrix::new(Arc::clone(context), matrix.rows, matrix.columns, entries)
}

pub(crate) fn coefficient_raw_from_exact(
    matrix: &ExactMatrix,
) -> ExactResult<CoefficientRawMatrix> {
    RawMatrix::new(
        matrix.rows(),
        matrix.columns(),
        matrix
            .entries()
            .iter()
            .map(|entry| entry.coefficients().to_vec())
            .collect(),
    )
}

pub(crate) fn coefficient_raw_to_exact(
    context: &Arc<CyclotomicContext>,
    matrix: &CoefficientRawMatrix,
) -> ExactResult<ExactMatrix> {
    let zero = Element::zero(context)?;
    let entries = matrix
        .data
        .iter()
        .map(|value| {
            if value.iter().all(Rational::is_zero) {
                Ok(zero.clone())
            } else {
                Ok(Element::from_reduced_slice(
                    Arc::clone(context),
                    value.clone(),
                ))
            }
        })
        .collect::<ExactResult<Vec<_>>>()?;
    ExactMatrix::new(Arc::clone(context), matrix.rows, matrix.columns, entries)
}

pub(crate) fn rational_raw_multiply(
    left: &RationalRawMatrix,
    right: &RationalRawMatrix,
) -> ExactResult<RationalRawMatrix> {
    raw_multiply(&mut RationalDomain, left, right)
}

pub(crate) fn rational_raw_rref(
    matrix: &RationalRawMatrix,
) -> ExactResult<RawRrefResult<Rational>> {
    raw_rref(&mut RationalDomain, matrix, false)
}

pub(crate) fn coefficient_raw_rref(
    context: Arc<CoefficientFieldContext>,
    matrix: &CoefficientRawMatrix,
) -> ExactResult<RawRrefResult<Coefficient>> {
    raw_rref(&mut CoefficientDomain::new(context), matrix, false)
}

pub(crate) fn rational_raw_null_space(
    matrix: &RationalRawMatrix,
) -> ExactResult<RawKernelResult<Rational>> {
    raw_null_space(&mut RationalDomain, matrix, true, false)
}

pub(crate) fn coefficient_raw_null_space(
    context: Arc<CoefficientFieldContext>,
    matrix: &CoefficientRawMatrix,
) -> ExactResult<RawKernelResult<Coefficient>> {
    raw_null_space(&mut CoefficientDomain::new(context), matrix, true, false)
}

pub(crate) fn rational_raw_common_kernel(
    coordinate_dimension: usize,
    constraints: &[RationalRawMatrix],
) -> ExactResult<RawCommonKernelResult<Rational>> {
    raw_common_kernel(&mut RationalDomain, coordinate_dimension, constraints)
}

pub(crate) fn coefficient_raw_common_kernel(
    coordinate_dimension: usize,
    constraints: &[CoefficientRawMatrix],
    context: Arc<CoefficientFieldContext>,
) -> ExactResult<RawCommonKernelResult<Coefficient>> {
    raw_common_kernel(
        &mut CoefficientDomain::new(context),
        coordinate_dimension,
        constraints,
    )
}

fn rational_matrix_multiply(
    left: &[Rational],
    left_rows: usize,
    inner: usize,
    right: &[Rational],
    right_columns: usize,
) -> Vec<Rational> {
    let mut result = vec![Rational::zero(); left_rows * right_columns];
    for row in 0..left_rows {
        for index in 0..inner {
            if left[row * inner + index].is_zero() {
                continue;
            }
            for column in 0..right_columns {
                if right[index * right_columns + column].is_zero() {
                    continue;
                }
                let product =
                    left[row * inner + index].multiply(&right[index * right_columns + column]);
                result[row * right_columns + column] =
                    result[row * right_columns + column].add(&product);
            }
        }
    }
    result
}

#[derive(Clone, Debug)]
struct RealSubfieldDescriptor {
    real_context: Arc<CoefficientFieldContext>,
    embedding: Vec<Rational>,
    coordinate_rows: Vec<usize>,
    coordinate_inverse: Vec<Rational>,
    full_degree: usize,
    real_degree: usize,
}

fn real_coordinate_system(
    embedding: &[Rational],
    full_degree: usize,
    real_degree: usize,
) -> ExactResult<(Vec<usize>, Vec<Rational>)> {
    let mut transposed = vec![Rational::zero(); real_degree * full_degree];
    for row in 0..real_degree {
        for column in 0..full_degree {
            transposed[row * full_degree + column] = embedding[column * real_degree + row].clone();
        }
    }
    let selection = raw_rref(
        &mut RationalDomain,
        &RawMatrix::new(real_degree, full_degree, transposed)?,
        false,
    )?;
    if selection.rank != real_degree {
        return fail(
            "RealSubfieldConstructionFailed",
            "cannot select coordinate rows",
        );
    }
    let coordinate_rows = selection.pivot_columns;
    let mut coordinate_matrix = vec![Rational::zero(); real_degree * real_degree];
    let mut augmented = vec![Rational::zero(); real_degree * 2 * real_degree];
    for row in 0..real_degree {
        for column in 0..real_degree {
            let value = embedding[coordinate_rows[row] * real_degree + column].clone();
            coordinate_matrix[row * real_degree + column] = value.clone();
            augmented[row * 2 * real_degree + column] = value;
        }
        augmented[row * 2 * real_degree + real_degree + row] = Rational::one();
    }
    let inverse_rref = raw_rref(
        &mut RationalDomain,
        &RawMatrix::new(real_degree, 2 * real_degree, augmented)?,
        false,
    )?;
    if inverse_rref.rank != real_degree {
        return fail(
            "RealSubfieldConstructionFailed",
            "coordinate minor is singular",
        );
    }
    let mut coordinate_inverse = vec![Rational::zero(); real_degree * real_degree];
    for row in 0..real_degree {
        for column in 0..real_degree {
            coordinate_inverse[row * real_degree + column] =
                inverse_rref.reduced.at(row, real_degree + column).clone();
        }
    }
    let inverse_check = rational_matrix_multiply(
        &coordinate_inverse,
        real_degree,
        real_degree,
        &coordinate_matrix,
        real_degree,
    );
    for row in 0..real_degree {
        for column in 0..real_degree {
            let expected = if row == column {
                Rational::one()
            } else {
                Rational::zero()
            };
            if inverse_check[row * real_degree + column] != expected {
                return fail(
                    "RealSubfieldConstructionFailed",
                    "coordinate inverse verification failed",
                );
            }
        }
    }
    Ok((coordinate_rows, coordinate_inverse))
}

fn build_real_subfield_descriptor(
    full_context: &Arc<CyclotomicContext>,
) -> ExactResult<Option<RealSubfieldDescriptor>> {
    let full_degree = full_context.degree;
    if full_context.conductor <= 2 || full_degree % 2 != 0 {
        return Ok(None);
    }
    let real_degree = full_degree / 2;
    let full_field = coefficient_field_from_cyclotomic(full_context);
    let mut full_domain = CoefficientDomain::new(full_field);
    let zeta = Element::root_of_unity(full_context, full_context.conductor, 1)?;
    let zeta_inverse = Element::root_of_unity(full_context, full_context.conductor, -1)?;
    let generator = full_domain.add(
        &zeta.coefficients().to_vec(),
        &zeta_inverse.coefficients().to_vec(),
    )?;
    let mut powers = vec![full_domain.zero(); real_degree + 1];
    powers[0] = full_domain.one();
    for exponent in 1..=real_degree {
        powers[exponent] = full_domain.multiply(&powers[exponent - 1].clone(), &generator)?;
    }
    let mut embedding = vec![Rational::zero(); full_degree * real_degree];
    for column in 0..real_degree {
        for row in 0..full_degree {
            embedding[row * real_degree + column] = powers[column][row].clone();
        }
    }
    let (coordinate_rows, coordinate_inverse) =
        real_coordinate_system(&embedding, full_degree, real_degree)?;
    let selected_power: Vec<Rational> = coordinate_rows
        .iter()
        .map(|&row| powers[real_degree][row].negate())
        .collect();
    let relation = rational_matrix_multiply(
        &coordinate_inverse,
        real_degree,
        real_degree,
        &selected_power,
        1,
    );
    let relation_check =
        rational_matrix_multiply(&embedding, full_degree, real_degree, &relation, 1);
    for row in 0..full_degree {
        if relation_check[row] != powers[real_degree][row].negate() {
            return fail(
                "RealSubfieldConstructionFailed",
                "minimal polynomial verification failed",
            );
        }
    }
    let mut real_modulus = relation;
    real_modulus.push(Rational::one());
    let real_context = Arc::new(CoefficientFieldContext {
        field_kind: CoefficientFieldKind::MaximalRealSubfield,
        field_id: format!(
            "real_subfield:{}:{}:{}",
            full_context.conductor,
            real_degree,
            coefficient_cache_key(&real_modulus)
        ),
        degree: real_degree,
        defining_polynomial: real_modulus,
    });
    Ok(Some(RealSubfieldDescriptor {
        real_context,
        embedding,
        coordinate_rows,
        coordinate_inverse,
        full_degree,
        real_degree,
    }))
}

type RealDescriptorCacheEntry = (Arc<CyclotomicContext>, Option<RealSubfieldDescriptor>);

fn real_descriptor_cache() -> &'static Mutex<HashMap<usize, RealDescriptorCacheEntry>> {
    static CACHE: OnceLock<Mutex<HashMap<usize, RealDescriptorCacheEntry>>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn real_subfield_descriptor(
    context: &Arc<CyclotomicContext>,
) -> ExactResult<Option<RealSubfieldDescriptor>> {
    if let Some((cached_context, cached_descriptor)) = real_descriptor_cache()
        .lock()
        .expect("real descriptor cache mutex poisoned")
        .get(&context.conductor)
        .cloned()
    {
        if cached_context == *context {
            return Ok(cached_descriptor);
        }
    }
    let descriptor = build_real_subfield_descriptor(context)?;
    if crate::exact::make_context(context.conductor, context.degree)
        .is_ok_and(|canonical| canonical == *context)
    {
        real_descriptor_cache()
            .lock()
            .expect("real descriptor cache mutex poisoned")
            .insert(context.conductor, (Arc::clone(context), descriptor.clone()));
    }
    Ok(descriptor)
}

fn project_real_value(
    descriptor: &RealSubfieldDescriptor,
    value: &[Rational],
) -> Option<Coefficient> {
    if value.iter().all(Rational::is_zero) {
        return Some(vec![Rational::zero(); descriptor.real_degree]);
    }
    if value.iter().skip(1).all(Rational::is_zero) {
        let mut coeffs = vec![Rational::zero(); descriptor.real_degree];
        coeffs[0] = value[0].clone();
        return Some(coeffs);
    }
    let selected: Vec<Rational> = descriptor
        .coordinate_rows
        .iter()
        .map(|&row| value[row].clone())
        .collect();
    let coordinates = rational_matrix_multiply(
        &descriptor.coordinate_inverse,
        descriptor.real_degree,
        descriptor.real_degree,
        &selected,
        1,
    );
    let lifted = rational_matrix_multiply(
        &descriptor.embedding,
        descriptor.full_degree,
        descriptor.real_degree,
        &coordinates,
        1,
    );
    (lifted.as_slice() == value).then_some(coordinates)
}

fn lift_real_value(descriptor: &RealSubfieldDescriptor, value: &[Rational]) -> Coefficient {
    if value.iter().all(Rational::is_zero) {
        return vec![Rational::zero(); descriptor.full_degree];
    }
    if value.iter().skip(1).all(Rational::is_zero) {
        let mut coeffs = vec![Rational::zero(); descriptor.full_degree];
        coeffs[0] = value[0].clone();
        return coeffs;
    }
    rational_matrix_multiply(
        &descriptor.embedding,
        descriptor.full_degree,
        descriptor.real_degree,
        value,
        1,
    )
}

pub(crate) fn coefficient_work_plan(
    full_context: &Arc<CyclotomicContext>,
    coordinate_dimension: usize,
    full_constraints: &[CoefficientRawMatrix],
) -> ExactResult<CoefficientWorkPlan> {
    let full_field = coefficient_field_from_cyclotomic(full_context);
    let lift_count = full_context
        .degree
        .checked_mul(full_context.degree)
        .ok_or_else(|| {
            crate::ExactError::new("MalformedSerialization", "work-plan lift matrix overflows")
        })?;
    let mut lift_matrix = try_vec_filled(
        lift_count,
        Rational::zero(),
        "work-plan lift matrix overflows",
    )?;
    for index in 0..full_context.degree {
        lift_matrix[index * full_context.degree + index] = Rational::one();
    }
    let mut plan = CoefficientWorkPlan {
        public_context: Arc::clone(full_context),
        field_context: full_field,
        coordinate_dimension,
        raw_constraints: full_constraints.to_vec(),
        lift_matrix,
        lift_rows: full_context.degree,
        lift_columns: full_context.degree,
        method: "iterative".to_owned(),
    };
    let Some(descriptor) = real_subfield_descriptor(full_context)? else {
        return Ok(plan);
    };
    let mut projected_constraints = Vec::with_capacity(full_constraints.len());
    for matrix in full_constraints {
        let mut data = Vec::with_capacity(matrix.data.len());
        for value in &matrix.data {
            let Some(projected) = project_real_value(&descriptor, value) else {
                return Ok(plan);
            };
            data.push(projected);
        }
        projected_constraints.push(RawMatrix::new(matrix.rows, matrix.columns, data)?);
    }
    plan.field_context = descriptor.real_context;
    plan.raw_constraints = projected_constraints;
    plan.lift_matrix = descriptor.embedding;
    plan.lift_rows = descriptor.full_degree;
    plan.lift_columns = descriptor.real_degree;
    "iterative_real_subfield".clone_into(&mut plan.method);
    Ok(plan)
}

pub(crate) fn coefficient_work_plan_lift_basis(
    plan: &CoefficientWorkPlan,
    basis: &CoefficientRawMatrix,
) -> ExactResult<CoefficientRawMatrix> {
    if plan.lift_rows != plan.public_context.degree {
        return fail(
            "MalformedSerialization",
            "work-plan lift rows differ from public field degree",
        );
    }
    if plan.lift_rows == plan.lift_columns {
        return Ok(basis.clone());
    }
    let data = basis
        .data
        .iter()
        .map(|value| {
            rational_matrix_multiply(
                &plan.lift_matrix,
                plan.lift_rows,
                plan.lift_columns,
                value,
                1,
            )
        })
        .collect();
    RawMatrix::new(basis.rows, basis.columns, data)
}

#[allow(clippy::too_many_lines)]
pub(crate) fn sparse_exact_common_kernel(
    context: &Arc<CyclotomicContext>,
    coordinate_dimension: usize,
    blocks: &[Vec<SparseRow<Element>>],
) -> ExactResult<(ExactMatrix, Vec<usize>, usize, usize, bool)> {
    // Fast path 1: all non-zero entries are rational (conductor == 1 or coefficients[1..] == 0)
    let all_rational = context.conductor == 1
        || blocks
            .iter()
            .flat_map(|block| block.iter())
            .flat_map(|row| row.iter())
            .all(|(_, elem)| elem.is_rational());
    if all_rational {
        let rational_blocks: Vec<Vec<SparseRow<Rational>>> = blocks
            .iter()
            .map(|block| {
                block
                    .iter()
                    .map(|row| {
                        row.iter()
                            .filter(|(_, elem)| !elem.is_zero())
                            .map(|(col, elem)| (*col, elem.coefficients()[0].clone()))
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let raw =
            sparse_common_kernel(&mut RationalDomain, coordinate_dimension, &rational_blocks)?;
        let basis = rational_raw_to_exact(context, &raw.basis_matrix)?;
        return Ok((
            basis,
            raw.iteration_nullities,
            raw.rank,
            raw.nullity,
            raw.exact_residual_verified,
        ));
    }

    // Fast path 2: project non-zero entries into the maximal real subfield Q(zeta_n)+
    if let Some(descriptor) = real_subfield_descriptor(context)? {
        let mut projected_blocks = Vec::with_capacity(blocks.len());
        let mut all_real = true;
        'outer: for block in blocks {
            let mut pblock = Vec::with_capacity(block.len());
            for row in block {
                let mut prow = Vec::with_capacity(row.len());
                for (col, elem) in row {
                    if elem.is_zero() {
                        continue;
                    }
                    let Some(projected) = project_real_value(&descriptor, elem.coefficients())
                    else {
                        all_real = false;
                        break 'outer;
                    };
                    prow.push((*col, projected));
                }
                if !prow.is_empty() {
                    pblock.push(prow);
                }
            }
            projected_blocks.push(pblock);
        }
        if all_real {
            let mut domain = CoefficientDomain::new(Arc::clone(&descriptor.real_context));
            let raw = sparse_common_kernel(&mut domain, coordinate_dimension, &projected_blocks)?;
            let zero = Element::zero(context)?;
            let entries: Vec<Element> = raw
                .basis_matrix
                .data
                .iter()
                .map(|val| {
                    if val.iter().all(Rational::is_zero) {
                        zero.clone()
                    } else {
                        Element::from_reduced_slice(
                            Arc::clone(context),
                            lift_real_value(&descriptor, val),
                        )
                    }
                })
                .collect();
            let basis = ExactMatrix::new(
                Arc::clone(context),
                raw.basis_matrix.rows,
                raw.basis_matrix.columns,
                entries,
            )?;
            return Ok((
                basis,
                raw.iteration_nullities,
                raw.rank,
                raw.nullity,
                raw.exact_residual_verified,
            ));
        }
    }

    // General path: full cyclotomic field
    let coeff_blocks: Vec<Vec<SparseRow<Coefficient>>> = blocks
        .iter()
        .map(|block| {
            block
                .iter()
                .map(|row| {
                    row.iter()
                        .filter(|(_, elem)| !elem.is_zero())
                        .map(|(col, elem)| (*col, elem.coefficients().to_vec()))
                        .collect()
                })
                .collect()
        })
        .collect();
    let full_field = coefficient_field_from_cyclotomic(context);
    let mut domain = CoefficientDomain::new(full_field);
    let raw = sparse_common_kernel(&mut domain, coordinate_dimension, &coeff_blocks)?;
    let basis = coefficient_raw_to_exact(context, &raw.basis_matrix)?;
    Ok((
        basis,
        raw.iteration_nullities,
        raw.rank,
        raw.nullity,
        raw.exact_residual_verified,
    ))
}

pub(crate) fn sparse_exact_rank(
    context: &Arc<CyclotomicContext>,
    columns: usize,
    blocks: &[Vec<SparseRow<Element>>],
) -> ExactResult<usize> {
    let all_rational = context.conductor == 1
        || blocks
            .iter()
            .flat_map(|block| block.iter())
            .flat_map(|row| row.iter())
            .all(|(_, elem)| elem.is_rational());
    if all_rational {
        let rational_blocks: Vec<Vec<SparseRow<Rational>>> = blocks
            .iter()
            .map(|block| {
                block
                    .iter()
                    .map(|row| {
                        row.iter()
                            .filter(|(_, elem)| !elem.is_zero())
                            .map(|(col, elem)| (*col, elem.coefficients()[0].clone()))
                            .collect()
                    })
                    .collect()
            })
            .collect();
        return sparse_rank_from_blocks(&mut RationalDomain, columns, &rational_blocks);
    }

    if let Some(descriptor) = real_subfield_descriptor(context)? {
        let mut projected_blocks = Vec::with_capacity(blocks.len());
        let mut all_real = true;
        'outer: for block in blocks {
            let mut pblock = Vec::with_capacity(block.len());
            for row in block {
                let mut prow = Vec::with_capacity(row.len());
                for (col, elem) in row {
                    if elem.is_zero() {
                        continue;
                    }
                    let Some(projected) = project_real_value(&descriptor, elem.coefficients())
                    else {
                        all_real = false;
                        break 'outer;
                    };
                    prow.push((*col, projected));
                }
                if !prow.is_empty() {
                    pblock.push(prow);
                }
            }
            projected_blocks.push(pblock);
        }
        if all_real {
            let mut domain = CoefficientDomain::new(Arc::clone(&descriptor.real_context));
            return sparse_rank_from_blocks(&mut domain, columns, &projected_blocks);
        }
    }

    let coeff_blocks: Vec<Vec<SparseRow<Coefficient>>> = blocks
        .iter()
        .map(|block| {
            block
                .iter()
                .map(|row| {
                    row.iter()
                        .filter(|(_, elem)| !elem.is_zero())
                        .map(|(col, elem)| (*col, elem.coefficients().to_vec()))
                        .collect()
                })
                .collect()
        })
        .collect();
    let full_field = coefficient_field_from_cyclotomic(context);
    let mut domain = CoefficientDomain::new(full_field);
    sparse_rank_from_blocks(&mut domain, columns, &coeff_blocks)
}
