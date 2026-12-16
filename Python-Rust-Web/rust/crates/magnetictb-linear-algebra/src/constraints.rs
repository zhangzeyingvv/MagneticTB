use crate::basis::{action_matrix_in_basis, dagger_coordinate_matrix};
use crate::matrix::{
    block_matrix_2x2, conjugate, exact_hermitian_matrix, exact_square_matrix, kronecker,
    real_and_imaginary_parts, scale, subtract, transpose,
};
use crate::numerical::{ApproximateMatrix, NumericalDiagnostics, numerical_reconstruction};
use cyclotomic_nullspace::{
    CommonKernelResult, CompiledProblem, Element, ExactError, ExactMatrix, ExactResult,
    SparseExactRow, common_kernel, common_kernel_sparse, null_space, sparse_rank, vertical_stack,
};
use std::sync::Arc;

/// Numerical candidates cannot implicitly coerce to an exact matrix.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum KernelMatrix {
    Exact(ExactMatrix),
    Numerical(ApproximateMatrix),
}

impl KernelMatrix {
    #[must_use]
    pub fn rows(&self) -> usize {
        match self {
            Self::Exact(m) => m.rows(),
            Self::Numerical(m) => m.rows(),
        }
    }
    #[must_use]
    pub fn columns(&self) -> usize {
        match self {
            Self::Exact(m) => m.columns(),
            Self::Numerical(m) => m.columns(),
        }
    }
    pub fn as_exact(&self) -> ExactResult<&ExactMatrix> {
        match self {
            Self::Exact(m) => Ok(m),
            Self::Numerical(_) => Err(ExactError::new(
                "ApproximateResultNotExact",
                "numerical kernel candidates are not exact matrices",
            )),
        }
    }
    /// Deliberate snapshot transport; the caller must propagate numerical provenance.
    pub fn snapshot_for_propagation(
        &self,
        context: &Arc<cyclotomic_nullspace::CyclotomicContext>,
    ) -> ExactResult<ExactMatrix> {
        match self {
            Self::Exact(m) => Ok(m.clone()),
            Self::Numerical(m) => m.snapshot_for_numerical_propagation(context),
        }
    }
}

fn dimension_error(detail: impl Into<String>) -> ExactError {
    ExactError::new("DimensionMismatch", detail)
}

fn constraint_error(detail: impl Into<String>) -> ExactError {
    ExactError::new("InvalidConstraintData", detail)
}

fn negate(matrix: &ExactMatrix) -> ExactResult<ExactMatrix> {
    scale(matrix, &Element::one(matrix.context())?.negate()?)
}

fn real_imaginary_matrices(matrix: &ExactMatrix) -> ExactResult<(ExactMatrix, ExactMatrix)> {
    let parts = matrix
        .entries()
        .iter()
        .map(real_and_imaginary_parts)
        .collect::<ExactResult<Vec<_>>>()?;
    let real = ExactMatrix::new(
        Arc::clone(matrix.context()),
        matrix.rows(),
        matrix.columns(),
        parts.iter().map(|(real, _)| real.clone()).collect(),
    )?;
    let imaginary = ExactMatrix::new(
        Arc::clone(matrix.context()),
        matrix.rows(),
        matrix.columns(),
        parts.into_iter().map(|(_, imaginary)| imaginary).collect(),
    )?;
    Ok((real, imaginary))
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConstraintTarget {
    Same,
    Reverse,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RectangularConstraintOperation {
    pub left: ExactMatrix,
    pub right: ExactMatrix,
    pub antiunitary: bool,
    pub target: ConstraintTarget,
}

pub fn rectangular_transport_matrix(
    left: &ExactMatrix,
    right: &ExactMatrix,
    antiunitary: bool,
) -> ExactResult<ExactMatrix> {
    if !exact_square_matrix(left) || !exact_square_matrix(right) {
        return Err(dimension_error(
            "rectangular transport representation matrices must be nonempty and square",
        ));
    }
    if left.context() != right.context() {
        return Err(ExactError::new(
            "ConductorMismatch",
            "rectangular transport contexts differ",
        ));
    }
    let complex_action = kronecker(left, &conjugate(right)?)?;
    let (real, imaginary) = real_imaginary_matrices(&complex_action)?;
    if antiunitary {
        block_matrix_2x2(&real, &imaginary, &imaginary, &negate(&real)?)
    } else {
        block_matrix_2x2(&real, &negate(&imaginary)?, &imaginary, &real)
    }
}

pub fn rectangular_generator_constraint_matrix(
    left: &ExactMatrix,
    right: &ExactMatrix,
) -> ExactResult<ExactMatrix> {
    if !exact_square_matrix(left) || !exact_square_matrix(right) {
        return Err(dimension_error(
            "rectangular generator matrices must be nonempty and square",
        ));
    }
    if left.context() != right.context() {
        return Err(ExactError::new(
            "ConductorMismatch",
            "rectangular generator contexts differ",
        ));
    }
    let left_term = kronecker(left, &ExactMatrix::identity(left.context(), right.rows())?)?;
    let right_term = kronecker(
        &ExactMatrix::identity(left.context(), left.rows())?,
        &transpose(right)?,
    )?;
    let complex_constraint = subtract(&left_term, &right_term)?;
    let (real, imaginary) = real_imaginary_matrices(&complex_constraint)?;
    block_matrix_2x2(&real, &negate(&imaginary)?, &imaginary, &real)
}

pub fn compile_rectangular_constraint_blocks(
    rows: usize,
    columns: usize,
    operations: &[RectangularConstraintOperation],
    continuous_pair: Option<(&ExactMatrix, &ExactMatrix)>,
) -> ExactResult<Vec<ExactMatrix>> {
    if rows == 0 || columns == 0 {
        return Err(dimension_error(
            "rectangular constraint dimensions must be positive",
        ));
    }
    let coordinate_dimension = 2usize
        .checked_mul(rows)
        .and_then(|value| value.checked_mul(columns))
        .ok_or_else(|| dimension_error("coordinate dimension overflows"))?;
    let context = operations
        .first()
        .map(|operation| Arc::clone(operation.left.context()))
        .or_else(|| continuous_pair.map(|pair| Arc::clone(pair.0.context())))
        .ok_or_else(|| {
            constraint_error("at least one finite operation or a continuous pair is required")
        })?;
    let identity = ExactMatrix::identity(&context, coordinate_dimension)?;
    let dagger = dagger_coordinate_matrix(&context, rows, columns)?;
    let mut blocks = Vec::with_capacity(operations.len() + usize::from(continuous_pair.is_some()));
    for operation in operations {
        if operation.left.context() != &context
            || operation.right.context() != &context
            || operation.left.rows() != rows
            || operation.left.columns() != rows
            || operation.right.rows() != columns
            || operation.right.columns() != columns
            || (operation.target == ConstraintTarget::Reverse && rows != columns)
        {
            return Err(constraint_error(
                "finite rectangular constraint operation has incompatible data",
            ));
        }
        let action =
            rectangular_transport_matrix(&operation.left, &operation.right, operation.antiunitary)?;
        blocks.push(match operation.target {
            ConstraintTarget::Same => subtract(&action, &identity)?,
            ConstraintTarget::Reverse => subtract(&action, &dagger)?,
        });
    }
    if let Some((left, right)) = continuous_pair {
        if left.context() != &context
            || right.context() != &context
            || left.rows() != rows
            || left.columns() != rows
            || right.rows() != columns
            || right.columns() != columns
            || !exact_hermitian_matrix(left)?
            || !exact_hermitian_matrix(right)?
        {
            return Err(constraint_error(
                "continuous rectangular generator pair has incompatible data",
            ));
        }
        blocks.insert(0, rectangular_generator_constraint_matrix(left, right)?);
    }
    Ok(blocks)
}

fn add_sparse_entry(row: &mut SparseExactRow, col: usize, value: Element) -> ExactResult<()> {
    if value.is_zero() {
        return Ok(());
    }
    if let Some(pos) = row.iter().position(|(c, _)| *c == col) {
        let sum = row[pos].1.add(&value)?;
        if sum.is_zero() {
            row.remove(pos);
        } else {
            row[pos].1 = sum;
        }
    } else {
        row.push((col, value));
    }
    Ok(())
}

fn sparse_rows_of(matrix: &ExactMatrix) -> Vec<Vec<(usize, &Element)>> {
    let cols = matrix.columns();
    (0..matrix.rows())
        .map(|row| {
            let offset = row * cols;
            (0..cols)
                .filter_map(|col| {
                    let val = &matrix.entries()[offset + col];
                    (!val.is_zero()).then_some((col, val))
                })
                .collect()
        })
        .collect()
}

fn sparse_conj_rows_of(matrix: &ExactMatrix) -> ExactResult<Vec<Vec<(usize, Element)>>> {
    let cols = matrix.columns();
    (0..matrix.rows())
        .map(|row| {
            let offset = row * cols;
            let mut out = Vec::new();
            for col in 0..cols {
                let val = &matrix.entries()[offset + col];
                if !val.is_zero() {
                    out.push((col, val.conjugate()?));
                }
            }
            Ok(out)
        })
        .collect()
}

fn sparse_rectangular_operation_rows(
    rows: usize,
    columns: usize,
    entry_count: usize,
    operation: &RectangularConstraintOperation,
    one: &Element,
    minus_one: &Element,
) -> ExactResult<Vec<SparseExactRow>> {
    let left_nz = sparse_rows_of(&operation.left);
    let right_conj_nz = sparse_conj_rows_of(&operation.right)?;
    let mut sparse_rows = Vec::new();
    for (i, l_row) in left_nz.iter().enumerate() {
        for (j, r_row) in right_conj_nz.iter().enumerate() {
            let p = i * columns + j;
            let mut row_re = Vec::new();
            let mut row_im = Vec::new();
            for &(a, lv) in l_row {
                let a_base = a * columns;
                for (b, rv) in r_row {
                    let c_val = lv.multiply(rv)?;
                    if c_val.is_zero() {
                        continue;
                    }
                    let (re_val, im_val) = real_and_imaginary_parts(&c_val)?;
                    let q = a_base + *b;
                    if operation.antiunitary {
                        add_sparse_entry(&mut row_re, q, re_val.clone())?;
                        add_sparse_entry(&mut row_re, entry_count + q, im_val.clone())?;
                        add_sparse_entry(&mut row_im, q, im_val)?;
                        add_sparse_entry(&mut row_im, entry_count + q, re_val.negate()?)?;
                    } else {
                        add_sparse_entry(&mut row_re, q, re_val.clone())?;
                        add_sparse_entry(&mut row_re, entry_count + q, im_val.negate()?)?;
                        add_sparse_entry(&mut row_im, q, im_val)?;
                        add_sparse_entry(&mut row_im, entry_count + q, re_val)?;
                    }
                }
            }
            match operation.target {
                ConstraintTarget::Same => {
                    add_sparse_entry(&mut row_re, p, minus_one.clone())?;
                    add_sparse_entry(&mut row_im, entry_count + p, minus_one.clone())?;
                }
                ConstraintTarget::Reverse => {
                    let p_t = j * rows + i;
                    add_sparse_entry(&mut row_re, p_t, minus_one.clone())?;
                    add_sparse_entry(&mut row_im, entry_count + p_t, one.clone())?;
                }
            }
            if !row_re.is_empty() {
                sparse_rows.push(row_re);
            }
            if !row_im.is_empty() {
                sparse_rows.push(row_im);
            }
        }
    }
    Ok(sparse_rows)
}

fn sparse_rectangular_generator_rows(
    columns: usize,
    entry_count: usize,
    left: &ExactMatrix,
    right: &ExactMatrix,
) -> ExactResult<Vec<SparseExactRow>> {
    let left_nz = sparse_rows_of(left);
    // (right^T)[j, b] = right[b, j]
    let right_t_nz: Vec<Vec<(usize, &Element)>> = (0..columns)
        .map(|j| {
            (0..columns)
                .filter_map(|b| {
                    let val = &right.entries()[b * columns + j];
                    (!val.is_zero()).then_some((b, val))
                })
                .collect()
        })
        .collect();
    let mut sparse_rows = Vec::new();
    for (i, l_row) in left_nz.iter().enumerate() {
        let i_base = i * columns;
        for (j, rt_row) in right_t_nz.iter().enumerate() {
            let mut complex_row: SparseExactRow = Vec::new();
            for &(a, lv) in l_row {
                add_sparse_entry(&mut complex_row, a * columns + j, lv.clone())?;
            }
            for &(b, rv) in rt_row {
                add_sparse_entry(&mut complex_row, i_base + b, rv.negate()?)?;
            }
            if complex_row.is_empty() {
                continue;
            }
            let mut row_re = Vec::new();
            let mut row_im = Vec::new();
            for (q, c_val) in complex_row {
                let (re_val, im_val) = real_and_imaginary_parts(&c_val)?;
                add_sparse_entry(&mut row_re, q, re_val.clone())?;
                add_sparse_entry(&mut row_re, entry_count + q, im_val.negate()?)?;
                add_sparse_entry(&mut row_im, q, im_val)?;
                add_sparse_entry(&mut row_im, entry_count + q, re_val)?;
            }
            if !row_re.is_empty() {
                sparse_rows.push(row_re);
            }
            if !row_im.is_empty() {
                sparse_rows.push(row_im);
            }
        }
    }
    Ok(sparse_rows)
}

/// Directly compile sparse real-coordinate constraint rows from rectangular
/// transport operations and an optional continuous Hermitian generator pair,
/// avoiding dense `2mn x 2mn` Kronecker and block-matrix materialization.
pub fn compile_rectangular_sparse_constraint_blocks(
    rows: usize,
    columns: usize,
    operations: &[RectangularConstraintOperation],
    continuous_pair: Option<(&ExactMatrix, &ExactMatrix)>,
) -> ExactResult<(
    Arc<cyclotomic_nullspace::CyclotomicContext>,
    usize,
    Vec<Vec<SparseExactRow>>,
)> {
    if rows == 0 || columns == 0 {
        return Err(dimension_error(
            "rectangular constraint dimensions must be positive",
        ));
    }
    let entry_count = rows
        .checked_mul(columns)
        .ok_or_else(|| dimension_error("coordinate dimension overflows"))?;
    let coordinate_dimension = entry_count
        .checked_mul(2)
        .ok_or_else(|| dimension_error("coordinate dimension overflows"))?;
    let context = operations
        .first()
        .map(|operation| Arc::clone(operation.left.context()))
        .or_else(|| continuous_pair.map(|pair| Arc::clone(pair.0.context())))
        .ok_or_else(|| {
            constraint_error("at least one finite operation or a continuous pair is required")
        })?;
    let one = Element::one(&context)?;
    let minus_one = one.negate()?;
    let block_count = operations
        .len()
        .checked_add(usize::from(continuous_pair.is_some()))
        .ok_or_else(|| dimension_error("constraint block count overflows"))?;
    let mut blocks = Vec::with_capacity(block_count);
    if let Some((left, right)) = continuous_pair {
        if left.context() != &context
            || right.context() != &context
            || left.rows() != rows
            || left.columns() != rows
            || right.rows() != columns
            || right.columns() != columns
            || !exact_hermitian_matrix(left)?
            || !exact_hermitian_matrix(right)?
        {
            return Err(constraint_error(
                "continuous rectangular generator pair has incompatible data",
            ));
        }
        blocks.push(sparse_rectangular_generator_rows(
            columns,
            entry_count,
            left,
            right,
        )?);
    }
    for operation in operations {
        if operation.left.context() != &context
            || operation.right.context() != &context
            || operation.left.rows() != rows
            || operation.left.columns() != rows
            || operation.right.rows() != columns
            || operation.right.columns() != columns
            || (operation.target == ConstraintTarget::Reverse && rows != columns)
        {
            return Err(constraint_error(
                "finite rectangular constraint operation has incompatible data",
            ));
        }
        blocks.push(sparse_rectangular_operation_rows(
            rows,
            columns,
            entry_count,
            operation,
            &one,
            &minus_one,
        )?);
    }
    Ok((context, coordinate_dimension, blocks))
}

/// Solve the exact canonical constraint kernel from rectangular transport operations.
///
/// `SparseIncremental` builds sparse constraint rows directly and solves via sparse
/// exact elimination; `Iterative`, `Stacked`, and `Cyclotomic` retain the original
/// dense algorithms for independent cross-validation.
///
/// When `retain_dense_blocks` is `false`, `constraint_blocks`, `constraint_matrix`,
/// and `residual` are left empty (`0` rows) while preserving bit-identical
/// `basis_matrix`, `nullspace_rows`, `rank`, `nullity`, `iteration_nullities`, and
/// exact certification flags.
pub fn solve_rectangular_constraint_kernel(
    rows: usize,
    columns: usize,
    operations: &[RectangularConstraintOperation],
    continuous_pair: Option<(&ExactMatrix, &ExactMatrix)>,
    method: ConstraintKernelMethod,
    validation_level: ConstraintValidationLevel,
    retain_dense_blocks: bool,
) -> ExactResult<ConstraintKernelResult> {
    if validation_level == ConstraintValidationLevel::Numerical {
        return Err(ExactError::new(
            "InvalidValidationLevel",
            "Numerical is output metadata, not a validation option",
        ));
    }
    if method != ConstraintKernelMethod::SparseIncremental {
        let blocks =
            compile_rectangular_constraint_blocks(rows, columns, operations, continuous_pair)?;
        let context = Arc::clone(blocks[0].context());
        let coordinate_dimension = 2usize
            .checked_mul(rows)
            .and_then(|value| value.checked_mul(columns))
            .ok_or_else(|| dimension_error("coordinate dimension overflows"))?;
        let mut solved = solve_constraint_kernel_with_options(
            &context,
            &blocks,
            coordinate_dimension,
            method,
            validation_level,
        )?;
        if !retain_dense_blocks {
            solved.constraint_blocks = Vec::new();
            solved.constraint_matrix = ExactMatrix::zero(&context, 0, coordinate_dimension)?;
            solved.residual = ExactMatrix::zero(&context, 0, solved.nullity)?;
        }
        return Ok(solved);
    }
    let (context, coordinate_dimension, sparse_blocks) =
        compile_rectangular_sparse_constraint_blocks(rows, columns, operations, continuous_pair)?;
    let result = common_kernel_sparse(&context, coordinate_dimension, &sparse_blocks)?;
    let residual_computed = validation_level != ConstraintValidationLevel::None;
    let exact_residual_verified = residual_computed && result.exact_residual_verified;
    let independent_checked = validation_level == ConstraintValidationLevel::Full;
    let independent_verified = independent_checked
        && (result.nullity == 0
            || cyclotomic_nullspace::rref(&result.nullspace_rows)?.rank == result.nullity);
    let rank_nullity_checked = validation_level == ConstraintValidationLevel::Full;
    let independent_rank = if rank_nullity_checked {
        sparse_rank(&context, coordinate_dimension, &sparse_blocks)?
    } else {
        result.rank
    };
    let rank_nullity_verified = rank_nullity_checked
        && independent_rank.checked_add(result.nullity) == Some(coordinate_dimension);
    verify_exact_kernel(
        validation_level,
        exact_residual_verified,
        independent_verified,
        rank_nullity_verified,
    )?;
    let (constraint_blocks, constraint_matrix, residual) = if retain_dense_blocks {
        let blocks =
            compile_rectangular_constraint_blocks(rows, columns, operations, continuous_pair)?;
        let constraint_matrix =
            assemble_constraint_matrix(&context, &blocks, coordinate_dimension)?;
        let residual = if residual_computed {
            ExactMatrix::zero(&context, constraint_matrix.rows(), result.nullity)?
        } else {
            ExactMatrix::zero(&context, 0, result.nullity)?
        };
        (blocks, constraint_matrix, residual)
    } else {
        (
            Vec::new(),
            ExactMatrix::zero(&context, 0, coordinate_dimension)?,
            ExactMatrix::zero(&context, 0, result.nullity)?,
        )
    };
    Ok(ConstraintKernelResult {
        coordinate_dimension,
        iteration_nullities: result.iteration_nullities,
        constraint_blocks,
        constraint_matrix,
        nullspace_rows: KernelMatrix::Exact(result.nullspace_rows),
        basis_matrix: KernelMatrix::Exact(result.basis_matrix),
        rank: independent_rank,
        nullity: result.nullity,
        residual,
        exact_residual_verified,
        independent_verified,
        rank_nullity_verified,
        method,
        validation_level,
        residual_computed,
        independent_checked,
        rank_nullity_checked,
        numerical_diagnostics: None,
    })
}

pub fn assemble_constraint_matrix(
    context: &Arc<cyclotomic_nullspace::CyclotomicContext>,
    blocks: &[ExactMatrix],
    coordinate_dimension: usize,
) -> ExactResult<ExactMatrix> {
    if coordinate_dimension == 0 {
        return Err(dimension_error("coordinate dimension must be positive"));
    }
    vertical_stack(blocks, context, coordinate_dimension)
}

// These independent flags mirror the stable Mathematica diagnostic fields;
// collapsing them into one state would lose ValidationLevel semantics.
#[allow(clippy::struct_excessive_bools)]
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConstraintKernelResult {
    pub coordinate_dimension: usize,
    pub iteration_nullities: Vec<usize>,
    pub constraint_blocks: Vec<ExactMatrix>,
    pub constraint_matrix: ExactMatrix,
    pub nullspace_rows: KernelMatrix,
    pub basis_matrix: KernelMatrix,
    pub rank: usize,
    pub nullity: usize,
    pub residual: ExactMatrix,
    pub exact_residual_verified: bool,
    pub independent_verified: bool,
    pub rank_nullity_verified: bool,
    pub method: ConstraintKernelMethod,
    pub validation_level: ConstraintValidationLevel,
    pub residual_computed: bool,
    pub independent_checked: bool,
    pub rank_nullity_checked: bool,
    pub numerical_diagnostics: Option<NumericalDiagnostics>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConstraintKernelMethod {
    SparseIncremental,
    Iterative,
    Stacked,
    Cyclotomic,
    NumericalReconstruction,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConstraintValidationLevel {
    None,
    Basic,
    Full,
    Numerical,
}

fn verify_exact_kernel(
    validation_level: ConstraintValidationLevel,
    exact_residual_verified: bool,
    independent_verified: bool,
    rank_nullity_verified: bool,
) -> ExactResult<()> {
    let verified = match validation_level {
        ConstraintValidationLevel::None => true,
        ConstraintValidationLevel::Basic => exact_residual_verified,
        ConstraintValidationLevel::Full => {
            exact_residual_verified && independent_verified && rank_nullity_verified
        }
        ConstraintValidationLevel::Numerical => {
            unreachable!("numerical results bypass exact certification")
        }
    };
    if !verified {
        return Err(ExactError::new(
            "VerificationFailure",
            "exact constraint-kernel certification failed",
        ));
    }
    Ok(())
}

fn constraint_result(
    blocks: &[ExactMatrix],
    coordinate_dimension: usize,
    result: CommonKernelResult,
    method: ConstraintKernelMethod,
    validation_level: ConstraintValidationLevel,
) -> ExactResult<ConstraintKernelResult> {
    let context = Arc::clone(result.basis_matrix.context());
    let constraint_matrix = assemble_constraint_matrix(&context, blocks, coordinate_dimension)?;
    let residual_computed = validation_level != ConstraintValidationLevel::None;
    let residual = if residual_computed {
        cyclotomic_nullspace::multiply(&constraint_matrix, &result.basis_matrix)?
    } else {
        ExactMatrix::zero(&context, 0, result.nullity)?
    };
    let exact_residual_verified =
        residual_computed && residual.is_zero() && result.exact_residual_verified;
    let independent_checked = validation_level == ConstraintValidationLevel::Full;
    let independent_verified = independent_checked
        && (result.nullity == 0
            || cyclotomic_nullspace::rref(&result.nullspace_rows)?.rank == result.nullity);
    let rank_nullity_checked = validation_level == ConstraintValidationLevel::Full;
    let independent_rank = if rank_nullity_checked {
        cyclotomic_nullspace::rref(&constraint_matrix)?.rank
    } else {
        result.rank
    };
    let rank_nullity_verified = rank_nullity_checked
        && independent_rank.checked_add(result.nullity) == Some(coordinate_dimension);
    verify_exact_kernel(
        validation_level,
        exact_residual_verified,
        independent_verified,
        rank_nullity_verified,
    )?;
    Ok(ConstraintKernelResult {
        coordinate_dimension,
        iteration_nullities: result.iteration_nullities,
        constraint_blocks: blocks.to_vec(),
        constraint_matrix,
        nullspace_rows: KernelMatrix::Exact(result.nullspace_rows),
        basis_matrix: KernelMatrix::Exact(result.basis_matrix),
        rank: independent_rank,
        nullity: result.nullity,
        residual,
        exact_residual_verified,
        independent_verified,
        rank_nullity_verified,
        method,
        validation_level,
        residual_computed,
        independent_checked,
        rank_nullity_checked,
        numerical_diagnostics: None,
    })
}

pub fn solve_constraint_kernel(
    context: &Arc<cyclotomic_nullspace::CyclotomicContext>,
    blocks: &[ExactMatrix],
    coordinate_dimension: usize,
) -> ExactResult<ConstraintKernelResult> {
    solve_constraint_kernel_with_method(
        context,
        blocks,
        coordinate_dimension,
        ConstraintKernelMethod::SparseIncremental,
    )
}

pub fn solve_constraint_kernel_with_method(
    context: &Arc<cyclotomic_nullspace::CyclotomicContext>,
    blocks: &[ExactMatrix],
    coordinate_dimension: usize,
    method: ConstraintKernelMethod,
) -> ExactResult<ConstraintKernelResult> {
    solve_constraint_kernel_with_options(
        context,
        blocks,
        coordinate_dimension,
        method,
        ConstraintValidationLevel::Full,
    )
}

fn nonzero_constraint_rows(matrix: &ExactMatrix) -> Vec<SparseExactRow> {
    // The caller checks the column count is the positive coordinate dimension.
    matrix
        .entries()
        .chunks_exact(matrix.columns())
        .filter_map(|entries| {
            let row: SparseExactRow = entries
                .iter()
                .enumerate()
                .filter(|(_, element)| !element.is_zero())
                .map(|(column, element)| (column, element.clone()))
                .collect();
            (!row.is_empty()).then_some(row)
        })
        .collect()
}

pub fn solve_constraint_kernel_with_options(
    context: &Arc<cyclotomic_nullspace::CyclotomicContext>,
    blocks: &[ExactMatrix],
    coordinate_dimension: usize,
    method: ConstraintKernelMethod,
    validation_level: ConstraintValidationLevel,
) -> ExactResult<ConstraintKernelResult> {
    if coordinate_dimension == 0 {
        return Err(dimension_error("coordinate dimension must be positive"));
    }
    for block in blocks {
        if block.context() != context || block.columns() != coordinate_dimension {
            return Err(constraint_error(
                "constraint block has incompatible context or column count",
            ));
        }
    }
    if method == ConstraintKernelMethod::NumericalReconstruction {
        if validation_level != ConstraintValidationLevel::Basic {
            return Err(ExactError::new(
                "IncompatibleOptions",
                "NumericalReconstruction requires ValidationLevel Basic; results are marked Numerical, not exact",
            ));
        }
        let numerical = numerical_reconstruction(context, blocks, coordinate_dimension)?;
        let nullity = numerical.basis_matrix.columns();
        return Ok(ConstraintKernelResult {
            coordinate_dimension,
            iteration_nullities: numerical.iteration_nullities,
            constraint_blocks: blocks.to_vec(),
            constraint_matrix: assemble_constraint_matrix(context, blocks, coordinate_dimension)?,
            nullspace_rows: KernelMatrix::Numerical(numerical.nullspace_rows),
            basis_matrix: KernelMatrix::Numerical(numerical.basis_matrix),
            rank: coordinate_dimension - nullity,
            nullity,
            residual: ExactMatrix::zero(context, 0, nullity)?,
            exact_residual_verified: false,
            independent_verified: false,
            rank_nullity_verified: false,
            method,
            validation_level: ConstraintValidationLevel::Numerical,
            residual_computed: false,
            independent_checked: false,
            rank_nullity_checked: false,
            numerical_diagnostics: Some(numerical.diagnostics),
        });
    }
    if validation_level == ConstraintValidationLevel::Numerical {
        return Err(ExactError::new(
            "InvalidValidationLevel",
            "Numerical is output metadata, not an exact validation option",
        ));
    }
    let problem = CompiledProblem {
        context: Arc::clone(context),
        coordinate_dimension,
        constraints: blocks.to_vec(),
    };
    let result = match method {
        ConstraintKernelMethod::SparseIncremental => {
            let sparse_blocks: Vec<_> = blocks.iter().map(nonzero_constraint_rows).collect();
            common_kernel_sparse(context, coordinate_dimension, &sparse_blocks)?
        }
        ConstraintKernelMethod::Iterative => common_kernel(&problem)?,
        ConstraintKernelMethod::Cyclotomic | ConstraintKernelMethod::Stacked
            if blocks.is_empty() =>
        {
            common_kernel(&problem)?
        }
        ConstraintKernelMethod::Cyclotomic => {
            let mut result = common_kernel(&problem)?;
            result.iteration_nullities = vec![coordinate_dimension, result.nullity];
            result
        }
        ConstraintKernelMethod::Stacked => {
            let stacked = assemble_constraint_matrix(context, blocks, coordinate_dimension)?;
            let kernel = null_space(&stacked)?;
            CommonKernelResult {
                basis_matrix: kernel.basis_matrix,
                nullspace_rows: kernel.nullspace_rows,
                iteration_nullities: vec![coordinate_dimension, kernel.nullity],
                rank: kernel.rank,
                nullity: kernel.nullity,
                exact_residual_verified: kernel.exact_residual_verified,
            }
        }
        ConstraintKernelMethod::NumericalReconstruction => {
            unreachable!("handled before exact solver dispatch")
        }
    };
    constraint_result(
        blocks,
        coordinate_dimension,
        result,
        method,
        validation_level,
    )
}

fn validate_actions(actions: &[ExactMatrix]) -> ExactResult<usize> {
    let Some(first) = actions.first() else {
        return Err(constraint_error("action list must be nonempty"));
    };
    if !exact_square_matrix(first)
        || actions.iter().any(|action| {
            !exact_square_matrix(action)
                || action.rows() != first.rows()
                || action.context() != first.context()
        })
    {
        return Err(constraint_error(
            "actions must be same-sized nonempty square matrices in one context",
        ));
    }
    Ok(first.rows())
}

fn stabilizer_blocks(actions: &[ExactMatrix]) -> ExactResult<Vec<ExactMatrix>> {
    let dimension = validate_actions(actions)?;
    let identity = ExactMatrix::identity(actions[0].context(), dimension)?;
    actions
        .iter()
        .map(|action| subtract(action, &identity))
        .collect()
}

pub fn stabilizer_constraint_matrix(actions: &[ExactMatrix]) -> ExactResult<ExactMatrix> {
    let dimension = validate_actions(actions)?;
    let blocks = stabilizer_blocks(actions)?;
    assemble_constraint_matrix(actions[0].context(), &blocks, dimension)
}

pub fn invariant_basis(actions: &[ExactMatrix]) -> ExactResult<ExactMatrix> {
    let dimension = validate_actions(actions)?;
    let blocks = stabilizer_blocks(actions)?;
    Ok(
        solve_constraint_kernel(actions[0].context(), &blocks, dimension)?
            .basis_matrix
            .as_exact()?
            .clone(),
    )
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SolveBasisStabilizerResult {
    pub operator_basis: Vec<ExactMatrix>,
    pub action_matrices: Vec<ExactMatrix>,
    pub kernel: ConstraintKernelResult,
}

pub fn solve_basis_stabilizer<F>(
    basis: &[ExactMatrix],
    transforms: &mut [F],
) -> ExactResult<SolveBasisStabilizerResult>
where
    F: FnMut(&ExactMatrix) -> ExactResult<ExactMatrix>,
{
    let Some(first) = basis.first() else {
        return Err(constraint_error("operator basis must be nonempty"));
    };
    let action_matrices = transforms
        .iter_mut()
        .map(|transform| action_matrix_in_basis(basis, transform))
        .collect::<ExactResult<Vec<_>>>()?;
    let blocks = stabilizer_blocks(&action_matrices)?;
    let kernel = solve_constraint_kernel(first.context(), &blocks, basis.len())?;
    Ok(SolveBasisStabilizerResult {
        operator_basis: basis.to_vec(),
        action_matrices,
        kernel,
    })
}

pub fn solve_basis_stabilizer_actions(
    basis: &[ExactMatrix],
    action_matrices: &[ExactMatrix],
) -> ExactResult<SolveBasisStabilizerResult> {
    let Some(first) = basis.first() else {
        return Err(constraint_error("operator basis must be nonempty"));
    };
    if action_matrices.is_empty() {
        return Err(constraint_error("action list must be nonempty"));
    }
    let blocks = stabilizer_blocks(action_matrices)?;
    if action_matrices[0].rows() != basis.len() || action_matrices[0].context() != first.context() {
        return Err(constraint_error(
            "action matrices do not act on the supplied operator basis",
        ));
    }
    let kernel = solve_constraint_kernel(first.context(), &blocks, basis.len())?;
    Ok(SolveBasisStabilizerResult {
        operator_basis: basis.to_vec(),
        action_matrices: action_matrices.to_vec(),
        kernel,
    })
}

#[cfg(test)]
mod tests {
    use super::{
        ConstraintKernelMethod, ConstraintTarget, ConstraintValidationLevel,
        RectangularConstraintOperation, compile_rectangular_constraint_blocks, invariant_basis,
        rectangular_transport_matrix, solve_constraint_kernel, solve_constraint_kernel_with_method,
        solve_constraint_kernel_with_options,
    };
    use cyclotomic_nullspace::{Element, ExactMatrix, Rational, make_context};
    use std::sync::Arc;

    fn rational_matrix(
        context: &Arc<cyclotomic_nullspace::CyclotomicContext>,
        rows: usize,
        columns: usize,
        values: &[i64],
    ) -> ExactMatrix {
        ExactMatrix::new(
            Arc::clone(context),
            rows,
            columns,
            values
                .iter()
                .map(|value| {
                    Element::from_polynomial(Arc::clone(context), &[Rational::from_i64(*value)])
                        .expect("rational element")
                })
                .collect(),
        )
        .expect("matrix")
    }

    #[test]
    fn fixed_space_and_empty_constraints_use_exact_common_kernel() {
        let context = make_context(1, 8).expect("context");
        let action = rational_matrix(&context, 2, 2, &[1, 0, 0, -1]);
        let basis = invariant_basis(&[action]).expect("invariant basis");
        assert_eq!((basis.rows(), basis.columns()), (2, 1));
        assert!(!basis.entry(0, 0).expect("entry").is_zero());
        assert!(basis.entry(1, 0).expect("entry").is_zero());

        let unconstrained = solve_constraint_kernel(&context, &[], 3).expect("kernel");
        assert_eq!(unconstrained.nullity, 3);
        assert_eq!(unconstrained.iteration_nullities, vec![3]);
    }

    #[test]
    fn iterative_and_stacked_methods_return_the_same_exact_subspace() {
        let context = make_context(1, 8).expect("context");
        let blocks = vec![
            rational_matrix(&context, 1, 3, &[1, 1, 0]),
            rational_matrix(&context, 1, 3, &[0, 1, 1]),
        ];
        let sparse_incremental = solve_constraint_kernel_with_method(
            &context,
            &blocks,
            3,
            ConstraintKernelMethod::SparseIncremental,
        )
        .expect("sparse incremental kernel");
        let iterative = solve_constraint_kernel_with_method(
            &context,
            &blocks,
            3,
            ConstraintKernelMethod::Iterative,
        )
        .expect("iterative kernel");
        let stacked = solve_constraint_kernel_with_method(
            &context,
            &blocks,
            3,
            ConstraintKernelMethod::Stacked,
        )
        .expect("stacked kernel");
        let cyclotomic = solve_constraint_kernel_with_method(
            &context,
            &blocks,
            3,
            ConstraintKernelMethod::Cyclotomic,
        )
        .expect("cyclotomic kernel");
        assert_eq!(
            sparse_incremental.method,
            ConstraintKernelMethod::SparseIncremental
        );
        assert_eq!(iterative.method, ConstraintKernelMethod::Iterative);
        assert_eq!(stacked.method, ConstraintKernelMethod::Stacked);
        assert_eq!(cyclotomic.method, ConstraintKernelMethod::Cyclotomic);
        assert_eq!(sparse_incremental.basis_matrix, iterative.basis_matrix);
        assert_eq!(iterative.basis_matrix, stacked.basis_matrix);
        assert_eq!(iterative.basis_matrix, cyclotomic.basis_matrix);
        assert_eq!(sparse_incremental.nullity, 1);
        assert_eq!(sparse_incremental.iteration_nullities, vec![3, 2, 1]);
        assert_eq!(iterative.iteration_nullities, vec![3, 2, 1]);
        assert_eq!(stacked.iteration_nullities, vec![3, 1]);
        assert_eq!(cyclotomic.iteration_nullities, vec![3, 1]);
    }

    #[test]
    fn validation_levels_match_stable_certification_boundaries() {
        let context = make_context(1, 8).expect("context");
        let blocks = vec![rational_matrix(&context, 1, 2, &[1, 0])];
        let none = solve_constraint_kernel_with_options(
            &context,
            &blocks,
            2,
            ConstraintKernelMethod::Iterative,
            ConstraintValidationLevel::None,
        )
        .expect("unvalidated kernel");
        assert!(!none.residual_computed);
        assert!(!none.independent_checked);
        assert!(!none.rank_nullity_checked);

        let basic = solve_constraint_kernel_with_options(
            &context,
            &blocks,
            2,
            ConstraintKernelMethod::Iterative,
            ConstraintValidationLevel::Basic,
        )
        .expect("residual-validated kernel");
        assert!(basic.residual_computed);
        assert!(basic.exact_residual_verified);
        assert!(!basic.independent_checked);
        assert!(!basic.rank_nullity_checked);

        let full = solve_constraint_kernel_with_options(
            &context,
            &blocks,
            2,
            ConstraintKernelMethod::Iterative,
            ConstraintValidationLevel::Full,
        )
        .expect("fully validated kernel");
        assert!(full.exact_residual_verified);
        assert!(full.independent_verified);
        assert!(full.rank_nullity_verified);
        assert!(full.independent_checked);
        assert!(full.rank_nullity_checked);
        assert_eq!(none.basis_matrix, basic.basis_matrix);
        assert_eq!(basic.basis_matrix, full.basis_matrix);
    }

    #[test]
    fn rectangular_operations_match_real_coordinate_contract() {
        let context = make_context(4, 8).expect("context");
        let identity = ExactMatrix::identity(&context, 1).expect("identity");
        let unitary =
            rectangular_transport_matrix(&identity, &identity, false).expect("unitary transport");
        assert_eq!(
            unitary,
            ExactMatrix::identity(&context, 2).expect("real identity")
        );
        let antiunitary = rectangular_transport_matrix(&identity, &identity, true)
            .expect("antiunitary transport");
        assert!(!antiunitary.entry(0, 0).expect("entry").is_zero());
        assert_eq!(
            antiunitary.entry(1, 1).expect("entry"),
            &Element::one(&context).expect("1").negate().expect("-1")
        );

        let blocks = compile_rectangular_constraint_blocks(
            1,
            1,
            &[RectangularConstraintOperation {
                left: identity.clone(),
                right: identity,
                antiunitary: true,
                target: ConstraintTarget::Same,
            }],
            None,
        )
        .expect("blocks");
        let kernel = solve_constraint_kernel(&context, &blocks, 2).expect("kernel");
        assert_eq!(kernel.nullity, 1);
    }

    #[test]
    fn incompatible_reverse_shape_fails_explicitly() {
        let context = make_context(4, 8).expect("context");
        let error = compile_rectangular_constraint_blocks(
            1,
            2,
            &[RectangularConstraintOperation {
                left: ExactMatrix::identity(&context, 1).expect("left"),
                right: ExactMatrix::identity(&context, 2).expect("right"),
                antiunitary: false,
                target: ConstraintTarget::Reverse,
            }],
            None,
        )
        .expect_err("rectangular reverse must fail");
        assert_eq!(error.tag(), "InvalidConstraintData");
    }

    fn assert_basis_satisfies_constraints(
        basis: &ExactMatrix,
        rows: usize,
        columns: usize,
        ops: &[RectangularConstraintOperation],
        continuous_pair: Option<(&ExactMatrix, &ExactMatrix)>,
    ) {
        let context = basis.context();
        for col in 0..basis.columns() {
            let coords: Vec<Element> = (0..basis.rows())
                .map(|r| basis.entry(r, col).expect("coord").clone())
                .collect();
            let h = crate::basis::real_coordinates_to_matrix(context, &coords, rows, columns)
                .expect("reconstruct H");
            for op in ops {
                let h_in = if op.antiunitary {
                    crate::matrix::conjugate(&h).expect("conj H")
                } else {
                    h.clone()
                };
                let lhs = cyclotomic_nullspace::multiply(
                    &cyclotomic_nullspace::multiply(&op.left, &h_in).expect("L H"),
                    &crate::matrix::conjugate_transpose(&op.right).expect("R^dag"),
                )
                .expect("L H R^dag");
                let rhs = match op.target {
                    ConstraintTarget::Same => h.clone(),
                    ConstraintTarget::Reverse => {
                        crate::matrix::conjugate_transpose(&h).expect("H^dag")
                    }
                };
                assert_eq!(lhs, rhs);
            }
            if let Some((gl, gr)) = continuous_pair {
                let lhs = cyclotomic_nullspace::multiply(gl, &h).expect("G_L H");
                let rhs = cyclotomic_nullspace::multiply(&h, gr).expect("H G_R");
                assert_eq!(lhs, rhs);
            }
        }
    }

    #[test]
    #[allow(clippy::too_many_lines)]
    fn sparse_rectangular_solver_matches_dense_solver_bit_identically() {
        let context = make_context(8, 8).expect("context");
        let i = Element::root_of_unity(&context, 4, 1).expect("i");
        let minus_i = i.negate().expect("-i");
        let z8 = Element::root_of_unity(&context, 8, 1).expect("zeta8");
        let zero = Element::zero(&context).expect("0");
        let one = Element::one(&context).expect("1");
        let minus_one = one.negate().expect("-1");

        // Square 2x2 with complex unitary Same (z8 * sigma_y), antiunitary Reverse (diag(1, -1)),
        // unitary Reverse (Hermiticity), and continuous Hermitian generator (sigma_y).
        // Leaves H = [[a, i*beta], [-i*beta, a]] with real a, beta (nullity = 2).
        let sy = ExactMatrix::new(
            Arc::clone(&context),
            2,
            2,
            vec![zero.clone(), minus_i.clone(), i.clone(), zero.clone()],
        )
        .expect("sy");
        let z8_sy = crate::matrix::scale(&sy, &z8).expect("z8 * sy");
        let sz = ExactMatrix::new(
            Arc::clone(&context),
            2,
            2,
            vec![one.clone(), zero.clone(), zero.clone(), minus_one.clone()],
        )
        .expect("sz");
        let id2 = ExactMatrix::identity(&context, 2).expect("I2");
        let ops = [
            RectangularConstraintOperation {
                left: z8_sy.clone(),
                right: z8_sy,
                antiunitary: false,
                target: ConstraintTarget::Same,
            },
            RectangularConstraintOperation {
                left: sz.clone(),
                right: sz,
                antiunitary: true,
                target: ConstraintTarget::Same,
            },
            RectangularConstraintOperation {
                left: id2.clone(),
                right: id2,
                antiunitary: false,
                target: ConstraintTarget::Reverse,
            },
        ];
        let dense_blocks =
            compile_rectangular_constraint_blocks(2, 2, &ops, Some((&sy, &sy))).expect("dense");
        let dense = solve_constraint_kernel_with_options(
            &context,
            &dense_blocks,
            8,
            ConstraintKernelMethod::Iterative,
            ConstraintValidationLevel::Full,
        )
        .expect("dense solve");
        assert_eq!(dense.nullity, 2);
        for retain in [false, true] {
            let sparse = super::solve_rectangular_constraint_kernel(
                2,
                2,
                &ops,
                Some((&sy, &sy)),
                ConstraintKernelMethod::SparseIncremental,
                ConstraintValidationLevel::Full,
                retain,
            )
            .expect("sparse solve");
            assert_eq!(sparse.method, ConstraintKernelMethod::SparseIncremental);
            assert_eq!(sparse.basis_matrix, dense.basis_matrix);
            assert_eq!(sparse.nullspace_rows, dense.nullspace_rows);
            assert_eq!(sparse.rank, dense.rank);
            assert_eq!(sparse.nullity, dense.nullity);
            assert_eq!(sparse.iteration_nullities, dense.iteration_nullities);
            assert!(sparse.exact_residual_verified);
            assert!(sparse.independent_verified);
            assert!(sparse.rank_nullity_verified);
            assert_eq!(
                sparse.constraint_blocks.len(),
                if retain { dense_blocks.len() } else { 0 }
            );
            assert_basis_satisfies_constraints(
                sparse.basis_matrix.as_exact().unwrap(),
                2,
                2,
                &ops,
                Some((&sy, &sy)),
            );

            for dense_method in [
                ConstraintKernelMethod::Iterative,
                ConstraintKernelMethod::Stacked,
                ConstraintKernelMethod::Cyclotomic,
            ] {
                let checked = super::solve_rectangular_constraint_kernel(
                    2,
                    2,
                    &ops,
                    Some((&sy, &sy)),
                    dense_method,
                    ConstraintValidationLevel::Full,
                    retain,
                )
                .expect("dense rectangular solve");
                assert_eq!(checked.method, dense_method);
                assert_eq!(checked.basis_matrix, sparse.basis_matrix);
                assert_eq!(checked.rank, sparse.rank);
                assert_eq!(checked.nullity, sparse.nullity);
                assert_eq!(
                    checked.constraint_blocks.len(),
                    if retain { dense_blocks.len() } else { 0 }
                );
                if matches!(
                    dense_method,
                    ConstraintKernelMethod::Stacked | ConstraintKernelMethod::Cyclotomic
                ) {
                    assert_eq!(checked.iteration_nullities, vec![8, 2]);
                } else {
                    assert_eq!(checked.iteration_nullities, sparse.iteration_nullities);
                }
            }
        }
    }

    #[test]
    fn sparse_rectangular_2x3_and_non_div4_conductor_match_dense() {
        let context = make_context(8, 8).expect("context");
        let i = Element::root_of_unity(&context, 4, 1).expect("i");
        let minus_i = i.negate().expect("-i");
        let z8 = Element::root_of_unity(&context, 8, 1).expect("zeta8");
        let zero = Element::zero(&context).expect("0");
        let one = Element::one(&context).expect("1");
        let minus_one = one.negate().expect("-1");

        // Rectangular 2x3 with complex unitary + antiunitary operations leaving real H_{0,0}, H_{1,1} (nullity = 2).
        let rect_ops = [
            RectangularConstraintOperation {
                left: ExactMatrix::new(
                    Arc::clone(&context),
                    2,
                    2,
                    vec![z8.clone(), zero.clone(), zero.clone(), minus_i.clone()],
                )
                .expect("rect left"),
                right: ExactMatrix::new(
                    Arc::clone(&context),
                    3,
                    3,
                    vec![
                        z8.clone(),
                        zero.clone(),
                        zero.clone(),
                        zero.clone(),
                        minus_i.clone(),
                        zero.clone(),
                        zero.clone(),
                        zero.clone(),
                        one.clone(),
                    ],
                )
                .expect("rect right"),
                antiunitary: false,
                target: ConstraintTarget::Same,
            },
            RectangularConstraintOperation {
                left: ExactMatrix::new(
                    Arc::clone(&context),
                    2,
                    2,
                    vec![one.clone(), zero.clone(), zero.clone(), minus_one.clone()],
                )
                .expect("rect left 2"),
                right: ExactMatrix::new(
                    Arc::clone(&context),
                    3,
                    3,
                    vec![
                        one.clone(),
                        zero.clone(),
                        zero.clone(),
                        zero.clone(),
                        minus_one.clone(),
                        zero.clone(),
                        zero.clone(),
                        zero.clone(),
                        one.clone(),
                    ],
                )
                .expect("rect right 2"),
                antiunitary: true,
                target: ConstraintTarget::Same,
            },
        ];
        let rect_dense_blocks =
            compile_rectangular_constraint_blocks(2, 3, &rect_ops, None).expect("rect dense");
        let rect_dense = solve_constraint_kernel_with_options(
            &context,
            &rect_dense_blocks,
            12,
            ConstraintKernelMethod::Iterative,
            ConstraintValidationLevel::Full,
        )
        .expect("rect dense solve");
        assert_eq!(rect_dense.nullity, 2);
        let rect_sparse = super::solve_rectangular_constraint_kernel(
            2,
            3,
            &rect_ops,
            None,
            ConstraintKernelMethod::SparseIncremental,
            ConstraintValidationLevel::Full,
            true,
        )
        .expect("rect sparse solve");
        assert_eq!(rect_sparse.basis_matrix, rect_dense.basis_matrix);
        assert_eq!(rect_sparse.rank, rect_dense.rank);
        assert_eq!(
            rect_sparse.iteration_nullities,
            rect_dense.iteration_nullities
        );
        assert_eq!(rect_sparse.constraint_blocks.len(), rect_dense_blocks.len());
        assert_basis_satisfies_constraints(
            rect_sparse.basis_matrix.as_exact().unwrap(),
            2,
            3,
            &rect_ops,
            None,
        );

        // Non-real element in a conductor not divisible by 4 must fail cleanly.
        let ctx3 = make_context(3, 8).expect("ctx3");
        let z3 = Element::root_of_unity(&ctx3, 3, 1).expect("z3");
        let bad_op = [RectangularConstraintOperation {
            left: ExactMatrix::new(Arc::clone(&ctx3), 1, 1, vec![z3]).expect("l3"),
            right: ExactMatrix::identity(&ctx3, 1).expect("r3"),
            antiunitary: false,
            target: ConstraintTarget::Same,
        }];
        let err = super::solve_rectangular_constraint_kernel(
            1,
            1,
            &bad_op,
            None,
            ConstraintKernelMethod::SparseIncremental,
            ConstraintValidationLevel::Basic,
            false,
        )
        .expect_err("conductor 3 cannot represent imaginary part");
        assert_eq!(err.tag(), "FieldRepresentationInsufficient");
    }

    #[test]
    fn oversized_constraint_dimensions_return_error_without_panicking() {
        let context = make_context(4, 8).expect("context");
        let half_max = (usize::MAX / 2) + 1;

        assert_eq!(
            super::compile_rectangular_sparse_constraint_blocks(half_max, 2, &[], None)
                .expect_err("sparse dim overflow")
                .tag(),
            "DimensionMismatch"
        );
        assert_eq!(
            compile_rectangular_constraint_blocks(half_max, 2, &[], None)
                .expect_err("dense dim overflow")
                .tag(),
            "DimensionMismatch"
        );
        assert_eq!(
            crate::basis::dagger_coordinate_matrix(&context, 1, usize::MAX)
                .expect_err("dagger dim overflow")
                .tag(),
            "DimensionMismatch"
        );
        assert_eq!(
            crate::basis::dagger_coordinate_matrix(&context, 1usize << 16, 1usize << 16)
                .expect_err("dagger size overflow")
                .tag(),
            "DimensionMismatch"
        );
        assert_eq!(
            crate::basis::real_coordinates_to_matrix(&context, &[], 1, usize::MAX)
                .expect_err("real_coordinates overflow")
                .tag(),
            "DimensionMismatch"
        );
        let wide_zero = ExactMatrix::zero(&context, 0, half_max).expect("0 x half_max");
        assert_eq!(
            crate::matrix::block_matrix_2x2(&wide_zero, &wide_zero, &wide_zero, &wide_zero)
                .expect_err("2x2 block col overflow")
                .tag(),
            "DimensionMismatch"
        );
        let tall_zero = ExactMatrix::zero(&context, usize::MAX, 0).expect("MAX x 0");
        let id1 = ExactMatrix::identity(&context, 1).expect("1x1");
        let kron = crate::matrix::kronecker(&id1, &tall_zero).expect("kron MAX x 0");
        assert_eq!((kron.rows(), kron.columns()), (usize::MAX, 0));
        let half_tall = ExactMatrix::zero(&context, usize::MAX / 2, 0).expect("half_tall");
        let stacked_empty =
            crate::matrix::block_matrix_2x2(&half_tall, &half_tall, &half_tall, &half_tall)
                .expect("2x2 empty tall");
        assert_eq!(
            (stacked_empty.rows(), stacked_empty.columns()),
            (usize::MAX - 1, 0)
        );

        for method in [
            ConstraintKernelMethod::SparseIncremental,
            ConstraintKernelMethod::Iterative,
            ConstraintKernelMethod::Stacked,
            ConstraintKernelMethod::Cyclotomic,
        ] {
            assert!(
                solve_constraint_kernel_with_options(
                    &context,
                    &[],
                    usize::MAX,
                    method,
                    ConstraintValidationLevel::Basic,
                )
                .is_err()
            );
        }
    }
}
