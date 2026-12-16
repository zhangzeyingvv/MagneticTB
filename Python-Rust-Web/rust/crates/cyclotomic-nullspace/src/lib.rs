#![allow(clippy::missing_errors_doc, clippy::missing_panics_doc)]

pub mod error;
pub mod exact;
pub mod fixture;
pub mod matrix;
mod native_backend;

pub use error::{ExactError, ExactResult};
pub use exact::{
    CyclotomicContext, Element, Polynomial, Rational, cyclotomic_polynomial, embed_element,
    euler_phi, make_context,
};
pub use matrix::{
    CommonKernelResult, CompiledProblem, ExactMatrix, KernelResult, RrefResult, SparseExactRow,
    common_kernel, common_kernel_sparse, multiply, null_space, rref, sparse_rank,
    verify_common_kernel, vertical_stack,
};

#[cfg(test)]
mod tests {
    use super::fixture::{element_from_json, matrix_from_json, matrix_to_compact_json};
    use super::{
        CompiledProblem, CyclotomicContext, Element, ExactMatrix, Rational, common_kernel,
        common_kernel_sparse, cyclotomic_polynomial, make_context, multiply, null_space, rref,
        sparse_rank,
    };
    use serde_json::json;
    use std::sync::Arc;

    /// Independent textbook dense RREF over `Element` (never calls `native_backend`).
    fn independent_dense_nullspace(
        context: &Arc<CyclotomicContext>,
        columns: usize,
        blocks: &[Vec<Vec<(usize, Element)>>],
    ) -> (ExactMatrix, usize) {
        let zero = Element::zero(context).expect("0");
        let one = Element::one(context).expect("1");
        let mut rows: Vec<Vec<Element>> = Vec::new();
        for block in blocks {
            for sparse in block {
                let mut dense = vec![zero.clone(); columns];
                for (col, val) in sparse {
                    dense[*col] = dense[*col].add(val).expect("add");
                }
                rows.push(dense);
            }
        }
        let mut pivot_row = 0;
        let mut pivot_cols = Vec::new();
        for col in 0..columns {
            let Some(found) = (pivot_row..rows.len()).find(|&r| !rows[r][col].is_zero()) else {
                continue;
            };
            rows.swap(pivot_row, found);
            let inv = rows[pivot_row][col].inverse().expect("inv");
            for cell in &mut rows[pivot_row] {
                *cell = cell.multiply(&inv).expect("mul");
            }
            let pivot_copy = rows[pivot_row].clone();
            for (r, row) in rows.iter_mut().enumerate() {
                if r == pivot_row || row[col].is_zero() {
                    continue;
                }
                let factor = row[col].clone();
                for (c, pivot_val) in pivot_copy.iter().enumerate() {
                    let sub = factor.multiply(pivot_val).expect("mul");
                    row[c] = row[c].subtract(&sub).expect("sub");
                }
            }
            pivot_cols.push(col);
            pivot_row += 1;
        }
        let free_cols: Vec<usize> = (0..columns).filter(|c| !pivot_cols.contains(c)).collect();
        let nullity = free_cols.len();
        let mut basis = vec![zero.clone(); columns * nullity];
        for (j, &fcol) in free_cols.iter().enumerate() {
            basis[fcol * nullity + j] = one.clone();
            for (r, &pcol) in pivot_cols.iter().enumerate() {
                basis[pcol * nullity + j] = rows[r][fcol].negate().expect("neg");
            }
        }
        let matrix = ExactMatrix::new(Arc::clone(context), columns, nullity, basis).expect("basis");
        (matrix, pivot_cols.len())
    }

    #[test]
    fn rational_small_and_big_arithmetic_is_exact_across_i64_boundary() {
        let near_max = Rational::from_i64(i64::MAX);
        let min_val = Rational::from_i64(i64::MIN);
        let minus_one = Rational::from_i64(-1);
        let two = Rational::from_i64(2);

        let prod = near_max.multiply(&two);
        assert_eq!(prod.divide(&two).expect("exact division"), near_max);
        assert!(prod > near_max);

        let neg_min = min_val.negate();
        assert_eq!(neg_min, min_val.divide(&minus_one).expect("min / -1"));
        assert_eq!(neg_min.negate(), min_val);
        assert_eq!(
            neg_min.add(&min_val).add(&Rational::from_i64(5)),
            Rational::from_i64(5)
        );
        // Addition/subtraction of small rationals whose common denominator exceeds i64::MAX.
        let p1 = Rational::parse("1", "9223372036854775783").expect("prime 1");
        let p2 = Rational::parse("1", "9223372036854775643").expect("prime 2");
        assert_eq!(p1.add(&p2).subtract(&p2), p1);
        assert_eq!(
            Rational::from_i64(1)
                .divide(&Rational::zero())
                .expect_err("div by zero")
                .tag(),
            "DivisionByZero"
        );
        assert_eq!(
            Rational::parse("-6", "-4").expect("neg den"),
            Rational::parse("3", "2").expect("3/2")
        );
        assert_eq!(
            Rational::parse("9223372036854775808", "2").expect("big parse"),
            Rational::from_i64(1_i64 << 62)
        );
        assert!(Rational::from_i64(-3) < Rational::from_i64(2));
        let exact_f64 = Rational::from_i64((1_i64 << 53) - 1);
        assert_eq!(exact_f64.to_f64(), Some(9_007_199_254_740_991.0_f64));
        assert_eq!(neg_min.to_f64(), Some(9_223_372_036_854_775_808.0_f64));
    }

    #[test]
    fn element_conjugate_and_zero_skipping_multiply_match_direct_definition() {
        let context = make_context(24, 24).expect("context 24");
        let z24 = Element::root_of_unity(&context, 24, 1).expect("z24");
        let z24_conj = z24.conjugate().expect("conj");
        let one = Element::one(&context).expect("1");
        let zero = Element::zero(&context).expect("0");
        assert_eq!(z24.multiply(&z24_conj).expect("unit norm"), one);
        assert_eq!(z24_conj.conjugate().expect("involution"), z24);

        let left = ExactMatrix::new(
            Arc::clone(&context),
            2,
            3,
            vec![
                z24.clone(),
                zero.clone(),
                one.negate().expect("-1"),
                zero.clone(),
                z24_conj.clone(),
                zero.clone(),
            ],
        )
        .expect("left");
        let right = ExactMatrix::new(
            Arc::clone(&context),
            3,
            2,
            vec![
                z24_conj.clone(),
                one.clone(),
                zero.clone(),
                z24.clone(),
                one.clone(),
                zero.clone(),
            ],
        )
        .expect("right");
        let got = multiply(&left, &right).expect("multiply");
        // Entry (0, 0) cancels to exact zero: z24 * z24_conj + (-1) * 1 = 0.
        assert!(got.entry(0, 0).expect("0,0").is_zero());

        let mut expected = Vec::with_capacity(4);
        for r in 0..2 {
            for c in 0..2 {
                let mut acc = zero.clone();
                for k in 0..3 {
                    let term = left
                        .entry(r, k)
                        .expect("l")
                        .multiply(right.entry(k, c).expect("r"))
                        .expect("mul");
                    acc = acc.add(&term).expect("add");
                }
                expected.push(acc);
            }
        }
        assert_eq!(
            got,
            ExactMatrix::new(Arc::clone(&context), 2, 2, expected).expect("expected")
        );

        // Conductor 1 fast path and empty shapes.
        let q = make_context(1, 1).expect("Q");
        let q_two = Element::from_polynomial(Arc::clone(&q), &[Rational::from_i64(2)]).expect("2");
        let q_neg = Element::from_polynomial(Arc::clone(&q), &[Rational::from_i64(-3)]).expect("-3");
        let q_l = ExactMatrix::new(Arc::clone(&q), 1, 2, vec![q_two, q_neg]).expect("q_l");
        let q_r = ExactMatrix::new(
            Arc::clone(&q),
            2,
            1,
            vec![
                Element::from_polynomial(Arc::clone(&q), &[Rational::from_i64(3)]).expect("3"),
                Element::from_polynomial(Arc::clone(&q), &[Rational::from_i64(2)]).expect("2"),
            ],
        )
        .expect("q_r");
        assert_eq!(
            multiply(&q_l, &q_r).expect("Q mul"),
            ExactMatrix::zero(&q, 1, 1).expect("0")
        );

        let empty_l = ExactMatrix::zero(&context, 2, 0).expect("2x0");
        let empty_r = ExactMatrix::zero(&context, 0, 3).expect("0x3");
        assert_eq!(
            multiply(&empty_l, &empty_r).expect("empty mul"),
            ExactMatrix::zero(&context, 2, 3).expect("2x3 zero")
        );
        let zero_rows = ExactMatrix::zero(&context, 0, 3).expect("0x3");
        assert_eq!(
            multiply(&zero_rows, &right).expect("0x3 * 3x2"),
            ExactMatrix::zero(&context, 0, 2).expect("0x2 zero")
        );
    }

    #[test]
    fn custom_context_conjugate_does_not_poison_make_context_cache() {
        // Use a conductor (6) before calling make_context(6, 6) so the cache starts empty for 6.
        let bogus = Arc::new(CyclotomicContext {
            conductor: 6,
            degree: 2,
            cyclotomic_polynomial: vec![Rational::one(), Rational::one(), Rational::one()],
        });
        let elem = Element::from_polynomial(Arc::clone(&bogus), &[Rational::zero(), Rational::one()])
            .expect("elem");
        // Modulo x^2 + x + 1 (where x^3 = 1), x^(6 - 1) = x^5 = x^2 = -1 - x.
        let bogus_conj = elem.conjugate().expect("bogus conjugate");
        assert_eq!(
            bogus_conj.coefficients(),
            &[Rational::from_i64(-1), Rational::from_i64(-1)]
        );
        let canonical = make_context(6, 6).expect("canonical 6");
        assert_eq!(
            canonical.cyclotomic_polynomial,
            cyclotomic_polynomial(6).expect("phi_6")
        );
        let canonical_elem =
            Element::from_polynomial(Arc::clone(&canonical), &[Rational::zero(), Rational::one()])
                .expect("canonical elem");
        // Modulo Phi_6(x) = x^2 - x + 1, x^5 = 1 - x.
        assert_eq!(
            canonical_elem.conjugate().expect("canonical conj").coefficients(),
            &[Rational::from_i64(1), Rational::from_i64(-1)]
        );
    }

    #[test]
    fn sparse_common_kernel_matches_independent_dense_oracle_across_domains() {
        let context = make_context(24, 24).expect("context");
        let z24 = Element::root_of_unity(&context, 24, 1).expect("z24");
        let z24_conj = z24.conjugate().expect("conj");
        let real_part = z24.add(&z24_conj).expect("2 cos(pi/12)");
        let zero = Element::zero(&context).expect("0");
        let one = Element::one(&context).expect("1");
        let two = one.add(&one).expect("2");
        let minus_one = one.negate().expect("-1");

        // Block 1 (pure rational), Block 2 (maximal real subfield), Block 3 (full cyclotomic)
        // with fill-in, back-substitution, dependent rows, unsorted/duplicate columns, and zeros.
        let blocks = [
            vec![
                // Unsorted columns, duplicate column summing to 2, duplicate cancelling to 0, explicit zero.
                vec![
                    (3, minus_one.clone()),
                    (1, one.clone()),
                    (0, one.clone()),
                    (1, one.clone()),
                    (4, one.clone()),
                    (4, minus_one.clone()),
                    (2, zero.clone()),
                ],
                vec![
                    (0, two.clone()),
                    (1, two.add(&two).expect("4")),
                    (3, two.negate().expect("-2")),
                ],
            ],
            vec![vec![
                (1, real_part.clone()),
                (2, one.clone()),
                (4, real_part.negate().expect("-r")),
            ]],
            vec![vec![
                (2, z24.clone()),
                (3, one.clone()),
                (4, z24_conj.clone()),
            ]],
        ];

        // Test each domain path separately: rational (blocks[..1]), real subfield (blocks[..2]), full (blocks).
        for (slice, expected_nullities) in [
            (&blocks[..1], vec![5, 4]),
            (&blocks[..2], vec![5, 4, 3]),
            (&blocks[..], vec![5, 4, 3, 2]),
        ] {
            let sparse_kernel =
                common_kernel_sparse(&context, 5, slice).expect("sparse kernel");
            let (expected_basis, expected_rank) = independent_dense_nullspace(&context, 5, slice);
            assert_eq!(sparse_kernel.basis_matrix, expected_basis);
            assert_eq!(sparse_kernel.rank, expected_rank);
            assert_eq!(sparse_kernel.nullity, 5 - expected_rank);
            assert_eq!(sparse_kernel.iteration_nullities, expected_nullities);
            assert_eq!(
                sparse_rank(&context, 5, slice).expect("rank"),
                expected_rank
            );
        }

        // Edge cases: 0 columns, empty blocks, full rank.
        let empty = common_kernel_sparse(&context, 0, &[]).expect("0 cols");
        assert_eq!((empty.rank, empty.nullity), (0, 0));
        let rank0 = common_kernel_sparse(&context, 3, &[vec![]]).expect("rank 0");
        assert_eq!((rank0.rank, rank0.nullity), (0, 3));
        assert_eq!(sparse_rank(&context, 3, &[vec![]]).expect("rank 0"), 0);
        let full = common_kernel_sparse(
            &context,
            2,
            &[
                vec![vec![(0, one.clone())], vec![(1, z24.clone())]],
                vec![vec![(0, one.clone())]],
            ],
        )
        .expect("full rank");
        assert_eq!((full.rank, full.nullity), (2, 0));
        assert_eq!(full.iteration_nullities, vec![2, 0, 0]);
        assert_eq!(
            sparse_rank(
                &context,
                2,
                &[vec![vec![(0, one)], vec![(1, z24)]]]
            )
            .expect("full rank"),
            2
        );
    }

    #[test]
    fn oversized_dimensions_return_error_without_panicking() {
        let context = make_context(24, 24).expect("context");
        let rational = make_context(1, 1).expect("Q");
        let half_max = (usize::MAX / 2) + 1;

        for ctx in [&context, &rational] {
            assert!(ExactMatrix::zero(ctx, 1, usize::MAX).is_err());
            assert!(ExactMatrix::zero(ctx, half_max, 2).is_err());
            assert!(ExactMatrix::identity(ctx, usize::MAX).is_err());
            assert!(ExactMatrix::identity(ctx, 1usize << 31).is_err());

            assert!(common_kernel_sparse(ctx, usize::MAX, &[]).is_err());
            assert!(common_kernel_sparse(ctx, half_max, &[]).is_err());
            assert!(sparse_rank(ctx, usize::MAX, &[]).is_err());
            assert!(sparse_rank(ctx, half_max, &[]).is_err());

            let dense_problem = CompiledProblem {
                context: Arc::clone(ctx),
                coordinate_dimension: usize::MAX,
                constraints: Vec::new(),
            };
            assert!(common_kernel(&dense_problem).is_err());

            let empty_wide = ExactMatrix::zero(ctx, 0, usize::MAX).expect("0 x MAX");
            assert!(rref(&empty_wide).is_err());
            assert!(null_space(&empty_wide).is_err());
            let empty_tall = empty_wide.transpose().expect("MAX x 0");
            assert_eq!((empty_tall.rows(), empty_tall.columns()), (usize::MAX, 0));
            assert_eq!(rref(&empty_tall).expect("rref MAX x 0").rank, 0);
            assert_eq!(null_space(&empty_tall).expect("null_space MAX x 0").nullity, 0);
        }
    }

    #[test]
    fn compact_json_roundtrips_and_rejects_malformed_duplicates() {
        let context = make_context(12, 12).expect("context");
        let z12 = Element::root_of_unity(&context, 12, 1).expect("z12");
        let zero = Element::zero(&context).expect("0");
        let dense = ExactMatrix::new(
            Arc::clone(&context),
            2,
            2,
            vec![
                z12.clone(),
                zero.clone(),
                zero,
                z12.conjugate().expect("conj"),
            ],
        )
        .expect("matrix");
        let compact_json = matrix_to_compact_json(&dense);
        assert_eq!(
            matrix_from_json(&context, &compact_json).expect("compact decode"),
            dense
        );

        // Duplicate power in compact element must fail.
        let dup_elem = json!({"e": [[0, "1", "1"], [0, "2", "1"]]});
        assert!(element_from_json(&context, &dup_elem).is_err());
        // Duplicate (row, col) in compact matrix must fail.
        let dup_mat = json!({"rows": 2, "columns": 2, "sparse": [[0, 0, [[0, "1", "1"]]], [0, 0, [[0, "2", "1"]]]]});
        assert!(matrix_from_json(&context, &dup_mat).is_err());
        // Ambiguous sparse + entries must fail.
        let both = json!({"rows": 1, "columns": 1, "sparse": [], "entries": []});
        assert!(matrix_from_json(&context, &both).is_err());
        // Oversized compact matrix shape must return Err without panicking.
        let huge = json!({"rows": 1, "columns": usize::MAX, "sparse": []});
        assert!(matrix_from_json(&context, &huge).is_err());
    }
}
