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
    CommonKernelResult, CompiledProblem, ExactMatrix, KernelResult, RrefResult, common_kernel,
    multiply, null_space, rref, verify_common_kernel, vertical_stack,
};

#[cfg(test)]
mod tests {
    use super::{
        CyclotomicContext, Element, ExactMatrix, Rational, cyclotomic_polynomial, make_context,
        multiply,
    };
    use std::sync::Arc;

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
}
