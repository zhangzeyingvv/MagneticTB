//! Direct Rust port of the Mathematica modules
//! `RationalArithmetic.wl`, `PolynomialArithmetic.wl`, and `CyclotomicField.wl`.

use crate::error::{ExactResult, fail};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, ToPrimitive, Zero};
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};
use std::str::FromStr;
use std::sync::{Arc, Mutex, OnceLock};

#[derive(Clone, Debug)]
enum RationalRepr {
    /// Always canonical: `den > 0`, `gcd(|num|, den) == 1`; zero is `(0, 1)`.
    Small(i64, i64),
    /// Strictly outside `Small(i64, i64)` range, always reduced by `BigRational`.
    Big(Box<BigRational>),
}

#[derive(Clone, Debug)]
pub struct Rational {
    repr: RationalRepr,
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

impl Rational {
    fn from_big(value: BigRational) -> Self {
        if let (Some(n), Some(d)) = (value.numer().to_i64(), value.denom().to_i64()) {
            Self {
                repr: RationalRepr::Small(n, d),
            }
        } else {
            Self {
                repr: RationalRepr::Big(Box::new(value)),
            }
        }
    }

    fn from_i128_reduced(mut num: i128, mut den: i128) -> Self {
        debug_assert!(den != 0, "rational denominator must be nonzero");
        if num == 0 {
            return Self::zero();
        }
        if den < 0 {
            match (num.checked_neg(), den.checked_neg()) {
                (Some(n), Some(d)) => {
                    num = n;
                    den = d;
                }
                _ => {
                    return Self::from_big(BigRational::new(BigInt::from(num), BigInt::from(den)));
                }
            }
        }
        let g = gcd_u128(num.unsigned_abs(), den.unsigned_abs());
        let g_signed = i128::try_from(g).expect("gcd of i128 values fits in i128");
        let n = num / g_signed;
        let d = den / g_signed;
        if let (Ok(n64), Ok(d64)) = (i64::try_from(n), i64::try_from(d)) {
            Self {
                repr: RationalRepr::Small(n64, d64),
            }
        } else {
            Self::from_big(BigRational::new(BigInt::from(n), BigInt::from(d)))
        }
    }

    pub(crate) fn to_big_rational(&self) -> BigRational {
        match &self.repr {
            RationalRepr::Small(n, d) => BigRational::new(BigInt::from(*n), BigInt::from(*d)),
            RationalRepr::Big(value) => (**value).clone(),
        }
    }

    #[must_use]
    pub const fn zero() -> Self {
        Self {
            repr: RationalRepr::Small(0, 1),
        }
    }

    #[must_use]
    pub const fn one() -> Self {
        Self {
            repr: RationalRepr::Small(1, 1),
        }
    }

    #[must_use]
    pub const fn from_i64(value: i64) -> Self {
        Self {
            repr: RationalRepr::Small(value, 1),
        }
    }

    pub fn new(numerator: BigInt, denominator: BigInt) -> ExactResult<Self> {
        if denominator.is_zero() {
            return fail("DivisionByZero", "rational denominator is zero");
        }
        Ok(Self::from_big(BigRational::new(numerator, denominator)))
    }

    pub fn parse(numerator: &str, denominator: &str) -> ExactResult<Self> {
        fn valid_integer(text: &str) -> bool {
            let digits = text.strip_prefix('-').unwrap_or(text);
            !digits.is_empty() && digits.bytes().all(|value| value.is_ascii_digit())
        }
        if !valid_integer(numerator) || !valid_integer(denominator) {
            return fail("MalformedSerialization", "invalid integer string");
        }
        if let (Ok(n), Ok(d)) = (numerator.parse::<i64>(), denominator.parse::<i64>()) {
            if d == 0 {
                return fail("DivisionByZero", "rational denominator is zero");
            }
            return Ok(Self::from_i128_reduced(i128::from(n), i128::from(d)));
        }
        let parsed_numerator = BigInt::from_str(numerator)
            .map_err(|_| crate::ExactError::new("MalformedSerialization", "invalid numerator"))?;
        let parsed_denominator = BigInt::from_str(denominator)
            .map_err(|_| crate::ExactError::new("MalformedSerialization", "invalid denominator"))?;
        Self::new(parsed_numerator, parsed_denominator)
    }

    #[must_use]
    pub const fn is_zero(&self) -> bool {
        matches!(self.repr, RationalRepr::Small(0, _))
    }

    #[must_use]
    pub(crate) const fn is_one(&self) -> bool {
        matches!(self.repr, RationalRepr::Small(1, 1))
    }

    #[must_use]
    pub fn is_integer(&self) -> bool {
        match &self.repr {
            RationalRepr::Small(_, d) => *d == 1,
            RationalRepr::Big(value) => value.is_integer(),
        }
    }

    #[must_use]
    pub fn numerator_string(&self) -> String {
        match &self.repr {
            RationalRepr::Small(n, _) => n.to_string(),
            RationalRepr::Big(value) => value.numer().to_string(),
        }
    }

    #[must_use]
    pub fn denominator_string(&self) -> String {
        match &self.repr {
            RationalRepr::Small(_, d) => d.to_string(),
            RationalRepr::Big(value) => value.denom().to_string(),
        }
    }

    /// Convert an exact rational to the nearest finite binary64 value.
    ///
    /// This is intentionally an explicit boundary operation. Exact algebra
    /// never calls it; numerical geometry may use it for topology searches.
    #[must_use]
    pub fn to_f64(&self) -> Option<f64> {
        const EXACT_F64_LIMIT: u64 = 1u64 << 53;
        match &self.repr {
            RationalRepr::Small(n, d) => {
                if n.unsigned_abs() <= EXACT_F64_LIMIT && d.unsigned_abs() <= EXACT_F64_LIMIT {
                    #[allow(clippy::cast_precision_loss)]
                    let result = (*n as f64) / (*d as f64);
                    result.is_finite().then_some(result)
                } else {
                    self.to_big_rational().to_f64().filter(|v| v.is_finite())
                }
            }
            RationalRepr::Big(value) => value.to_f64().filter(|v| v.is_finite()),
        }
    }

    #[must_use]
    pub fn add(&self, right: &Self) -> Self {
        if self.is_zero() {
            return right.clone();
        }
        if right.is_zero() {
            return self.clone();
        }
        if let (RationalRepr::Small(n1, d1), RationalRepr::Small(n2, d2)) =
            (&self.repr, &right.repr)
        {
            if *d1 == *d2 {
                if let Some(num) = i128::from(*n1).checked_add(i128::from(*n2)) {
                    return Self::from_i128_reduced(num, i128::from(*d1));
                }
            }
            let a = i128::from(*n1) * i128::from(*d2);
            let b = i128::from(*n2) * i128::from(*d1);
            let den = i128::from(*d1) * i128::from(*d2);
            if let Some(num) = a.checked_add(b) {
                return Self::from_i128_reduced(num, den);
            }
        }
        Self::from_big(self.to_big_rational() + right.to_big_rational())
    }

    #[must_use]
    pub fn subtract(&self, right: &Self) -> Self {
        if right.is_zero() {
            return self.clone();
        }
        if self.is_zero() {
            return right.negate();
        }
        if let (RationalRepr::Small(n1, d1), RationalRepr::Small(n2, d2)) =
            (&self.repr, &right.repr)
        {
            if *d1 == *d2 {
                if let Some(num) = i128::from(*n1).checked_sub(i128::from(*n2)) {
                    return Self::from_i128_reduced(num, i128::from(*d1));
                }
            }
            let a = i128::from(*n1) * i128::from(*d2);
            let b = i128::from(*n2) * i128::from(*d1);
            let den = i128::from(*d1) * i128::from(*d2);
            if let Some(num) = a.checked_sub(b) {
                return Self::from_i128_reduced(num, den);
            }
        }
        Self::from_big(self.to_big_rational() - right.to_big_rational())
    }

    #[must_use]
    pub fn multiply(&self, right: &Self) -> Self {
        if self.is_zero() || right.is_zero() {
            return Self::zero();
        }
        if self.is_one() {
            return right.clone();
        }
        if right.is_one() {
            return self.clone();
        }
        if let (RationalRepr::Small(n1, d1), RationalRepr::Small(n2, d2)) =
            (&self.repr, &right.repr)
        {
            let num = i128::from(*n1) * i128::from(*n2);
            let den = i128::from(*d1) * i128::from(*d2);
            return Self::from_i128_reduced(num, den);
        }
        Self::from_big(self.to_big_rational() * right.to_big_rational())
    }

    pub(crate) const fn is_big(&self) -> bool {
        matches!(self.repr, RationalRepr::Big(_))
    }

    /// Keep the fused, single-normalization operation for arbitrary precision inputs.
    fn subtract_product(&self, left: &Self, right: &Self) -> Self {
        if left.is_zero() || right.is_zero() {
            return self.clone();
        }
        if !self.is_big() && !left.is_big() && !right.is_big() {
            return self.subtract(&left.multiply(right));
        }
        let (target, l, r) = (
            self.to_big_rational(),
            left.to_big_rational(),
            right.to_big_rational(),
        );
        let product_denominator = l.denom() * r.denom();
        let gcd = target.denom().gcd(&product_denominator);
        let target_scale = &product_denominator / &gcd;
        let product_scale = target.denom() / &gcd;
        Self::from_big(BigRational::new(
            target.numer() * &target_scale - l.numer() * r.numer() * product_scale,
            target.denom() * target_scale,
        ))
    }

    pub fn divide(&self, right: &Self) -> ExactResult<Self> {
        if right.is_zero() {
            return fail("DivisionByZero", "division by zero rational");
        }
        if self.is_zero() {
            return Ok(Self::zero());
        }
        if right.is_one() {
            return Ok(self.clone());
        }
        if let (RationalRepr::Small(n1, d1), RationalRepr::Small(n2, d2)) =
            (&self.repr, &right.repr)
        {
            let num = i128::from(*n1) * i128::from(*d2);
            let den = i128::from(*d1) * i128::from(*n2);
            return Ok(Self::from_i128_reduced(num, den));
        }
        Ok(Self::from_big(
            self.to_big_rational() / right.to_big_rational(),
        ))
    }

    #[must_use]
    pub fn negate(&self) -> Self {
        match &self.repr {
            RationalRepr::Small(0, _) => Self::zero(),
            RationalRepr::Small(n, d) => {
                if let Some(neg) = n.checked_neg() {
                    Self {
                        repr: RationalRepr::Small(neg, *d),
                    }
                } else {
                    Self::from_big(-self.to_big_rational())
                }
            }
            RationalRepr::Big(value) => Self::from_big(-(**value).clone()),
        }
    }
}

impl PartialEq for Rational {
    fn eq(&self, other: &Self) -> bool {
        match (&self.repr, &other.repr) {
            (RationalRepr::Small(n1, d1), RationalRepr::Small(n2, d2)) => n1 == n2 && d1 == d2,
            (RationalRepr::Big(a), RationalRepr::Big(b)) => a == b,
            _ => false,
        }
    }
}

impl Eq for Rational {}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        match (&self.repr, &other.repr) {
            (RationalRepr::Small(n1, d1), RationalRepr::Small(n2, d2)) => {
                (i128::from(*n1) * i128::from(*d2)).cmp(&(i128::from(*n2) * i128::from(*d1)))
            }
            _ => self.to_big_rational().cmp(&other.to_big_rational()),
        }
    }
}

impl From<i64> for Rational {
    fn from(value: i64) -> Self {
        Self::from_i64(value)
    }
}

pub type Polynomial = Vec<Rational>;

/// Internal batch representation only. Public coefficients remain individually
/// reduced rationals; no approximation or change of the polynomial basis occurs.
pub(crate) struct IntegerPolynomial {
    pub numerators: Vec<BigInt>,
    pub denominator: BigInt,
}

impl IntegerPolynomial {
    pub fn from_rationals(value: &[Rational]) -> Self {
        let parts: Vec<_> = value.iter().map(Rational::to_big_rational).collect();
        let mut denominator = BigInt::one();
        for coefficient in &parts {
            if !coefficient.denom().is_one() && coefficient.denom() != &denominator {
                denominator = denominator.lcm(coefficient.denom());
            }
        }
        let numerators = parts
            .into_iter()
            .map(|coefficient| {
                let (num, den) = coefficient.into_raw();
                if num.is_zero() || den == denominator {
                    num
                } else {
                    num * (&denominator / den)
                }
            })
            .collect();
        Self {
            numerators,
            denominator,
        }
    }

    pub fn zero(length: usize) -> Self {
        Self {
            numerators: vec![BigInt::zero(); length],
            denominator: BigInt::one(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.numerators.iter().all(Zero::is_zero)
    }

    pub fn product(&self, right: &Self) -> Self {
        let mut result = Self::zero(self.numerators.len() + right.numerators.len() - 1);
        for (left_index, left_value) in self.numerators.iter().enumerate() {
            if left_value.is_zero() {
                continue;
            }
            for (right_index, right_value) in right.numerators.iter().enumerate() {
                if !right_value.is_zero() {
                    result.numerators[left_index + right_index] += left_value * right_value;
                }
            }
        }
        result.denominator = &self.denominator * &right.denominator;
        result
    }

    pub fn add_assign(&mut self, right: Self, subtract: bool) {
        let (left_scale, right_scale) = if self.denominator == right.denominator {
            (BigInt::one(), BigInt::one())
        } else {
            let gcd = self.denominator.gcd(&right.denominator);
            (&right.denominator / &gcd, &self.denominator / &gcd)
        };
        for (left, right) in self.numerators.iter_mut().zip(right.numerators) {
            if !left_scale.is_one() {
                *left *= &left_scale;
            }
            let term = if right_scale.is_one() {
                right
            } else {
                right * &right_scale
            };
            if subtract {
                *left -= term;
            } else {
                *left += term;
            }
        }
        self.denominator *= left_scale;
    }

    pub fn into_rationals(mut self) -> ExactResult<Vec<Rational>> {
        // Remove shared content once, before reducing each public coefficient.
        let mut content = self.denominator.clone();
        for numerator in &self.numerators {
            if content.is_one() {
                break;
            }
            if !numerator.is_zero() {
                content = content.gcd(numerator);
            }
        }
        if !content.is_one() {
            self.denominator /= &content;
            for numerator in &mut self.numerators {
                *numerator /= &content;
            }
        }
        self.numerators
            .into_iter()
            .map(|numerator| Rational::new(numerator, self.denominator.clone()))
            .collect()
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PolynomialDivision {
    pub quotient: Polynomial,
    pub remainder: Polynomial,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PolynomialExtendedGcd {
    pub gcd: Polynomial,
    pub left_coefficient: Polynomial,
    pub right_coefficient: Polynomial,
}

/// Port of `cqPolynomialNormalize`.
#[must_use]
pub fn polynomial_normalize(mut coefficients: Polynomial) -> Polynomial {
    if coefficients.is_empty() {
        return vec![Rational::zero()];
    }
    while coefficients.len() > 1 && coefficients.last().is_some_and(Rational::is_zero) {
        coefficients.pop();
    }
    coefficients
}

#[must_use]
pub fn polynomial_is_zero(polynomial: &[Rational]) -> bool {
    polynomial.iter().all(Rational::is_zero)
}

#[must_use]
pub fn polynomial_degree(polynomial: &[Rational]) -> Option<usize> {
    polynomial
        .iter()
        .rposition(|coefficient| !coefficient.is_zero())
}

pub fn polynomial_pad(polynomial: &[Rational], length: usize) -> ExactResult<Polynomial> {
    let mut normalized = polynomial_normalize(polynomial.to_vec());
    if normalized.len() > length {
        return fail(
            "MalformedSerialization",
            "polynomial is longer than requested padding",
        );
    }
    normalized.resize(length, Rational::zero());
    Ok(normalized)
}

#[must_use]
pub fn polynomial_add(left: &[Rational], right: &[Rational]) -> Polynomial {
    let size = left.len().max(right.len());
    let mut result = vec![Rational::zero(); size];
    for (index, value) in left.iter().enumerate() {
        result[index] = result[index].add(value);
    }
    for (index, value) in right.iter().enumerate() {
        result[index] = result[index].add(value);
    }
    polynomial_normalize(result)
}

#[must_use]
pub fn polynomial_negate(polynomial: &[Rational]) -> Polynomial {
    polynomial_normalize(polynomial.iter().map(Rational::negate).collect())
}

#[must_use]
pub fn polynomial_subtract(left: &[Rational], right: &[Rational]) -> Polynomial {
    polynomial_add(left, &polynomial_negate(right))
}

#[must_use]
pub fn polynomial_scale(scalar: &Rational, polynomial: &[Rational]) -> Polynomial {
    polynomial_normalize(
        polynomial
            .iter()
            .map(|coefficient| scalar.multiply(coefficient))
            .collect(),
    )
}

/// Direct convolution used by `cqPolynomialMultiply`.
#[must_use]
pub fn polynomial_multiply(left: &[Rational], right: &[Rational]) -> Polynomial {
    let left = polynomial_normalize(left.to_vec());
    let right = polynomial_normalize(right.to_vec());
    if polynomial_is_zero(&left) || polynomial_is_zero(&right) {
        return vec![Rational::zero()];
    }
    if left.iter().chain(&right).any(Rational::is_big) {
        let product = IntegerPolynomial::from_rationals(&left)
            .product(&IntegerPolynomial::from_rationals(&right));
        return polynomial_normalize(
            product
                .into_rationals()
                .expect("nonzero rational denominators"),
        );
    }
    let mut result = vec![Rational::zero(); left.len() + right.len() - 1];
    for (left_index, left_value) in left.iter().enumerate() {
        if left_value.is_zero() {
            continue;
        }
        for (right_index, right_value) in right.iter().enumerate() {
            if right_value.is_zero() {
                continue;
            }
            let product = left_value.multiply(right_value);
            result[left_index + right_index] = result[left_index + right_index].add(&product);
        }
    }
    polynomial_normalize(result)
}

/// Port of `cqPolynomialDivRem`.
pub fn polynomial_div_rem(
    dividend: &[Rational],
    divisor: &[Rational],
) -> ExactResult<PolynomialDivision> {
    let mut remainder = polynomial_normalize(dividend.to_vec());
    let normalized_divisor = polynomial_normalize(divisor.to_vec());
    let Some(divisor_degree) = polynomial_degree(&normalized_divisor) else {
        return fail("DivisionByZero", "polynomial divisor is zero");
    };
    let mut quotient =
        vec![Rational::zero(); remainder.len().saturating_sub(divisor_degree).max(1)];
    let lead = &normalized_divisor[divisor_degree];
    while let Some(remainder_degree) = polynomial_degree(&remainder) {
        if remainder_degree < divisor_degree {
            break;
        }
        let shift = remainder_degree - divisor_degree;
        let factor = remainder[remainder_degree].divide(lead)?;
        quotient[shift] = quotient[shift].add(&factor);
        for (index, coefficient) in normalized_divisor.iter().enumerate().take(divisor_degree) {
            remainder[shift + index] =
                remainder[shift + index].subtract_product(&factor, coefficient);
        }
        // The leading coefficient cancels by the exact definition of factor.
        remainder[remainder_degree] = Rational::zero();
        remainder = polynomial_normalize(remainder);
    }
    Ok(PolynomialDivision {
        quotient: polynomial_normalize(quotient),
        remainder: polynomial_normalize(remainder),
    })
}

pub fn polynomial_exact_quotient(
    dividend: &[Rational],
    divisor: &[Rational],
) -> ExactResult<Polynomial> {
    let division = polynomial_div_rem(dividend, divisor)?;
    if !polynomial_is_zero(&division.remainder) {
        return fail(
            "SingularPolynomialElement",
            "polynomial division has nonzero remainder",
        );
    }
    Ok(division.quotient)
}

pub fn polynomial_mod(polynomial: &[Rational], modulus: &[Rational]) -> ExactResult<Polynomial> {
    Ok(polynomial_div_rem(polynomial, modulus)?.remainder)
}

pub fn polynomial_multiply_mod(
    left: &[Rational],
    right: &[Rational],
    modulus: &[Rational],
) -> ExactResult<Polynomial> {
    polynomial_mod(&polynomial_multiply(left, right), modulus)
}

pub fn polynomial_power_mod(
    base: &[Rational],
    exponent: usize,
    modulus: &[Rational],
) -> ExactResult<Polynomial> {
    let mut factor = polynomial_mod(base, modulus)?;
    let mut result = vec![Rational::one()];
    let mut power = exponent;
    while power > 0 {
        if power % 2 == 1 {
            result = polynomial_multiply_mod(&result, &factor, modulus)?;
        }
        power /= 2;
        if power > 0 {
            factor = polynomial_multiply_mod(&factor, &factor, modulus)?;
        }
    }
    Ok(polynomial_normalize(result))
}

/// Port of `cqPolynomialExtendedGCD`, including monic gcd normalization.
pub fn polynomial_extended_gcd(
    left: &[Rational],
    right: &[Rational],
) -> ExactResult<PolynomialExtendedGcd> {
    let mut old_remainder = polynomial_normalize(left.to_vec());
    let mut remainder = polynomial_normalize(right.to_vec());
    let mut old_left = vec![Rational::one()];
    let mut left_coefficient = vec![Rational::zero()];
    let mut old_right = vec![Rational::zero()];
    let mut right_coefficient = vec![Rational::one()];
    while !polynomial_is_zero(&remainder) {
        let division = polynomial_div_rem(&old_remainder, &remainder)?;
        let next_left = polynomial_subtract(
            &old_left,
            &polynomial_multiply(&division.quotient, &left_coefficient),
        );
        let next_right = polynomial_subtract(
            &old_right,
            &polynomial_multiply(&division.quotient, &right_coefficient),
        );
        old_remainder = remainder;
        remainder = division.remainder;
        old_left = left_coefficient;
        left_coefficient = next_left;
        old_right = right_coefficient;
        right_coefficient = next_right;
    }
    if polynomial_is_zero(&old_remainder) {
        return Ok(PolynomialExtendedGcd {
            gcd: vec![Rational::zero()],
            left_coefficient: vec![Rational::zero()],
            right_coefficient: vec![Rational::zero()],
        });
    }
    let scale = Rational::one().divide(old_remainder.last().expect("nonzero polynomial"))?;
    Ok(PolynomialExtendedGcd {
        gcd: polynomial_scale(&scale, &old_remainder),
        left_coefficient: polynomial_scale(&scale, &old_left),
        right_coefficient: polynomial_scale(&scale, &old_right),
    })
}

pub fn integer_factorization(value: usize) -> ExactResult<Vec<(usize, usize)>> {
    if value < 1 {
        return fail(
            "InvalidRootOfUnity",
            "integer factorization requires positive input",
        );
    }
    let mut remaining = value;
    let mut divisor = 2;
    let mut factors = Vec::new();
    while divisor <= remaining / divisor {
        let mut exponent = 0;
        while remaining % divisor == 0 {
            remaining /= divisor;
            exponent += 1;
        }
        if exponent > 0 {
            factors.push((divisor, exponent));
        }
        divisor = if divisor == 2 { 3 } else { divisor + 2 };
    }
    if remaining > 1 {
        factors.push((remaining, 1));
    }
    Ok(factors)
}

pub fn euler_phi(value: usize) -> ExactResult<usize> {
    let mut result = value;
    for (prime, _) in integer_factorization(value)? {
        result = (result / prime) * (prime - 1);
    }
    Ok(result)
}

pub fn integer_divisors(value: usize) -> ExactResult<Vec<usize>> {
    let mut divisors = vec![1];
    for (prime, exponent) in integer_factorization(value)? {
        let previous = divisors;
        divisors = Vec::new();
        let mut power = 1;
        for current_exponent in 0..=exponent {
            divisors.extend(previous.iter().map(|divisor| divisor * power));
            if current_exponent < exponent {
                power *= prime;
            }
        }
    }
    divisors.sort_unstable();
    Ok(divisors)
}

/// Port of `cqCyclotomicPolynomial` using x^N-1 factorization.
pub fn cyclotomic_polynomial(conductor: usize) -> ExactResult<Polynomial> {
    if conductor < 1 {
        return fail("InvalidRootOfUnity", "conductor must be positive");
    }
    let divisors = integer_divisors(conductor)?;
    let mut computed: BTreeMap<usize, Polynomial> = BTreeMap::new();
    for &current in &divisors {
        let mut polynomial = vec![Rational::zero(); current + 1];
        polynomial[0] = Rational::from(-1);
        polynomial[current] = Rational::one();
        for &proper in &divisors {
            if proper >= current {
                break;
            }
            if current % proper == 0 {
                polynomial = polynomial_exact_quotient(
                    &polynomial,
                    computed
                        .get(&proper)
                        .expect("proper divisor already computed"),
                )?;
            }
        }
        computed.insert(current, polynomial_normalize(polynomial));
    }
    Ok(computed
        .remove(&conductor)
        .expect("conductor is one of its divisors"))
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CyclotomicContext {
    pub conductor: usize,
    pub degree: usize,
    pub cyclotomic_polynomial: Polynomial,
}

struct CachedContextData {
    context: Arc<CyclotomicContext>,
    /// `conjugate_basis[k]` is the degree-length reduced polynomial of `zeta^(-k)`.
    conjugate_basis: Arc<[Vec<Rational>]>,
}

fn context_cache() -> &'static Mutex<HashMap<usize, Arc<CachedContextData>>> {
    static CACHE: OnceLock<Mutex<HashMap<usize, Arc<CachedContextData>>>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn build_cached_context_data(
    context: &Arc<CyclotomicContext>,
) -> ExactResult<Arc<CachedContextData>> {
    if context.conductor < 1 {
        return fail("InvalidRootOfUnity", "conductor must be positive");
    }
    let mut conjugate_basis = Vec::with_capacity(context.degree);
    for index in 0..context.degree {
        let exponent = (context.conductor - index % context.conductor) % context.conductor;
        let basis_image = polynomial_power_mod(
            &[Rational::zero(), Rational::one()],
            exponent,
            &context.cyclotomic_polynomial,
        )?;
        conjugate_basis.push(polynomial_pad(&basis_image, context.degree)?);
    }
    Ok(Arc::new(CachedContextData {
        context: Arc::clone(context),
        conjugate_basis: conjugate_basis.into(),
    }))
}

fn cached_context_data(context: &Arc<CyclotomicContext>) -> ExactResult<Arc<CachedContextData>> {
    if let Some(existing) = context_cache()
        .lock()
        .expect("context cache poisoned")
        .get(&context.conductor)
        .cloned()
    {
        if existing.context == *context {
            return Ok(existing);
        }
    }
    build_cached_context_data(context)
}

fn shared_zero_coeffs(degree: usize) -> Arc<[Rational]> {
    static ZEROS: OnceLock<Mutex<HashMap<usize, Arc<[Rational]>>>> = OnceLock::new();
    let map = ZEROS.get_or_init(|| Mutex::new(HashMap::new()));
    let mut guard = map.lock().expect("zero coeff cache poisoned");
    Arc::clone(
        guard
            .entry(degree)
            .or_insert_with(|| vec![Rational::zero(); degree].into()),
    )
}

fn shared_one_coeffs(degree: usize) -> Arc<[Rational]> {
    static ONES: OnceLock<Mutex<HashMap<usize, Arc<[Rational]>>>> = OnceLock::new();
    let map = ONES.get_or_init(|| Mutex::new(HashMap::new()));
    let mut guard = map.lock().expect("one coeff cache poisoned");
    Arc::clone(guard.entry(degree).or_insert_with(|| {
        let mut coeffs = vec![Rational::zero(); degree];
        if !coeffs.is_empty() {
            coeffs[0] = Rational::one();
        }
        coeffs.into()
    }))
}

/// Port of `cqCreateContext` (the Mathematica cache is an optimization, not semantics).
pub fn make_context(conductor: usize, max_degree: usize) -> ExactResult<Arc<CyclotomicContext>> {
    if conductor < 1 {
        return fail("InvalidRootOfUnity", "conductor must be positive");
    }
    if max_degree < 1 {
        return fail(
            "ConductorDegreeLimitExceeded",
            "maximum cyclotomic degree must be positive",
        );
    }
    if let Some(existing) = context_cache()
        .lock()
        .expect("context cache poisoned")
        .get(&conductor)
        .cloned()
    {
        if existing.context.degree > max_degree {
            return fail(
                "ConductorDegreeLimitExceeded",
                "cyclotomic degree exceeds configured limit",
            );
        }
        return Ok(Arc::clone(&existing.context));
    }
    let degree = euler_phi(conductor)?;
    if degree > max_degree {
        return fail(
            "ConductorDegreeLimitExceeded",
            "cyclotomic degree exceeds configured limit",
        );
    }
    let modulus = cyclotomic_polynomial(conductor)?;
    if modulus.len() != degree + 1 || modulus.last() != Some(&Rational::one()) {
        return fail("SingularPolynomialElement", "invalid cyclotomic polynomial");
    }
    let ctx = Arc::new(CyclotomicContext {
        conductor,
        degree,
        cyclotomic_polynomial: modulus,
    });
    let data = build_cached_context_data(&ctx)?;
    context_cache()
        .lock()
        .expect("context cache poisoned")
        .entry(conductor)
        .or_insert(data);
    Ok(ctx)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Element {
    context: Arc<CyclotomicContext>,
    coefficients: Arc<[Rational]>,
}

impl Element {
    pub(crate) fn from_reduced_slice(
        context: Arc<CyclotomicContext>,
        coeffs: Vec<Rational>,
    ) -> Self {
        debug_assert_eq!(coeffs.len(), context.degree);
        if coeffs.iter().all(Rational::is_zero) {
            let zero_coeffs = shared_zero_coeffs(context.degree);
            return Self {
                context,
                coefficients: zero_coeffs,
            };
        }
        Self {
            context,
            coefficients: coeffs.into(),
        }
    }

    /// Port of `cqElementFromPolynomial`.
    pub fn from_polynomial(
        context: Arc<CyclotomicContext>,
        polynomial: &[Rational],
    ) -> ExactResult<Self> {
        let modulus = &context.cyclotomic_polynomial;
        let canonical_degree_modulus =
            modulus.len() == context.degree + 1 && !modulus[context.degree].is_zero();
        if polynomial.iter().all(Rational::is_zero) && canonical_degree_modulus {
            return Ok(Self {
                coefficients: shared_zero_coeffs(context.degree),
                context,
            });
        }
        if polynomial.len() <= context.degree && canonical_degree_modulus {
            let mut coeffs = vec![Rational::zero(); context.degree];
            coeffs[..polynomial.len()].clone_from_slice(polynomial);
            return Ok(Self {
                context,
                coefficients: coeffs.into(),
            });
        }
        let reduced = polynomial_mod(polynomial, &context.cyclotomic_polynomial)?;
        let coefficients = polynomial_pad(&reduced, context.degree)?;
        Ok(Self::from_reduced_slice(context, coefficients))
    }

    pub fn zero(context: &Arc<CyclotomicContext>) -> ExactResult<Self> {
        Ok(Self {
            context: Arc::clone(context),
            coefficients: shared_zero_coeffs(context.degree),
        })
    }

    pub fn one(context: &Arc<CyclotomicContext>) -> ExactResult<Self> {
        if context.degree == 0 {
            return fail("MalformedSerialization", "context degree is zero");
        }
        Ok(Self {
            context: Arc::clone(context),
            coefficients: shared_one_coeffs(context.degree),
        })
    }

    /// Port of `cqRootOfUnityElement`.
    pub fn root_of_unity(
        context: &Arc<CyclotomicContext>,
        order: usize,
        power: i64,
    ) -> ExactResult<Self> {
        if order < 1 {
            return fail("InvalidRootOfUnity", "root order must be positive");
        }
        if context.conductor % order != 0 {
            return fail(
                "ConductorMismatch",
                "root order does not divide target conductor",
            );
        }
        let signed_order = i64::try_from(order)
            .map_err(|_| crate::ExactError::new("InvalidRootOfUnity", "root order exceeds i64"))?;
        let reduced_power = power.rem_euclid(signed_order);
        let exponent = usize::try_from(reduced_power).expect("remainder is nonnegative")
            * (context.conductor / order);
        if exponent < context.degree {
            let mut coeffs = vec![Rational::zero(); context.degree];
            coeffs[exponent] = Rational::one();
            return Ok(Self {
                context: Arc::clone(context),
                coefficients: coeffs.into(),
            });
        }
        let polynomial = polynomial_power_mod(
            &[Rational::zero(), Rational::one()],
            exponent,
            &context.cyclotomic_polynomial,
        )?;
        Self::from_polynomial(Arc::clone(context), &polynomial)
    }

    #[must_use]
    pub fn context(&self) -> &Arc<CyclotomicContext> {
        &self.context
    }

    #[must_use]
    pub fn coefficients(&self) -> &[Rational] {
        &self.coefficients
    }

    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.coefficients.iter().all(Rational::is_zero)
    }

    #[must_use]
    pub(crate) fn is_rational(&self) -> bool {
        self.coefficients.iter().skip(1).all(Rational::is_zero)
    }

    fn check_pair(&self, right: &Self) -> ExactResult<()> {
        if !Arc::ptr_eq(&self.context, &right.context) && self.context != right.context {
            return fail(
                "ConductorMismatch",
                "cyclotomic elements have different contexts",
            );
        }
        Ok(())
    }

    pub fn add(&self, right: &Self) -> ExactResult<Self> {
        self.check_pair(right)?;
        if self.is_zero() {
            return Ok(right.clone());
        }
        if right.is_zero() {
            return Ok(self.clone());
        }
        let coeffs: Vec<Rational> = self
            .coefficients
            .iter()
            .zip(right.coefficients.iter())
            .map(|(a, b)| a.add(b))
            .collect();
        Ok(Self::from_reduced_slice(Arc::clone(&self.context), coeffs))
    }

    pub fn negate(&self) -> ExactResult<Self> {
        if self.is_zero() {
            return Ok(self.clone());
        }
        let coeffs: Vec<Rational> = self.coefficients.iter().map(Rational::negate).collect();
        Ok(Self::from_reduced_slice(Arc::clone(&self.context), coeffs))
    }

    pub fn subtract(&self, right: &Self) -> ExactResult<Self> {
        self.check_pair(right)?;
        if right.is_zero() {
            return Ok(self.clone());
        }
        if self.is_zero() {
            return right.negate();
        }
        let coeffs: Vec<Rational> = self
            .coefficients
            .iter()
            .zip(right.coefficients.iter())
            .map(|(a, b)| a.subtract(b))
            .collect();
        Ok(Self::from_reduced_slice(Arc::clone(&self.context), coeffs))
    }

    pub fn scale(&self, scalar: &Rational) -> ExactResult<Self> {
        if scalar.is_zero() || self.is_zero() {
            return Self::zero(&self.context);
        }
        if scalar.is_one() {
            return Ok(self.clone());
        }
        let coeffs: Vec<Rational> = self
            .coefficients
            .iter()
            .map(|coefficient| scalar.multiply(coefficient))
            .collect();
        Ok(Self::from_reduced_slice(Arc::clone(&self.context), coeffs))
    }

    pub fn multiply(&self, right: &Self) -> ExactResult<Self> {
        self.check_pair(right)?;
        if self.is_zero() || right.is_zero() {
            return Self::zero(&self.context);
        }
        if self.is_rational() {
            return right.scale(&self.coefficients[0]);
        }
        if right.is_rational() {
            return self.scale(&right.coefficients[0]);
        }
        let degree = self.context.degree;
        let mut conv = vec![Rational::zero(); 2 * degree - 1];
        for (i, a) in self.coefficients.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in right.coefficients.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let prod = a.multiply(b);
                conv[i + j] = conv[i + j].add(&prod);
            }
        }
        let modulus = &self.context.cyclotomic_polynomial;
        if modulus.len() != degree + 1 || !modulus[degree].is_one() {
            let reduced = polynomial_mod(&conv, modulus)?;
            let coefficients = polynomial_pad(&reduced, degree)?;
            return Ok(Self::from_reduced_slice(
                Arc::clone(&self.context),
                coefficients,
            ));
        }
        for exp in (degree..conv.len()).rev() {
            if conv[exp].is_zero() {
                continue;
            }
            let factor = conv[exp].clone();
            let shift = exp - degree;
            for k in 0..degree {
                if !modulus[k].is_zero() {
                    let term = factor.multiply(&modulus[k]);
                    conv[shift + k] = conv[shift + k].subtract(&term);
                }
            }
        }
        conv.truncate(degree);
        Ok(Self::from_reduced_slice(Arc::clone(&self.context), conv))
    }

    pub fn inverse(&self) -> ExactResult<Self> {
        if self.is_zero() {
            return fail("DivisionByZero", "cannot invert zero cyclotomic element");
        }
        if self.is_rational() {
            let mut coeffs = vec![Rational::zero(); self.context.degree];
            coeffs[0] = Rational::one().divide(&self.coefficients[0])?;
            return Ok(Self::from_reduced_slice(Arc::clone(&self.context), coeffs));
        }
        let extended =
            polynomial_extended_gcd(&self.coefficients, &self.context.cyclotomic_polynomial)?;
        if extended.gcd != vec![Rational::one()] {
            return fail(
                "SingularPolynomialElement",
                "cyclotomic element is not invertible",
            );
        }
        Self::from_polynomial(Arc::clone(&self.context), &extended.left_coefficient)
    }

    pub fn divide(&self, right: &Self) -> ExactResult<Self> {
        self.multiply(&right.inverse()?)
    }

    pub fn power(&self, exponent: i64) -> ExactResult<Self> {
        let mut factor = if exponent < 0 {
            self.inverse()?
        } else {
            self.clone()
        };
        let mut power = exponent.unsigned_abs();
        let mut result = Self::one(&self.context)?;
        while power > 0 {
            if power % 2 == 1 {
                result = result.multiply(&factor)?;
            }
            power /= 2;
            if power > 0 {
                factor = factor.multiply(&factor)?;
            }
        }
        Ok(result)
    }

    /// Port of `cqElementConjugate`.
    pub fn conjugate(&self) -> ExactResult<Self> {
        if self.is_zero() || self.is_rational() {
            return Ok(self.clone());
        }
        let cached = cached_context_data(&self.context)?;
        let mut result = vec![Rational::zero(); self.context.degree];
        for (index, coefficient) in self.coefficients.iter().enumerate() {
            if coefficient.is_zero() {
                continue;
            }
            let image = &cached.conjugate_basis[index];
            for (slot, basis_coeff) in result.iter_mut().zip(image.iter()) {
                if !basis_coeff.is_zero() {
                    let prod = coefficient.multiply(basis_coeff);
                    *slot = slot.add(&prod);
                }
            }
        }
        Ok(Self::from_reduced_slice(Arc::clone(&self.context), result))
    }
}

/// Port of `cqEmbedElement`.
pub fn embed_element(
    source_context: &Arc<CyclotomicContext>,
    target_context: &Arc<CyclotomicContext>,
    element: &Element,
) -> ExactResult<Element> {
    if element.context != *source_context
        || target_context.conductor % source_context.conductor != 0
    {
        return fail(
            "ConductorMismatch",
            "source conductor does not divide target conductor",
        );
    }
    if element.is_zero() {
        return Element::zero(target_context);
    }
    if element.is_rational() {
        return Element::from_polynomial(
            Arc::clone(target_context),
            std::slice::from_ref(&element.coefficients[0]),
        );
    }
    let mut result = Element::zero(target_context)?;
    for (index, coefficient) in element.coefficients.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let power = i64::try_from(index).map_err(|_| {
            crate::ExactError::new("InvalidRootOfUnity", "embedding exponent exceeds i64")
        })?;
        let image = Element::root_of_unity(target_context, source_context.conductor, power)?;
        result = result.add(&image.scale(coefficient)?)?;
    }
    Ok(result)
}
