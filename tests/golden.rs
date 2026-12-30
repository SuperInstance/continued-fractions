//! Golden constants.
//!
//! Every value in this file is labelled with where it comes from:
//!
//! * `[published digits]` — the continued fraction of a mathematical
//!   constant, cross-checked against the published expansion (OEIS A001203 for
//!   pi, OEIS A002193 for e, and the standard published expansion of the
//!   square root of two). The input is the published decimal expansion
//!   truncated to what fits in an `i128`; the truncation is far below the
//!   scale of the first partial quotients, so the prefix is unchanged.
//! * `[measured]` — a value computed from the IEEE-754 bit pattern of a
//!   stored double, i.e. measured from the bytes a program actually kept.

mod common;

use continued_fractions::{dyadic::f64_to_rational, from_path, path_to_bytes, Rational};

use common::ref_cf;

/// A decimal literal as an exact rational (the input must fit in `i128`).
fn dec(s: &str) -> Rational {
    let (int_part, frac_part) = s.split_once('.').expect("decimal point");
    let digits: String = format!("{}{}", int_part, frac_part);
    let n: i128 = digits.parse().expect("digits fit in i128");
    let den: i128 = 10i128.pow(frac_part.len() as u32);
    Rational::new(n, den).expect("valid rational")
}

#[test]
fn pi_continued_fraction_prefix() {
    // [published digits] pi = [3; 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2,
    // 2, 2, 2, 1, 84, 2, 1, ...] (OEIS A001203, the continued fraction of pi).
    let expected: Vec<i128> = vec![
        3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2, 1, 84, 2, 1,
    ];
    let x = dec("3.141592653589793238462643383279502884");
    let digits: Vec<i128> = x.cf().take(expected.len()).collect();
    assert_eq!(digits, expected);
    // The independent reference expansion agrees.
    assert_eq!(ref_cf(x.num(), x.den())[..expected.len()], expected[..]);
}

#[test]
fn e_continued_fraction_prefix() {
    // [published digits] e = [2; 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, 1, 1, 10, 1, 1, 12,
    // 1, 1, 14, 1, 1, 16, ...] (OEIS A002193, the continued fraction of e).
    let expected: Vec<i128> = vec![
        2, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, 1, 1, 10, 1, 1, 12, 1, 1, 14, 1, 1, 16,
    ];
    let x = dec("2.718281828459045235360287471352662497");
    let digits: Vec<i128> = x.cf().take(expected.len()).collect();
    assert_eq!(digits, expected);
    assert_eq!(ref_cf(x.num(), x.den())[..expected.len()], expected[..]);
}

#[test]
fn sqrt_two_continued_fraction_prefix() {
    // [published digits] sqrt(2) = [1; 2, 2, 2, 2, ...] (the standard published
    // expansion of the square root of two).
    let x = dec("1.41421356237309504880168872420969807");
    let digits: Vec<i128> = x.cf().take(8).collect();
    assert_eq!(digits, vec![1, 2, 2, 2, 2, 2, 2, 2]);
}

#[test]
fn double_one_tenth_is_its_dyadic_value() {
    // [measured] The binary64 nearest to 0.1 is 3602879701896397 / 2^55.
    // It is *not* 1/10, and this crate never pretends otherwise.
    let r = f64_to_rational(0.1).expect("in range");
    assert_eq!(r.num(), 3602879701896397);
    assert_eq!(r.den(), 36028797018963968);
    assert_ne!(r, Rational::new(1, 10).expect("valid"));
    // [measured] Its canonical continued fraction.
    let digits: Vec<i128> = r.cf().collect();
    assert_eq!(digits, vec![0, 9, 1, 1801439850948197, 2]);
}

#[test]
fn double_pi_is_its_dyadic_value() {
    // [measured] The binary64 nearest to pi is 884279719003555 / 2^48.
    let r = f64_to_rational(std::f64::consts::PI).expect("in range");
    assert_eq!(r.num(), 884279719003555);
    assert_eq!(r.den(), 281474976710656);
    // [measured] Its continued fraction agrees with the published expansion of
    // pi for the first 13 partial quotients and then diverges, because the
    // stored double is not pi.
    let digits: Vec<i128> = r.cf().collect();
    let published_prefix: Vec<i128> = vec![3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14];
    assert_eq!(digits[..published_prefix.len()], published_prefix[..]);
    assert_eq!(digits[13], 3);
}

#[test]
fn stern_brocot_path_goldens() {
    // [measured] Paths of the Stern-Brocot tree for a handful of rationals.
    let cases: [(i128, i128, &str); 6] = [
        (1, 1, ""),
        (3, 2, "RL"),
        (2, 3, "LR"),
        (5, 3, "RLR"),
        (7, 3, "RRLL"),
        (4, 3, "RLL"),
    ];
    for (num, den, expected) in cases {
        let x = Rational::new(num, den).expect("valid");
        let mut buf = [0u8; 64];
        let n = path_to_bytes(&x, &mut buf).expect("buffer large enough");
        assert_eq!(&buf[..n], expected.as_bytes(), "path of {}/{}", num, den);
        assert_eq!(from_path(expected).expect("valid path"), x);
    }
}

#[test]
fn readme_quickstart_holds() {
    use continued_fractions::{best_approximation, best_convergent};

    let x = Rational::new(13, 27).expect("valid");
    let digits: Vec<i128> = x.cf().collect();
    assert_eq!(digits, vec![0, 2, 13]);

    let best = best_approximation(&x, 10).expect("in envelope");
    assert_eq!((best.num, best.den), (1, 2));
    assert_eq!(best.error.to_string(), "1/54");

    let c = best_convergent(&x, 10).expect("in envelope");
    assert_eq!((c.num, c.den), (1, 2));
    assert_eq!(best.convergent_bound.to_string(), "1/20");
    assert_eq!(c.index, 1);
}

#[test]
fn best_approximation_goldens() {
    // [measured] Exact errors of a few hand-checked approximations.
    let x = Rational::new(13, 27).expect("valid");
    let best = continued_fractions::best_approximation(&x, 10).expect("in envelope");
    assert_eq!((best.num, best.den), (1, 2));
    assert_eq!(best.error.num(), 1);
    assert_eq!(best.error.den(), 54);

    // A rational is reproduced exactly once its own denominator is allowed.
    let best = continued_fractions::best_approximation(&x, 27).expect("in envelope");
    assert_eq!((best.num, best.den), (13, 27));
    assert!(best.is_exact());
    assert_eq!(best.error.num(), 0);
}
