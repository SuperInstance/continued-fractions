//! Exact reconstruction of the value behind an `f64`.
//!
//! # The double-rounding honesty note
//!
//! A binary64 value is *exactly* a dyadic rational `m * 2^e`. This module
//! recovers that exact value — no more and no less. It does **not** recover
//! the decimal number the programmer had in mind:
//!
//! ```
//! use continued_fractions::{dyadic::f64_to_rational, Rational};
//!
//! // The binary64 nearest to 0.1 is 0.1 + 5.55e-18, and that is what comes back.
//! let v = f64_to_rational(0.1).unwrap();
//! assert_eq!(v, Rational::new(3602879701896397, 36028797018963968).unwrap());
//! assert_ne!(v, Rational::new(1, 10).unwrap());
//! ```
//!
//! Every error bound and every convergent produced from a float is therefore
//! a statement about the *bits you actually stored*, not about the intended
//! real number. That is the useful contract for forensics: it tells you how
//! far the stored bits are from any rational, and it never silently assumes
//! a decimal intent.

use crate::rational::Rational;
use crate::CfError;

/// Convert an `f64` into the exact dyadic rational it represents.
///
/// The result is exact: it is the value of the 64 stored bits, with the sign
/// applied and the fraction reduced.
///
/// # Limits
///
/// The exact value must be representable as an `i128`/`i128` rational.
/// This excludes
///
/// * subnormal magnitudes and normals below `2^-126` (their exact value has
///   a denominator of `2^1074` or larger), and
/// * magnitudes above `2^126`.
///
/// Those cases return `CfError::OutOfRange`; `NaN` and the infinities
/// return `CfError::NotFinite`.
///
/// # Example
///
/// ```
/// use continued_fractions::dyadic::f64_to_rational;
///
/// let r = f64_to_rational(0.5).unwrap();
/// assert_eq!(r.num(), 1);
/// assert_eq!(r.den(), 2);
/// ```
pub fn f64_to_rational(x: f64) -> Result<Rational, CfError> {
    let bits = x.to_bits();
    let sign = bits >> 63;
    let exp = (bits >> 52) & 0x7ff;
    let frac = bits & 0x000f_ffff_ffff_ffff;
    if exp == 0x7ff {
        return Err(CfError::NotFinite);
    }
    let (m, e) = if exp == 0 {
        if frac == 0 {
            return Ok(Rational::zero());
        }
        (frac, -1074i32)
    } else {
        ((1u64 << 52) | frac, exp as i32 - 1075)
    };
    let (num, den) = if e >= 0 {
        if e > 100 {
            return Err(CfError::OutOfRange);
        }
        let num = (m as i128)
            .checked_shl(e as u32)
            .ok_or(CfError::OutOfRange)?;
        (num, 1i128)
    } else {
        let k = (-e) as u32;
        if k > 126 {
            return Err(CfError::OutOfRange);
        }
        (m as i128, 1i128 << k)
    };
    let r = Rational::new(num, den).ok_or(CfError::OutOfRange)?;
    if sign == 1 {
        r.checked_neg().ok_or(CfError::OutOfRange)
    } else {
        Ok(r)
    }
}

/// The exact dyadic value of an `f64`, as a rational in lowest terms.
///
/// This is an alias of `f64_to_rational` kept for readability at call sites
/// that talk about dyadics.
pub fn dyadic(x: f64) -> Result<Rational, CfError> {
    f64_to_rational(x)
}
