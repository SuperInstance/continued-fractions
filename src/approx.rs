//! Best rational approximations of a rational number, with exact errors.
//!
//! Two different questions are answered here, because they have different
//! answers and different proofs. Mixing them is the classic way to publish a
//! wrong error bound, so this module keeps them apart and names them.
//!
//! # 1. Minimising the error `|x - p/q|` ("first kind")
//!
//! `best_approximation` returns the fraction `p/q` with `1 <= q <= max_den`
//! that minimises `|x - p/q|`. This is *provably optimal*:
//!
//! > For a fixed denominator `q` the error `|x - p/q|` is minimised by the
//! > integer `p` nearest to `x q`. Scanning every `q` from `1` to
//! > `max_den` and keeping the smallest error therefore visits, for each
//! > denominator, its best numerator, and the smallest error seen is the
//! > global minimum.
//!
//! The scan costs `O(max_den)` iterations of checked integer arithmetic and
//! allocates nothing.
//!
//! # 2. Minimising `|q x - p|` ("second kind")
//!
//! `best_convergent` returns the last convergent `p_k/q_k` of the continued
//! fraction of `x` whose denominator does not exceed `max_den`. This is the
//! classical *best approximation of the second kind*, and it is the selection
//! for which the textbook bound holds:
//!
//! > **Theorem.** Let `p_k/q_k` be the last convergent of `x` with
//! > `q_k <= max_den`, and let `q_{k+1}` be the denominator of the next
//! > convergent (so `q_{k+1} > max_den`). Then
//! > `|x - p_k/q_k| <= 1/(q_k q_{k+1}) < 1/(q_k max_den)`,
//! > i.e. `|x - p_k/q_k| < 1/(q_k * max_den)`.
//!
//! The first inequality is the classical convergent bound (it is strict for
//! irrational `x` and can be an equality for the penultimate convergent of a
//! rational `x`); the second is strict because `q_{k+1} > max_den`. When
//! the convergent *is* `x` itself the error is zero and the bound is
//! trivial.
//!
//! # Why the two differ
//!
//! The bound `|x - p/q| < 1/(q max_den)` is **not** a property of the
//! first-kind optimum in general. A concrete counterexample: for
//! `x = 1251/2500` and `max_den = 1000` the first-kind optimum is
//! `500/999` with error `251/2497500 ~ 1.005e-4`, while
//! `1/(q max_den) = 1/999000 ~ 1.001e-6` — the bound is violated by two
//! orders of magnitude. The convergent selection returns `1/2` for the same
//! input, which does satisfy the bound.
//!
//! The crate therefore reports both: the exact first-kind optimum *and* the
//! convergent selection with its theorem-grade bound. `RESULTS.md` records
//! the measured counts over an exhaustive small-box cross-check.

use crate::cf::Convergent;
use crate::rational::{gcd_u128, Rational};
use crate::CfError;

/// The numeric envelope in which the exact searches are performed.
///
/// All intermediate products of `|num| <= 2^63`, `den <= 2^63` and
/// `max_den <= 2^63` fit in `u128` (`<= 2^126`), so every computation is
/// exact. Outside the envelope the API returns `CfError::OutOfRange` rather
/// than an approximate or wrapped answer.
pub const ENVELOPE: u128 = 1u128 << 63;

/// An exact non-negative rational number `num / den` in lowest terms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExactError {
    num: u128,
    den: u128,
}

impl ExactError {
    /// Build an error value; `num` and `den` are stored as given.
    pub const fn new(num: u128, den: u128) -> ExactError {
        ExactError { num, den }
    }

    /// The exact value zero.
    pub const fn zero() -> ExactError {
        ExactError { num: 0, den: 1 }
    }

    /// The numerator.
    pub const fn num(self) -> u128 {
        self.num
    }

    /// The denominator (never zero).
    pub const fn den(self) -> u128 {
        self.den
    }

    /// Whether the value is exactly zero.
    pub const fn is_zero(self) -> bool {
        self.num == 0
    }
}

impl core::fmt::Display for ExactError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

/// The result of a best-approximation search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BestApproximation {
    /// Numerator of the first-kind optimum.
    pub num: i128,
    /// Denominator of the first-kind optimum.
    pub den: i128,
    /// Exact value of `|x - num/den|`.
    pub error: ExactError,
    /// The convergent selection (best approximation of the second kind).
    pub convergent: Convergent,
    /// The theorem-grade bound `1/(convergent.den * max_den)` that holds for
    /// `convergent`.
    pub convergent_bound: ExactError,
}

impl BestApproximation {
    /// Whether the first-kind optimum reproduces `x` exactly.
    pub const fn is_exact(&self) -> bool {
        self.error.is_zero()
    }
}

fn check_envelope(x: &Rational, max_den: u128) -> Result<(), CfError> {
    if max_den == 0 {
        return Err(CfError::EmptyRange);
    }
    if max_den > ENVELOPE || x.num.unsigned_abs() > ENVELOPE || x.den as u128 > ENVELOPE {
        return Err(CfError::OutOfRange);
    }
    Ok(())
}

/// A candidate fraction together with its exact error numerator.
struct Candidate {
    /// Reduced numerator.
    p: i128,
    /// Reduced denominator.
    q: u128,
    /// Exact error numerator \`|n q - d p|\` for the reduced fraction.
    e: u128,
}

/// Best numerator for the given denominator, plus the exact error numerator.
///
/// `e` is `|n q - d p|`, so the error of the candidate is `e / (d q)`.
fn candidate(x: &Rational, q: u128) -> Result<Candidate, CfError> {
    let d = x.den as u128;
    let t = x
        .num
        .unsigned_abs()
        .checked_mul(q)
        .ok_or(CfError::Overflow)?;
    let quot = t / d;
    let rem = t % d;
    let (p_floor, rem_floor) = if x.num >= 0 {
        (quot as i128, rem)
    } else if rem == 0 {
        (-(quot as i128), 0)
    } else {
        (-((quot + 1) as i128), d - rem)
    };
    let e_low = rem_floor;
    let e_high = d - rem_floor;
    let min_e = if e_low < e_high { e_low } else { e_high };
    // The nearest integer(s) to x*q. Ties (e_low == e_high) are resolved with
    // the global rule: smallest reduced denominator first, then smallest
    // reduced numerator.
    let mut best: Option<Candidate> = None;
    for (p, e) in [(p_floor, e_low), (p_floor + 1, e_high)] {
        if e != min_e {
            continue;
        }
        let g = gcd_u128(p.unsigned_abs(), q) as i128;
        let cand = Candidate {
            p: p / g,
            q: q / g as u128,
            e: e / g as u128,
        };
        best = Some(match best {
            None => cand,
            Some(prev) => {
                if (cand.q, cand.p) < (prev.q, prev.p) {
                    cand
                } else {
                    prev
                }
            }
        });
    }
    best.ok_or(CfError::EmptyRange)
}

/// The fraction minimising `|x - p/q|` over `1 <= q <= max_den`.
///
/// The result is provably optimal (see the module documentation). Ties are
/// resolved by the smallest denominator, then by the smallest numerator.
///
/// # Example
///
/// ```
/// use continued_fractions::{best_approximation, Rational};
///
/// let x = Rational::new(13, 27).unwrap();
/// let best = best_approximation(&x, 10).unwrap();
/// assert_eq!((best.num, best.den), (1, 2));
/// ```
pub fn best_approximation(x: &Rational, max_den: u128) -> Result<BestApproximation, CfError> {
    check_envelope(x, max_den)?;
    let mut best: Option<Candidate> = None;
    let mut q = 1u128;
    while q <= max_den {
        let cand = candidate(x, q)?;
        let take = match &best {
            None => true,
            Some(b) => {
                // Compare e/(d q) values: the common factor d cancels.
                let lhs = cand.e.checked_mul(b.q).ok_or(CfError::Overflow)?;
                let rhs = b.e.checked_mul(cand.q).ok_or(CfError::Overflow)?;
                lhs < rhs || (lhs == rhs && (cand.q < b.q || (cand.q == b.q && cand.p < b.p)))
            }
        };
        if take {
            best = Some(cand);
        }
        if q == max_den {
            break;
        }
        q += 1;
    }
    let best = best.ok_or(CfError::EmptyRange)?;
    let error = exact_error(x, best.p, best.q)?;
    let convergent = best_convergent(x, max_den)?;
    let bound_den = (convergent.den as u128)
        .checked_mul(max_den)
        .ok_or(CfError::Overflow)?;
    Ok(BestApproximation {
        num: best.p,
        den: best.q as i128,
        error,
        convergent,
        convergent_bound: ExactError::new(1, bound_den),
    })
}

/// The last convergent of `x` whose denominator does not exceed `max_den`.
///
/// This is the best approximation of the second kind and the selection for
/// which `|x - p/q| < 1/(q max_den)` is provable.
pub fn best_convergent(x: &Rational, max_den: u128) -> Result<Convergent, CfError> {
    check_envelope(x, max_den)?;
    let mut last: Option<Convergent> = None;
    for c in x.convergents() {
        let c = c?;
        if (c.den as u128) <= max_den {
            last = Some(c);
        } else {
            break;
        }
    }
    last.ok_or(CfError::EmptyRange)
}

/// The exact value of `|x - p/q|`, reduced to lowest terms.
///
/// # Example
///
/// ```
/// use continued_fractions::{convergent_error, Rational};
///
/// let x = Rational::new(13, 27).unwrap();
/// let err = convergent_error(&x, &(1, 2)).unwrap();
/// assert_eq!(err.to_string(), "1/54");
/// ```
pub fn convergent_error(x: &Rational, p_q: &(i128, i128)) -> Result<ExactError, CfError> {
    if p_q.1 <= 0 {
        return Err(CfError::EmptyRange);
    }
    exact_error(x, p_q.0, p_q.1 as u128)
}

/// Exact value of `|x - p/q|` for integer `p` and denominator `q`.
fn exact_error(x: &Rational, p: i128, q: u128) -> Result<ExactError, CfError> {
    if q == 0 {
        return Err(CfError::EmptyRange);
    }
    let d = x.den as u128;
    let t = x
        .num
        .unsigned_abs()
        .checked_mul(q)
        .ok_or(CfError::Overflow)?;
    let s = p.unsigned_abs();
    let b = d.checked_mul(s).ok_or(CfError::Overflow)?;
    let num_neg = x.num < 0;
    let p_neg = p < 0;
    let e = match (num_neg, p_neg) {
        (false, false) | (true, true) => t.abs_diff(b),
        (false, true) | (true, false) => t.checked_add(b).ok_or(CfError::Overflow)?,
    };
    let den = d.checked_mul(q).ok_or(CfError::Overflow)?;
    let g = gcd_u128(e, den);
    Ok(ExactError::new(e / g, den / g))
}
