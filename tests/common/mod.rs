//! Shared helpers for the integration tests.
//!
//! Every helper here is an *independent* implementation: the continued
//! fraction expansion, the Stern-Brocot descent and the brute-force
//! searches are written from scratch so that the cross-checks compare two
//! different algorithms rather than one implementation with itself.

#![allow(dead_code)]

use std::cmp::Ordering;

/// SplitMix64 — the fixed-seed generator used by the property suite.
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    /// Create a generator with the given seed.
    pub fn new(seed: u64) -> SplitMix64 {
        SplitMix64 { state: seed }
    }

    /// Next 64 random bits.
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Next signed 64-bit value.
    pub fn next_i64(&mut self) -> i64 {
        self.next_u64() as i64
    }

    /// A value in `0..n` (`0` when `n == 0`).
    pub fn below(&mut self, n: u64) -> u64 {
        if n == 0 {
            0
        } else {
            self.next_u64() % n
        }
    }
}

/// Greatest common divisor of two non-negative `i128` values.
pub fn gcd(a: i128, b: i128) -> i128 {
    let mut a = a.abs();
    let mut b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Reference continued fraction expansion of `num/den`.
///
/// Floor-based (`a0 = floor(x)`), canonical (last term greater than one
/// unless the expansion has a single term).
pub fn ref_cf(num: i128, den: i128) -> Vec<i128> {
    let mut out = vec![num.div_euclid(den)];
    let mut n = num - out[0] * den;
    let mut d = den;
    while n != 0 {
        let q = d / n;
        out.push(q);
        let r = d - q * n;
        d = n;
        n = r;
    }
    if out.len() > 1 && *out.last().unwrap() == 1 {
        let last = out.pop().unwrap();
        *out.last_mut().unwrap() += last;
    }
    out
}

/// Reference convergents of a digit sequence.
pub fn ref_convergents(digits: &[i128]) -> Vec<(i128, i128)> {
    let mut pm = 1i128;
    let mut qm = 0i128;
    let mut out = Vec::new();
    let mut p = digits[0];
    let mut q = 1i128;
    out.push((p, q));
    for &a in &digits[1..] {
        let np = a * p + pm;
        let nq = a * q + qm;
        pm = p;
        qm = q;
        p = np;
        q = nq;
        out.push((p, q));
    }
    out
}

/// Compare two positive rationals given as numerator/denominator pairs.
pub fn cmp_frac(a: i128, b: i128, c: i128, d: i128) -> Ordering {
    let l = a * d;
    let r = c * b;
    l.cmp(&r)
}

/// Reference Stern-Brocot path of `num/den` by tree descent.
pub fn ref_sb_path(num: i128, den: i128) -> String {
    let (mut ln, mut ld) = (0i128, 1i128);
    let (mut rn, mut rd) = (1i128, 0i128);
    let (mut pn, mut pd) = (1i128, 1i128);
    let mut path = String::new();
    while pn != num || pd != den {
        if cmp_frac(num, den, pn, pd) == Ordering::Less {
            rn = pn;
            rd = pd;
            path.push('L');
        } else {
            ln = pn;
            ld = pd;
            path.push('R');
        }
        pn = ln + rn;
        pd = ld + rd;
    }
    path
}

/// Brute-force search for the fraction minimising `|x - p/q|`.
///
/// Every `p` in `[-bound, bound]` and every `q` in `1..=max_den` is
/// examined. Ties are resolved with the crate's documented rule: smallest
/// reduced denominator, then smallest reduced numerator.
pub fn brute_first_kind(num: i128, den: i128, max_den: i128) -> (i128, i128) {
    let bound = (num.abs() * max_den) / den + 2;
    let mut best: Option<(i128, i128, i128)> = None; // (error numerator, p, q)
    for q in 1..=max_den {
        for p in -bound..=bound {
            let e = (num * q - p * den).abs();
            let g = gcd(p, q);
            let (pr, qr) = (p / g, q / g);
            let er = e / g;
            let better = match &best {
                None => true,
                Some((be, bp, bq)) => {
                    let lhs = er * bq;
                    let rhs = be * qr;
                    lhs < rhs || (lhs == rhs && (qr < *bq || (qr == *bq && pr < *bp)))
                }
            };
            if better {
                best = Some((er, pr, qr));
            }
        }
    }
    let (_, p, q) = best.expect("non-empty range");
    (p, q)
}

/// Brute-force search for the fraction minimising `|q x - p|` (second kind).
///
/// Only the error *value* is meaningful here; ties are resolved arbitrarily.
pub fn brute_second_kind_error(num: i128, den: i128, max_den: i128) -> i128 {
    let bound = (num.abs() * max_den) / den + 2;
    let mut best: Option<i128> = None;
    for q in 1..=max_den {
        for p in -bound..=bound {
            let e = (num * q - p * den).abs();
            best = Some(match best {
                None => e,
                Some(b) => b.min(e),
            });
        }
    }
    best.expect("non-empty range")
}

/// Brute-force search for the fraction minimising `|x - p/q|` restricted to
/// a window of candidate numerators around the nearest integer.
///
/// The window is sufficient: for a fixed denominator `q` the error is
/// minimised by an integer nearest to `x q`, so every candidate that can
/// tie or beat it lies within one step of that integer.
pub fn brute_first_kind_windowed(
    num: i128,
    den: i128,
    max_den: i128,
    window: i128,
) -> (i128, i128) {
    let mut best: Option<(i128, i128, i128)> = None;
    for q in 1..=max_den {
        let t = num * q;
        let centre = t.div_euclid(den);
        for p in (centre - window)..=(centre + window) {
            let e = (num * q - p * den).abs();
            let g = gcd(p, q);
            let (pr, qr) = (p / g, q / g);
            let er = e / g;
            let better = match &best {
                None => true,
                Some((be, bp, bq)) => {
                    let lhs = er * bq;
                    let rhs = be * qr;
                    lhs < rhs || (lhs == rhs && (qr < *bq || (qr == *bq && pr < *bp)))
                }
            };
            if better {
                best = Some((er, pr, qr));
            }
        }
    }
    let (_, p, q) = best.expect("non-empty range");
    (p, q)
}
