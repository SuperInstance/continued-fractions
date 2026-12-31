//! # continued-fractions
//!
//! Exact continued-fraction arithmetic for rational numbers: canonical
//! expansions, convergents, semiconvergents, provably best rational
//! approximations with exact error bounds, and Stern-Brocot paths.
//!
//! * `#![no_std]`, **zero external dependencies**, `#![forbid(unsafe_code)]`.
//! * Every number is an exact `i128`/`i128` rational; the core arithmetic
//!   uses no floating point. (`dyadic::f64_to_rational` and
//!   `Rational::to_f64` convert at the boundary; see below.)
//! * Failures are typed ([`CfError`]). Nothing wraps silently: an operation
//!   that would overflow returns an error instead of a wrong value.
//! * No allocation in any core path: iterators are lazy and fixed-size
//!   buffers are caller-provided.
//!
//! ## What it is for
//!
//! * **Rational reconstruction.** Given a floating point value, recover the
//!   small rational that produced it (see `dyadic`).
//! * **Tolerance selection.** Choose the cheapest fraction inside a tolerance
//!   window, with a proof-carrying error bound.
//! * **Gear and ratio design.** Exact ratios such as 16/9 or 64/48 with their
//!   continued fractions, so a designer can see the next better ratio.
//! * **Float forensics.** Compare a stored `f64` against the exact rationals
//!   it might have come from.
//!
//! ## Example
//!
//! ```
//! use continued_fractions::{best_approximation, Rational};
//!
//! let x = Rational::new(13, 27).unwrap();
//!
//! // The exact expansion.
//! let digits: Vec<i128> = x.cf().collect();
//! assert_eq!(digits, vec![0, 2, 13]);
//!
//! // The best fraction with denominator at most 10, with its exact error.
//! let best = best_approximation(&x, 10).unwrap();
//! assert_eq!((best.num, best.den), (1, 2));
//! assert_eq!(best.error.to_string(), "1/54");
//! ```
//!
//! ## Honest limits
//!
//! * The exact first-kind search costs `O(max_den)` iterations; for very
//!   large bounds use `best_convergent`, which is `O(log)`.
//! * The numeric envelope for the searches is `|num|, den, max_den <= 2^63`;
//!   outside it the API returns `CfError::OutOfRange`.
//! * The theorem-grade bound `|x - p/q| < 1/(q max_den)` holds for the
//!   *convergent* selection (`best_convergent`), not in general for the
//!   first-kind optimum. See `approx` for the counterexample and
//!   `RESULTS.md` for the measured counts.

#![no_std]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod approx;
pub mod cf;
pub mod dyadic;
pub mod rational;
pub mod stern_brocot;

pub use approx::{
    best_approximation, best_convergent, convergent_error, BestApproximation, ExactError, ENVELOPE,
};
pub use cf::{
    Cf, CfIter, CfWindow, Convergent, Convergents, Digit, Semiconvergent, Semiconvergents,
    CF_WINDOW_CAPACITY,
};
pub use dyadic::f64_to_rational;
pub use rational::Rational;
pub use stern_brocot::{
    from_path, path_len, path_to_bytes, walk, walk_from_root, write_path_runs, Direction,
};

/// Everything that can go wrong in this crate.
///
/// The error type deliberately does **not** implement `core::error::Error`:
/// that trait only reached `core` in Rust 1.81, and this crate's MSRV is
/// 1.70. It implements `Display`, which is enough for `unwrap()`,
/// `expect()` and `{:?}`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CfError {
    /// A checked operation would have wrapped; no value was produced.
    Overflow,
    /// The value lies outside the documented numeric envelope.
    OutOfRange,
    /// The denominator range was empty (for example `max_den == 0`).
    EmptyRange,
    /// A Stern-Brocot path or a pair of ladder bounds was malformed.
    InvalidPath,
    /// The output buffer was too small for the whole path.
    PathTooLong,
    /// The fixed-capacity digit window is full.
    WindowFull,
    /// The floating point value was NaN or an infinity.
    NotFinite,
}

impl core::fmt::Display for CfError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let text = match self {
            CfError::Overflow => "arithmetic overflow: the exact value is not representable",
            CfError::OutOfRange => "value outside the documented numeric envelope",
            CfError::EmptyRange => "empty denominator range",
            CfError::InvalidPath => "malformed Stern-Brocot path or ladder bounds",
            CfError::PathTooLong => "output buffer too small for the path",
            CfError::WindowFull => "fixed-capacity window is full",
            CfError::NotFinite => "the floating point value is not finite",
        };
        f.write_str(text)
    }
}
