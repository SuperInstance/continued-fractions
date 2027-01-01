# Changelog

All notable changes to this crate are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the crate uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.2] - 2027-01-01

### Changed

- RESULTS.md: the build-time crates.io HTTP 404 measurement stays, qualified
  as history. The present-tense "not published" claims are corrected: the
  crate was subsequently published on crates.io. No code change.
- README: adds a License section. The historical HTTP 404 measurement stays.

## [0.1.0] - 2026-12-30

### Added

- `Rational`: canonical `i128`/`i128` rationals with exact ordering
  (Euclidean comparison, no cross-multiplication overflow) and checked
  arithmetic.
- `Rational::cf()` (alias `Cf`): the canonical simple continued fraction
  expansion of a rational, unique by the "last partial quotient exceeds one"
  rule, floor-based so that negative rationals have a negative first term and
  positive later terms.
- `Rational::convergents()`: convergents `p_k/q_k` by the standard
  recurrence with checked `i128` arithmetic; overflow is reported, never
  wrapped.
- `Rational::semiconvergents()`: the intermediate fractions
  `(p_{k-1} + t p_k)/(q_{k-1} + t q_k)` for `t = 1 .. a_k - 1`.
- `best_approximation`: the provably optimal fraction minimising
  `|x - p/q|` over denominators up to a bound, with the exact error as a
  reduced rational.
- `best_convergent`: the last convergent with a bounded denominator (the
  best approximation of the second kind) together with the provable bound
  `|x - p/q| < 1/(q * max_den)`.
- `convergent_error`: the exact error of a fraction against a rational.
- Stern-Brocot support: `write_path_runs`, `path_to_bytes`, `path_len`,
  `from_path`, `walk`, `walk_from_root`.
- `dyadic::f64_to_rational`: the exact dyadic value of a `f64`, with the
  limits documented.
- `CfWindow`: a fixed-capacity partial-quotient buffer.

### Notes

- `#![no_std]`, zero external dependencies, `#![forbid(unsafe_code)]`,
  MSRV 1.70.
- The crate documents explicitly that the textbook `1/(q Q)` bound belongs
  to the convergent selection and does not hold in general for the first-kind
  optimum; both are provided, separately named.
