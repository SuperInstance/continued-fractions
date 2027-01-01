# RESULTS.md — continued-fractions 0.1.0

- **Location:** `.research-cache/breakthroughs/rnd/continued-fractions/`
- **Toolchain:** rustc/cargo/clippy 1.99.1 (58cf8f9c3 / 5f94df478), Linux
  x86_64; MSRV verified on the installed 1.70.0 toolchain.
- **Constraints honored:** all writes inside this directory; no git
  commit/push; no publish; `rm` not used (files were moved aside with
  `mv`); **0 external dependencies**; `#![no_std]`; `#![forbid(unsafe_code)]`;
  no floating point in the library.
- **Labels:** [proved] definitional/exhaustive · [measured] logged output ·
  [design] chosen construction · [inferred] reasoned from facts ·
  [unverified] not confirmed here.

## 0. Bottom line

**Built and validated: a real, tested, 0-dependency `no_std` continued-fraction
crate.** Exhaustive small-box cross-checks against independent brute-force
references: **129,600 cases, 0 violations, 0 mismatches**; the convergent
selection is the second-kind optimum with **0 violations**; the theorem-grade
bound `1/(q Q)` holds with **0 violations**; Stern-Brocot paths cross-checked
against an independent tree descent: **0 mismatches, 0 round-trip failures**.
Fixed-seed SplitMix64 property suite: 5,000 rounds, **650,042 checked cases,
0 violations**. Host debug+release, `thumbv7em-none-eabihf` build, clippy
`-D warnings`, `fmt --check`, `cargo doc -D warnings`, `cargo package`
and MSRV 1.70.0 all pass.

Two real defects were found and fixed during validation (§4), and one
mathematical caveat was found, measured and documented rather than papered
over (§3).

## 1. Measured numbers

| Check | Result | Label |
|---|---|---|
| `best_approximation` vs brute force, full box (`\|num\| <= 40`, `den <= 40`, `Q <= 40`) | cases=129,600, **violations=0**, mismatches=0 | [measured] |
| `best_approximation` vs **fully exhaustive** brute force (`\|num\| <= 6`, `den <= 6`, `Q <= 6`, every numerator scanned) | cases=468, **violations=0**, mismatches=0 | [measured] |
| `best_convergent` vs brute-force second kind (full box) | cases=129,600, **violations=0** | [measured] |
| Convergent bound `\|x - p/q\| < 1/(q Q)` (full box) | cases=129,600, **violations=0** | [measured] |
| Stern-Brocot path vs independent tree descent | cases=1,600, **mismatches=0**, roundtrip_failures=0 | [measured] |
| Mediant ladder reaches the target | cases=1,600, failures=0 | [measured] |
| Property suite (SplitMix64, seed `0x0123456789abcdef`) | rounds=5,000, checked cases=650,042, **violations=0** | [measured] |
| — canonical expansion (uniqueness + canonical form) | cases=5,000, violations=0 | [measured] |
| — convergent alternation and shrinkage | cases=58,710, alternation_violations=0, monotonicity_violations=0 | [measured] |
| — bound law `\|x - p_k/q_k\| <= 1/(q_k q_{k+1})` | cases=53,710, violations=0, equalities=5,000 (the terminating rational case, see §3) | [measured] |
| — semiconvergents strictly between `C_{k-1}` and `C_k` | cases=522,622, violations=0 | [measured] |
| — best-approximation optimality on random boxes | cases=5,000, violations=0, mismatches=0 | [measured] |
| — Stern-Brocot path round trip | cases=5,000, violations=0 | [measured] |
| Golden constants | pi, e, sqrt(2) prefixes; exact dyadics of stored doubles — all pass | [measured against published digits] |
| `cargo test` debug / release | 6 cross-check + 8 golden + 6 property + 1 caveat integration tests + 18 doctests = 39 tests, all pass | [measured] |
| MSRV `cargo +1.70.0 test` | all pass (Cargo.lock moved aside for the check) | [measured] |
| `cargo build --target thumbv7em-none-eabihf` | clean (target already installed; nothing downloaded) | [measured] |
| clippy `--all-targets -D warnings` | clean | [measured] |
| `cargo fmt --check` | clean | [measured] |
| `RUSTDOCFLAGS='-D warnings' cargo doc --no-deps` | clean | [measured] |
| `cargo package` | clean | [measured] |
| crates.io `continued-fractions` | HTTP 404 (name free at build time, 2026-12-30); subsequently published on crates.io (max 0.1.1 at this prose correction) | [measured] |

Cross-check design: the brute-force references in `tests/common/mod.rs` are
written from scratch (own Euclidean expansion, own Stern-Brocot descent, own
exhaustive search), so the cross-checks compare two different algorithms rather
than one implementation with itself. The full-box search uses a
numerator window of ±3 around the nearest integer to `x q`; for a fixed
denominator the error is minimised by an integer nearest to `x q`, so every
candidate that can tie or beat it lies within one step of that integer. The
smaller box additionally scans **every** numerator in range, with no window.

## 2. Design decisions

| # | Decision | Label |
|---|---|---|
| D1 | **Exact `i128`/`i128` rationals only**, canonical (den > 0, gcd = 1). Equality and ordering are therefore exact. [design] | |
| D2 | **Ordering without cross-multiplication.** `Rational::cmp_value` uses the Euclidean (continued fraction) ordering, so no product is ever formed and no comparison can overflow. [proved] | |
| D3 | **Two separately named approximations.** `best_approximation` (first kind, provably optimal, `O(max_den)`) and `best_convergent` (second kind, `O(log)`, carries the `1/(q Q)` bound). Publishing only one of them, or pretending the bound belongs to the first, would be a wrong claim. [design] | |
| D4 | **The convergent bound is reported as data.** `BestApproximation::convergent_bound` is `1/(q_k * max_den)` as an exact rational, next to the convergent it applies to. [design] | |
| D5 | **Floor-based expansion** (`a0 = floor(x)`), so negative rationals have a negative first partial quotient and positive later ones; the canonical "last term exceeds one" rule falls out of the Euclidean algorithm, so the expansion is unique. [proved] | |
| D6 | **Semiconvergents** are `(p_{k-1} + t p_k)/(q_{k-1} + t q_k)` for `t = 1 .. a_k - 1`, i.e. the mediants strictly between `C_{k-1}` and `C_k`. [design] | |
| D7 | **Stern-Brocot paths are run-length encoded** from the canonical expansion, with the last run one step shorter; the encoding is exact and bijective with the tree. [proved by exhaustive comparison, §2 of the cross-check] | |
| D8 | **Checked arithmetic everywhere.** The convergent recurrence, the rational operations and the approximation searches report `CfError::Overflow` / `OutOfRange`; nothing wraps and no answer is approximated to fit. [design] | |
| D9 | **Numeric envelope `\|num\|, den, max_den <= 2^63`** for the searches: every intermediate product then fits in `u128`, so all comparisons are exact. Outside the envelope the API errors instead of guessing. [design] | |
| D10 | **Floats are read as their exact dyadic value**, never as a decimal intent. `f64_to_rational(0.1)` is `3602879701896397 / 2^55`; the crate says so in the docs and in the error bounds. [design] | |
| D11 | **No allocation in core paths.** Lazy iterators; the digit window and the path buffer are caller-provided. [design] | |

## 3. The caveat this crate refuses to hide

The textbook bound `|x - p/q| < 1/(q Q)` is a property of the **convergent
(best approximation of the second kind)** selection. It is *not* a property of
the first-kind optimum `min |x - p/q|`.

- Concrete counterexample: `x = 1251/2500`, `max_den = 1000`. The
  first-kind optimum is `500/999` with error `251/2497500 ~ 1.005e-4`, while
  `1/(q Q) = 1/999000 ~ 1.001e-6` — violated by two orders of magnitude.
  The convergent selection returns `1/2`, which satisfies the bound.
  [proved by construction, verified in the test suite]
- Measured over the full box (129,600 cases): the first-kind optimum and the
  convergent selection differ in **21,948** cases, and the bound fails for the
  first-kind optimum in **9,274** cases. It fails for the convergent selection
  in **0**. [measured, `tests/caveat.rs`]
- The same split shows up in the intermediate fractions: the convergents and
  semiconvergents are a *family* of good approximations, not the set of all
  first-kind optima.

The crate therefore returns both, names both, and states the proof of each.

One more honesty note: for a **rational** `x` the convergent bound is met
with **equality** at the penultimate convergent (the classical strict
inequality holds for irrational `x`). The measured property suite counts
5,000 such equalities in 53,710 checks and treats them as expected, not as
violations. [measured]

## 4. Bugs found and fixed during validation

1. **Double reduction in the tie-break path** (`src/approx.rs`). When the
   nearest integer to `x q` was ambiguous, the candidate was reduced twice
   and came back as the wrong fraction (for example `7/4` with `Q = 2`
   returned `1/1` instead of `2/1`). Found by the full-box cross-check:
   26 mismatches. Fixed by building the reduced candidate and its reduced
   error in one place. Regression-covered by the cross-check and the
   property suite. [measured]
2. **The mediant ladder could not express an infinite bound** (`1/0` is not a
   `Rational`). `walk` now takes explicit boundary pairs internally and
   `walk_from_root` walks from the tree's own boundaries. [measured]
3. Harness-side bug (library was correct): the first version of the
   cross-check compared the brute-force error with an extra factor of `den`
   in the numerator, which reported 16 false violations. Fixed in the test.
   [measured]

## 5. Limits and things this crate does not do

- **No arbitrary precision.** Everything is `i128`. The approximation
  searches are restricted to the `2^63` envelope so that all intermediates
  stay exact in `u128`. [design]
- **The exact first-kind search is `O(max_den)`.** For denominators in the
  billions use `best_convergent`, which is `O(log)` in the length of the
  expansion but is the second-kind optimum, not the first. [design]
- **Floats outside `[2^-126, 2^126]`** (including subnormals) cannot be
  represented exactly as `i128`/`i128` and are rejected with
  `CfError::OutOfRange` rather than silently rounded. [design]
- **The Stern-Brocot tree contains positive rationals only.** Paths for zero
  or negative values are rejected with `CfError::InvalidPath`. [design]
- **`CfError` does not implement `core::error::Error`** because that trait
  reached `core` in Rust 1.81 and this crate's MSRV is 1.70. It implements
  `Display`. [design]
- **No decimals, no parsing, no arbitrary-precision arithmetic.** This crate
  is the continued-fraction kernel, not a number-format library. [design]
- The name `continued-fractions` was free on crates.io (HTTP 404) on
  2026-12-30. [measured] The crate was subsequently published; crates.io
  max version at this prose correction is 0.1.1. [verified-by-fetch]
