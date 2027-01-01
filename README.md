# continued-fractions

**Exact continued-fraction arithmetic for rational numbers — canonical
expansions, convergents, semiconvergents, provably best rational
approximation with exact error bounds, and Stern-Brocot paths.**
0-dependency, `#![no_std]`, `#![forbid(unsafe_code)]`.

Every number is an exact `i128`/`i128` rational; there is no floating point
anywhere in the library. Failures are typed: an operation that would overflow
returns `CfError::Overflow` instead of a wrapped value.

```toml
[dependencies]
continued-fractions = "0.1"
```

Docs: <https://docs.rs/continued-fractions>.

## The one sentence you must not misread

**"Best rational approximation" means two different things, they have
different answers, and only one of them carries the textbook error bound.**
This crate returns both, separately named:

| Function | Minimises | Guarantee |
|---|---|---|
| `best_approximation` | `\|x - p/q\|` (first kind) | **provably optimal** over all `q <= max_den`; the exact error is returned |
| `best_convergent` | `\|q x - p\|` (second kind) | `\|x - p/q\| < 1/(q * max_den)` — the classical convergent bound, proved in the docs |

The bound `1/(q max_den)` belongs to the *convergent* selection. It is **not**
a property of the first-kind optimum: for `x = 1251/2500` and
`max_den = 1000` the first-kind optimum is `500/999` (error `1.005e-4`)
while the bound is `1.001e-6`. Measured over a full small-box sweep, the
first-kind optimum violates that bound in 9,274 of 129,600 cases; the
convergent selection violates it in **0**.

## What it solves

- **Rational reconstruction.** Turn a stored `f64` back into the exact
  dyadic rational it is, then find the small fraction that produced it. The
  crate never guesses a decimal intent: `0.1f64` is
  `3602879701896397 / 2^55`, not `1/10`, and every bound it reports is a
  statement about the bits you actually stored.
- **Tolerance selection.** "The cheapest fraction inside this tolerance" is
  answered exactly, with the error returned as an exact rational rather than
  a float.
- **Gear and ratio design.** `16/9`, `64/48`, `1/3`: the expansion shows
  the next better ratio at the next scale, and the semiconvergents show the
  intermediate designs you can actually reach.
- **Float forensics.** Compare a stored double against every rational in a
  denominator range and know exactly how far apart they are.

## Quickstart

```rust
use continued_fractions::{best_approximation, best_convergent, Rational};

let x = Rational::new(13, 27).unwrap();

// The canonical expansion: 13/27 = [0; 2, 13].
let digits: Vec<i128> = x.cf().collect();
assert_eq!(digits, vec![0, 2, 13]);

// The best fraction with denominator at most 10, and its exact error.
let best = best_approximation(&x, 10).unwrap();
assert_eq!((best.num, best.den), (1, 2));
assert_eq!(best.error.to_string(), "1/54");

// The convergent selection, with the theorem-grade bound.
let c = best_convergent(&x, 10).unwrap();
assert_eq!((c.num, c.den), (1, 2));
assert_eq!(best.convergent_bound.to_string(), "1/20");
```

## Public API

| Area | Items |
|---|---|
| Type | `Rational` (canonical `i128`/`i128`), `new`, `from_i128`, `num`, `den`, `checked_add/sub/mul/div`, `cmp_value` |
| Expansion | `Rational::cf()` (type alias `Cf`), `Rational::convergents()`, `Rational::semiconvergents()`, `CfWindow` (fixed-capacity digit buffer) |
| Approximation | `best_approximation`, `best_convergent`, `convergent_error`, `ExactError`, `BestApproximation` |
| Stern-Brocot | `write_path_runs`, `path_to_bytes`, `path_len`, `from_path`, `walk`, `walk_from_root`, `Direction` |
| Floats | `dyadic::f64_to_rational` (exact binary64 value) |
| Errors | `CfError::{Overflow, OutOfRange, EmptyRange, InvalidPath, PathTooLong, WindowFull, NotFinite}` (`#[non_exhaustive]`) |

No allocation in any core path: the iterators are lazy, and the two places
that need a buffer (digit window, path bytes) take a caller-provided one.

## Documented limits

| Item | Limit | Beyond it |
|---|---|---|
| `best_approximation` | `O(max_den)` checked integer steps | use `best_convergent` (`O(log)`) for very large bounds |
| Numeric envelope | `\|num\|, den, max_den <= 2^63` | `CfError::OutOfRange` — never a wrong answer |
| `f64_to_rational` | exact value must fit `i128`/`i128` | magnitudes below `2^-126` or above `2^126` give `CfError::OutOfRange`; `NaN`/`inf` give `CfError::NotFinite` |
| `CfWindow` | 64 partial quotients | `CfError::WindowFull` |
| `CfError` | implements `Display`, not `core::error::Error` | `core::error::Error` needs Rust 1.81; this crate's MSRV is 1.70 |

## How this differs from the usual rational crates

- [`fraction`](https://crates.io/crates/fraction) 0.17.1 (154M all-time
  downloads), [`num-rational`](https://crates.io/crates/num-rational) 0.4.2
  (556M) and [`rational`](https://crates.io/crates/rational) 1.10.0 (36.1k)
  are lossless fraction/decimal containers and arithmetic. They do not do
  continued fractions, best approximations or Stern-Brocot paths, and they do
  not run on a target without an allocator.
  [measured: crates.io API, 2026-12-30]
- This crate is the opposite bet: no allocator, no dependencies, no `unsafe`,
  and every result carries an exact error bound rather than a rounded one.
  It is not a decimal parser and it does not do arbitrary-precision
  arithmetic beyond `i128`.
- The crates.io name `continued-fractions` was free (HTTP 404) when this
  crate was built. [measured: crates.io API, 2026-12-30] The crate was
  subsequently published on crates.io.

## Validation

See `RESULTS.md` for the full ledger.

- Exhaustive small-box cross-checks: **129,600 cases** (every `|num| <= 40`,
  every `1 <= den <= 40`, every `1 <= Q <= 40`) against an independent
  brute-force reference — **0 violations, 0 mismatches**; the convergent
  selection is the second-kind optimum in **0 violating** cases; the bound
  `1/(q Q)` holds in **0 violating** cases. [measured]
- Stern-Brocot paths: **1,600 paths** cross-checked against an independent
  tree descent — **0 mismatches, 0 round-trip failures**. [measured]
- Property suite (fixed-seed SplitMix64, 5,000 rounds): canonical-form
  uniqueness, convergent alternation and shrinkage, the bound law
  `|x - p_k/q_k| <= 1/(q_k q_{k+1})`, semiconvergent placement, and
  approximation optimality — **0 violations** across 650,042 checked cases.
  [measured]
- Golden constants: the published continued fractions of pi, e and the square
  root of two, and the exact dyadic values of stored doubles.
  [measured against published digits]
- Host debug and release pass; `thumbv7em-none-eabihf` builds; clippy
  `-D warnings`, `fmt --check`, `cargo doc -D warnings`, `cargo package`
  and MSRV 1.70.0 all clean. [measured]

## Labels

[proved] definitional/exhaustive · [measured] logged output · [design] chosen
construction · [inferred] reasoned from facts · [unverified] not confirmed
here. See `RESULTS.md` for the evidence ledger and every discrepancy.

## License

MIT OR Apache-2.0 — see [`LICENSE-MIT`](LICENSE-MIT) and
[`LICENSE-APACHE`](LICENSE-APACHE). Copyright (c) 2026 Casey DiGennaro /
SuperInstance.
