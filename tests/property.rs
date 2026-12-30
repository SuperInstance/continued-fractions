//! Property tests with a fixed-seed SplitMix64 generator.
//!
//! The seed is fixed so that every run exercises exactly the same cases and
//! a failure is reproducible.

mod common;

use continued_fractions::{best_approximation, from_path, path_to_bytes, Rational};

use common::{brute_first_kind, ref_cf, ref_convergents, SplitMix64};

/// The fixed seed of the property suite.
const SEED: u64 = 0x0123_4567_89ab_cdef;
/// Rounds of the property suite.
const ROUNDS: usize = 5_000;

/// A random rational with a modest numerator and denominator.
fn random_rational(rng: &mut SplitMix64) -> Rational {
    let num = (rng.next_u64() % 2_000_001) as i128 - 1_000_000;
    let den = (rng.next_u64() % 1_000_000 + 1) as i128;
    Rational::new(num, den).expect("valid")
}

#[test]
fn canonical_expansion_is_canonical_and_unique() {
    let mut rng = SplitMix64::new(SEED);
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    for _ in 0..ROUNDS {
        let x = random_rational(&mut rng);
        let digits: Vec<i128> = x.cf().collect();
        cases += 1;

        // The expansion is the canonical one: it matches the independent
        // reference expansion digit for digit.
        if digits != ref_cf(x.num(), x.den()) {
            violations += 1;
            continue;
        }
        // Canonical form rules.
        if digits.len() > 1 {
            if *digits.last().unwrap() <= 1 {
                violations += 1; // the trailing 1 ambiguity must be removed
            }
            if digits[1..].iter().any(|&d| d < 1) {
                violations += 1; // every later partial quotient is positive
            }
        }
        // Uniqueness: the expansion reproduces the input exactly.
        let convergents = ref_convergents(&digits);
        let (p, q) = *convergents.last().expect("at least one convergent");
        if Rational::new(p, q).expect("valid") != x {
            violations += 1;
        }
    }
    println!(
        "canonical expansion: rounds={} cases={} violations={}",
        ROUNDS, cases, violations
    );
    assert_eq!(violations, 0);
}

#[test]
fn convergents_alternate_around_x_and_shrink() {
    let mut rng = SplitMix64::new(SEED);
    let mut cases: u64 = 0;
    let mut alternation_violations: u64 = 0;
    let mut monotonicity_violations: u64 = 0;
    for _ in 0..ROUNDS {
        let x = random_rational(&mut rng);
        let (n, d) = (x.num(), x.den());
        let mut previous_sign = 0i8;
        let mut previous_error: Option<(i128, i128)> = None; // (E, q)
        for c in x.convergents() {
            let c = c.expect("convergents fit");
            cases += 1;
            let signed = n * c.den - c.num * d;
            let sign = if signed > 0 {
                1i8
            } else if signed < 0 {
                -1i8
            } else {
                0i8
            };
            // Convergents alternate around x (and the last one is exact).
            if sign != 0 {
                if previous_sign != 0 && sign == previous_sign {
                    alternation_violations += 1;
                }
                previous_sign = sign;
            }
            let error = (signed.abs(), c.den);
            if let Some((pe, pq)) = previous_error {
                // |x - p_k/q_k| = E/(d q_k) strictly decreases with k.
                if pe * error.1 <= error.0 * pq {
                    monotonicity_violations += 1;
                }
            }
            previous_error = Some(error);
        }
    }
    println!(
        "convergent alternation and shrinkage: cases={} alternation_violations={} monotonicity_violations={}",
        cases, alternation_violations, monotonicity_violations
    );
    assert_eq!(alternation_violations, 0);
    assert_eq!(monotonicity_violations, 0);
}

#[test]
fn convergent_bound_law_holds() {
    // |x - p_k/q_k| <= 1/(q_k q_{k+1}), written as E * q_{k+1} <= d.
    // The inequality is strict unless x is rational and the expansion ends at
    // k+1 (then the bound is met exactly).
    let mut rng = SplitMix64::new(SEED);
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    let mut equalities: u64 = 0;
    for _ in 0..ROUNDS {
        let x = random_rational(&mut rng);
        let (n, d) = (x.num(), x.den());
        let convergents: Vec<_> = x
            .convergents()
            .map(|c| c.expect("convergents fit"))
            .collect();
        for (k, c) in convergents.iter().enumerate() {
            if k + 1 >= convergents.len() {
                continue;
            }
            let next = convergents[k + 1];
            let e = (n * c.den - c.num * d).abs();
            cases += 1;
            let lhs = e * next.den;
            if lhs > d {
                violations += 1;
            } else if lhs == d {
                equalities += 1;
            }
        }
    }
    println!(
        "convergent bound |x - p_k/q_k| <= 1/(q_k q_(k+1)): cases={} violations={} equalities={}",
        cases, violations, equalities
    );
    assert_eq!(violations, 0);
}

#[test]
fn semiconvergents_sit_between_their_convergents() {
    let mut rng = SplitMix64::new(SEED);
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    for _ in 0..ROUNDS {
        let x = random_rational(&mut rng);
        let convergents: Vec<_> = x
            .convergents()
            .map(|c| c.expect("convergents fit"))
            .collect();
        for s in x.semiconvergents() {
            let s = s.expect("semiconvergents fit");
            let k = s.stage as usize;
            if k == 0 || k >= convergents.len() {
                continue;
            }
            let lower = convergents[k - 1];
            let upper = convergents[k];
            // s must lie strictly between C_{k-1} and C_k.
            let above_lower = s.num * lower.den - lower.num * s.den;
            let below_upper = upper.num * s.den - s.num * upper.den;
            cases += 1;
            if above_lower == 0 || below_upper == 0 || above_lower.signum() != below_upper.signum()
            {
                violations += 1;
            }
        }
    }
    println!(
        "semiconvergents lie strictly between C_(k-1) and C_k: cases={} violations={}",
        cases, violations
    );
    assert_eq!(violations, 0);
}

#[test]
fn best_approximation_is_optimal_on_random_boxes() {
    let mut rng = SplitMix64::new(SEED);
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    let mut mismatches: u64 = 0;
    for _ in 0..ROUNDS {
        let num = (rng.next_u64() % 401) as i128 - 200;
        let den = (rng.next_u64() % 200 + 1) as i128;
        let max_den = (rng.next_u64() % 60 + 1) as u128;
        let x = Rational::new(num, den).expect("valid");
        let best = best_approximation(&x, max_den).expect("in envelope");
        let (bp, bq) = brute_first_kind(num, den, max_den as i128);
        cases += 1;
        if best.num != bp || best.den != bq {
            mismatches += 1;
        }
        // The brute force must never be strictly better.
        let brute_num = (num * bq - bp * den).unsigned_abs();
        let brute_den = (den as u128) * (bq as u128);
        if brute_num * best.error.den() < best.error.num() * brute_den {
            violations += 1;
        }
    }
    println!(
        "best approximation optimality on random boxes: cases={} violations={} mismatches={}",
        cases, violations, mismatches
    );
    assert_eq!(violations, 0);
    assert_eq!(mismatches, 0);
}

#[test]
fn stern_brocot_paths_round_trip() {
    let mut rng = SplitMix64::new(SEED);
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    for _ in 0..ROUNDS {
        let length = (rng.next_u64() % 24) as usize;
        let mut path = String::new();
        for _ in 0..length {
            path.push(if rng.next_u64() & 1 == 0 { 'L' } else { 'R' });
        }
        let x = from_path(&path).expect("valid path");
        cases += 1;
        let mut buf = [0u8; 512];
        match path_to_bytes(&x, &mut buf) {
            Ok(n) => {
                if &buf[..n] != path.as_bytes() {
                    violations += 1;
                }
            }
            Err(_) => violations += 1,
        }
    }
    println!(
        "stern-brocot path round trip: cases={} violations={}",
        cases, violations
    );
    assert_eq!(violations, 0);
}
