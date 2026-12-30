//! Exhaustive cross-checks against independent brute-force references.
//!
//! Every counter in this file is a *release gate*: a non-zero value fails the
//! test. The counts are printed so that the run log carries the evidence.

mod common;

use continued_fractions::{
    best_approximation, best_convergent, from_path, walk_from_root, write_path_runs, Direction,
    Rational,
};

use common::{brute_first_kind, brute_first_kind_windowed, brute_second_kind_error, ref_sb_path};

/// The full box: every |num| <= 40, every 1 <= den <= 40, every 1 <= Q <= 40.
const BOX_NUM: i128 = 40;
const BOX_DEN: i128 = 40;
const BOX_Q: u128 = 40;

#[test]
fn best_approximation_matches_brute_force_over_full_box() {
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    let mut mismatches: u64 = 0;
    let mut first_violation = None;
    let mut first_mismatch = None;

    for num in -BOX_NUM..=BOX_NUM {
        for den in 1..=BOX_DEN {
            let x = Rational::new(num, den).expect("non-zero denominator");
            for qmax in 1..=BOX_Q {
                cases += 1;
                let best = best_approximation(&x, qmax).expect("in envelope");
                let (bp, bq) = brute_first_kind_windowed(num, den, qmax as i128, 3);
                if best.num != bp || best.den != bq {
                    mismatches += 1;
                    if first_mismatch.is_none() {
                        first_mismatch = Some((num, den, qmax, (best.num, best.den), (bp, bq)));
                    }
                }
                // Independent violation check: the brute-force error must not
                // be strictly smaller than the crate's error.
                let crate_err = best.error;
                let brute_err_num = (num * bq - bp * den).unsigned_abs();
                let brute_err_den = (den as u128) * (bq as u128);
                let lhs = crate_err.num() * brute_err_den;
                let rhs = brute_err_num * crate_err.den();
                if rhs < lhs {
                    violations += 1;
                    if first_violation.is_none() {
                        first_violation = Some((num, den, qmax));
                    }
                }
            }
        }
    }

    println!(
        "best_approximation vs brute force (box |num|<=40, den<=40, Q<=40): cases={} violations={} mismatches={}",
        cases, violations, mismatches
    );
    assert_eq!(
        violations, 0,
        "brute force found a strictly better fraction: {:?}",
        first_violation
    );
    assert_eq!(
        mismatches, 0,
        "returned fraction differs from brute force: {:?}",
        first_mismatch
    );
    assert_eq!(cases, 81 * 40 * 40);
}

#[test]
fn best_approximation_matches_fully_exhaustive_brute_force() {
    // Here the brute force really scans every numerator, not a window.
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    let mut mismatches: u64 = 0;
    for num in -6..=6i128 {
        for den in 1..=6i128 {
            let x = Rational::new(num, den).expect("non-zero denominator");
            for qmax in 1..=6i128 {
                cases += 1;
                let best = best_approximation(&x, qmax as u128).expect("in envelope");
                let (bp, bq) = brute_first_kind(num, den, qmax);
                if best.num != bp || best.den != bq {
                    mismatches += 1;
                }
                let brute_err_num = (num * bq - bp * den).unsigned_abs() * (den as u128);
                let brute_err_den = (den as u128) * (bq as u128);
                let lhs = best.error.num() * brute_err_den;
                let rhs = brute_err_num * best.error.den();
                if rhs < lhs {
                    violations += 1;
                }
            }
        }
    }
    println!(
        "best_approximation vs fully exhaustive brute force (box |num|<=6, den<=6, Q<=6): cases={} violations={} mismatches={}",
        cases, violations, mismatches
    );
    assert_eq!(violations, 0);
    assert_eq!(mismatches, 0);
}

#[test]
fn convergent_is_best_approximation_of_second_kind() {
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    let mut first = None;
    for num in -BOX_NUM..=BOX_NUM {
        for den in 1..=BOX_DEN {
            let x = Rational::new(num, den).expect("non-zero denominator");
            for qmax in 1..=BOX_Q {
                cases += 1;
                let c = best_convergent(&x, qmax).expect("in envelope");
                // |q x - p| = |num q - p den| / den
                let crate_err = (num * c.den - c.num * den).abs();
                let brute = brute_second_kind_error(num, den, qmax as i128);
                if crate_err > brute {
                    violations += 1;
                    if first.is_none() {
                        first = Some((num, den, qmax, crate_err, brute));
                    }
                }
            }
        }
    }
    println!(
        "best_convergent vs brute-force second kind (box |num|<=40, den<=40, Q<=40): cases={} violations={}",
        cases, violations
    );
    assert_eq!(
        violations, 0,
        "convergent was not the second-kind best: {:?}",
        first
    );
    assert_eq!(cases, 81 * 40 * 40);
}

#[test]
fn convergent_error_bound_is_strict() {
    // Theorem: |x - p_k/q_k| < 1/(q_k * Q) for the last convergent with
    // q_k <= Q. Written out: |num q - p den| * Q < den.
    let mut cases: u64 = 0;
    let mut violations: u64 = 0;
    let mut first = None;
    for num in -BOX_NUM..=BOX_NUM {
        for den in 1..=BOX_DEN {
            let x = Rational::new(num, den).expect("non-zero denominator");
            for qmax in 1..=BOX_Q {
                cases += 1;
                let c = best_convergent(&x, qmax).expect("in envelope");
                let lhs = (num * c.den - c.num * den).unsigned_abs() as u128 * qmax;
                if lhs >= den as u128 {
                    violations += 1;
                    if first.is_none() {
                        first = Some((num, den, qmax, c));
                    }
                }
            }
        }
    }
    println!(
        "convergent bound |x - p/q| < 1/(q Q) (box |num|<=40, den<=40, Q<=40): cases={} violations={}",
        cases, violations
    );
    assert_eq!(violations, 0, "bound did not hold: {:?}", first);
}

#[test]
fn stern_brocot_paths_match_reference_descent() {
    let mut cases: u64 = 0;
    let mut mismatches: u64 = 0;
    let mut roundtrip_failures: u64 = 0;
    let mut first = None;
    for num in 1..=BOX_NUM {
        for den in 1..=BOX_DEN {
            let x = Rational::new(num, den).expect("non-zero denominator");
            let mut path = String::new();
            write_path_runs(&x, |dir, n| {
                let byte = match dir {
                    Direction::Left => 'L',
                    Direction::Right => 'R',
                };
                for _ in 0..n {
                    path.push(byte);
                }
            })
            .expect("positive rational");
            let reference = ref_sb_path(x.num(), x.den());
            cases += 1;
            if path != reference {
                mismatches += 1;
                if first.is_none() {
                    first = Some((num, den, path.clone(), reference.clone()));
                }
            }
            let decoded = from_path(&path).expect("valid path");
            if decoded != x {
                roundtrip_failures += 1;
            }
        }
    }
    println!(
        "stern-brocot path vs reference descent (box 1<=num<=40, den<=40): cases={} mismatches={} roundtrip_failures={}",
        cases, mismatches, roundtrip_failures
    );
    assert_eq!(mismatches, 0, "path mismatch: {:?}", first);
    assert_eq!(roundtrip_failures, 0);
}

#[test]
fn mediant_ladder_finds_the_target() {
    let mut cases: u64 = 0;
    let mut failures: u64 = 0;
    for num in 1..=BOX_NUM {
        for den in 1..=BOX_DEN {
            let x = Rational::new(num, den).expect("non-zero denominator");
            let found = walk_from_root(&x, |_, _| true).expect("valid bounds");
            cases += 1;
            if found.cmp_value(x) != std::cmp::Ordering::Equal {
                failures += 1;
            }
        }
    }
    println!(
        "mediant ladder reached the target: cases={} failures={}",
        cases, failures
    );
    assert_eq!(failures, 0);
}
