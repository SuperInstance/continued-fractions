//! Additional measurement: how often the first-kind optimum and the
//! convergent selection differ, and how often the theorem-grade bound
//! 1/(q Q) fails for the first-kind optimum.
//!
//! This test asserts nothing about the *values* — it documents the caveat
//! that the crate's docs state, and keeps that statement honest. If a future
//! change made the bound hold universally, this assertion would fail and the
//! documentation would have to be updated at the same time.

mod common;

use continued_fractions::{best_approximation, best_convergent, Rational};

#[test]
fn first_kind_optimum_differs_from_the_convergent_selection() {
    let mut cases: u64 = 0;
    let mut different: u64 = 0;
    let mut bound_violations: u64 = 0;
    let mut first_violation = None;
    for num in -40..=40i128 {
        for den in 1..=40i128 {
            let x = Rational::new(num, den).expect("valid");
            for qmax in 1..=40u128 {
                cases += 1;
                let first_kind = best_approximation(&x, qmax).expect("in envelope");
                let convergent = best_convergent(&x, qmax).expect("in envelope");
                if (first_kind.num, first_kind.den) != (convergent.num, convergent.den) {
                    different += 1;
                }
                // |x - p/q| < 1/(q Q) written as |num q - p den| * Q < den.
                let lhs =
                    (num * first_kind.den - first_kind.num * den).unsigned_abs() as u128 * qmax;
                if lhs >= den as u128 {
                    bound_violations += 1;
                    if first_violation.is_none() {
                        first_violation = Some((num, den, qmax));
                    }
                }
            }
        }
    }
    println!(
        "first-kind vs convergent (box |num|<=40, den<=40, Q<=40): cases={} different={} bound_violations_for_first_kind={}",
        cases, different, bound_violations
    );
    // The documented caveat must stay true: the theorem-grade bound is a
    // property of the convergent selection, not of the first-kind optimum.
    assert!(
        bound_violations > 0,
        "the bound now holds for the first-kind optimum too; update the docs"
    );
}
