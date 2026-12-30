//! Exact rational numbers over `i128` pairs.
//!
//! A `Rational` is always kept in canonical shape: the denominator is
//! strictly positive and `gcd(|num|, den) == 1`. Every constructor and every
//! operation therefore returns a value that compares equal to any other
//! representation of the same number, which is what makes the rest of the
//! crate (continued fractions, convergents, error bounds) able to rely on
//! equality and ordering being exact.
//!
//! No floating point is used anywhere in this module.

use core::cmp::Ordering;

/// Greatest common divisor of two `u128` values.
pub(crate) fn gcd_u128(a: u128, b: u128) -> u128 {
    let mut a = a;
    let mut b = b;
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// An exact rational number `num / den` in canonical form.
///
/// # Invariants
///
/// * `den > 0`
/// * `gcd(|num|, den) == 1`
///
/// Both invariants are established by every constructor, so two `Rational`
/// values are equal exactly when they denote the same number.
///
/// # Example
///
/// ```
/// use continued_fractions::Rational;
///
/// let a = Rational::new(2, 4).unwrap(); // reduced to 1/2
/// assert_eq!(a, Rational::new(1, 2).unwrap());
/// assert!(Rational::new(1, 0).is_none());
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rational {
    pub(crate) num: i128,
    pub(crate) den: i128,
}

impl Rational {
    /// Build a canonical rational from a numerator and a denominator.
    ///
    /// Returns `None` when `den == 0`, when `den == i128::MIN` (the sign
    /// cannot be flipped), or when the reduction cannot be represented.
    ///
    /// # Example
    ///
    /// ```
    /// use continued_fractions::Rational;
    ///
    /// assert_eq!(Rational::new(-6, -8).unwrap(), Rational::new(3, 4).unwrap());
    /// ```
    pub fn new(num: i128, den: i128) -> Option<Rational> {
        if den == 0 || den == i128::MIN {
            return None;
        }
        let (n, d) = if den < 0 { (-num, -den) } else { (num, den) };
        let neg = n < 0;
        let mut a = n.unsigned_abs();
        let mut b = d as u128;
        let g = gcd_u128(a, b);
        if g > 1 {
            a /= g;
            b /= g;
        }
        let num = if neg {
            if a > i128::MAX as u128 {
                i128::MIN
            } else {
                -(a as i128)
            }
        } else {
            a as i128
        };
        if b > i128::MAX as u128 {
            return None;
        }
        Some(Rational {
            num,
            den: b as i128,
        })
    }

    /// The rational number `v / 1`.
    pub const fn from_i128(v: i128) -> Rational {
        Rational { num: v, den: 1 }
    }

    /// The rational number `0`.
    pub const fn zero() -> Rational {
        Rational { num: 0, den: 1 }
    }

    /// The rational number `1`.
    pub const fn one() -> Rational {
        Rational { num: 1, den: 1 }
    }

    /// The (possibly negative) numerator.
    pub const fn num(self) -> i128 {
        self.num
    }

    /// The strictly positive denominator.
    pub const fn den(self) -> i128 {
        self.den
    }

    /// Whether the value is exactly zero.
    pub const fn is_zero(self) -> bool {
        self.num == 0
    }

    /// Whether the denominator is one, i.e. the value is an integer.
    pub const fn is_integer(self) -> bool {
        self.den == 1
    }

    /// Whether the value is strictly negative.
    pub const fn is_negative(self) -> bool {
        self.num < 0
    }

    /// Whether the value is strictly positive.
    pub const fn is_positive(self) -> bool {
        self.num > 0
    }

    /// The sign of the value: `-1`, `0` or `1`.
    pub const fn signum(self) -> i32 {
        if self.num < 0 {
            -1
        } else if self.num > 0 {
            1
        } else {
            0
        }
    }

    /// The additive inverse, or `None` when the numerator is `i128::MIN`.
    pub fn checked_neg(self) -> Option<Rational> {
        Rational::new(self.num.checked_neg()?, self.den)
    }

    /// The absolute value, or `None` when the numerator is `i128::MIN`.
    pub fn checked_abs(self) -> Option<Rational> {
        if self.num < 0 {
            self.checked_neg()
        } else {
            Some(self)
        }
    }

    /// Exact sum, or `None` on overflow.
    pub fn checked_add(self, other: Rational) -> Option<Rational> {
        let g = gcd_u128(self.den as u128, other.den as u128) as i128;
        let d2 = other.den / g;
        let b1 = self.den / g;
        let num = self
            .num
            .checked_mul(d2)?
            .checked_add(other.num.checked_mul(b1)?)?;
        let den = self.den.checked_mul(d2)?;
        Rational::new(num, den)
    }

    /// Exact difference, or `None` on overflow.
    pub fn checked_sub(self, other: Rational) -> Option<Rational> {
        self.checked_add(other.checked_neg()?)
    }

    /// Exact product, or `None` on overflow.
    pub fn checked_mul(self, other: Rational) -> Option<Rational> {
        let g1 = gcd_u128(self.num.unsigned_abs(), other.den as u128) as i128;
        let g2 = gcd_u128(other.num.unsigned_abs(), self.den as u128) as i128;
        let num = self
            .num
            .checked_div(g1)?
            .checked_mul(other.num.checked_div(g2)?)?;
        let den = self
            .den
            .checked_div(g2)?
            .checked_mul(other.den.checked_div(g1)?)?;
        Rational::new(num, den)
    }

    /// Exact quotient, or `None` when dividing by zero or on overflow.
    pub fn checked_div(self, other: Rational) -> Option<Rational> {
        if other.num == 0 {
            return None;
        }
        let g1 = gcd_u128(self.num.unsigned_abs(), other.den as u128) as i128;
        let g2 = gcd_u128(other.num.unsigned_abs(), self.den as u128) as i128;
        let num = self
            .num
            .checked_div(g1)?
            .checked_mul(other.den.checked_div(g2)?)?;
        let den = self
            .den
            .checked_div(g2)?
            .checked_mul(other.num.checked_div(g1)?)?;
        Rational::new(num, den)
    }

    /// Nearest `f64` to this value.
    ///
    /// This is a convenience conversion only: the result is *not* exact in
    /// general and is never used by the crate's own arithmetic. Use
    /// `crate::dyadic::f64_to_rational` when the exact binary value of a
    /// float matters.
    pub fn to_f64(self) -> f64 {
        self.num as f64 / self.den as f64
    }

    /// Compare two rationals exactly.
    ///
    /// The comparison uses the Euclidean (continued fraction) ordering, so no
    /// intermediate product is ever formed and no overflow is possible.
    pub fn cmp_value(self, other: Rational) -> Ordering {
        match (self.num.cmp(&0), other.num.cmp(&0)) {
            (Ordering::Less, Ordering::Greater) => Ordering::Less,
            (Ordering::Greater, Ordering::Less) => Ordering::Greater,
            (Ordering::Less, Ordering::Less) => cmp_positive(
                self.num.unsigned_abs(),
                self.den as u128,
                other.num.unsigned_abs(),
                other.den as u128,
            )
            .reverse(),
            (Ordering::Greater, Ordering::Greater) => cmp_positive(
                self.num.unsigned_abs(),
                self.den as u128,
                other.num.unsigned_abs(),
                other.den as u128,
            ),
            (Ordering::Equal, Ordering::Equal) => Ordering::Equal,
            (Ordering::Less, Ordering::Equal) => Ordering::Less,
            (Ordering::Greater, Ordering::Equal) => Ordering::Greater,
            (Ordering::Equal, Ordering::Less) => Ordering::Greater,
            (Ordering::Equal, Ordering::Greater) => Ordering::Less,
        }
    }
}

/// Compare two strictly positive rationals given as unsigned magnitudes.
///
/// The Euclidean ordering: compare the integer parts; when they agree,
/// compare the reciprocals of the fractional parts, which reverses the order.
/// Each step shrinks the operands like the Euclidean algorithm, so the loop
/// terminates and never multiplies.
fn cmp_positive(a: u128, b: u128, c: u128, d: u128) -> Ordering {
    let mut flip = false;
    let (mut a, mut b, mut c, mut d) = (a, b, c, d);
    loop {
        let qa = a / b;
        let qc = c / d;
        if qa != qc {
            let ord = qa.cmp(&qc);
            return if flip { ord.reverse() } else { ord };
        }
        let ra = a % b;
        let rc = c % d;
        if ra == 0 && rc == 0 {
            return Ordering::Equal;
        }
        if ra == 0 {
            // a/b is an integer and c/d is not, with the same integer part:
            // a/b < c/d.
            return if flip {
                Ordering::Greater
            } else {
                Ordering::Less
            };
        }
        if rc == 0 {
            return if flip {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }
        // Compare 1/(fractional part) instead; this reverses the order.
        a = b;
        b = ra;
        c = d;
        d = rc;
        flip = !flip;
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Rational) -> Ordering {
        self.cmp_value(*other)
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Rational) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl core::fmt::Display for Rational {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}
