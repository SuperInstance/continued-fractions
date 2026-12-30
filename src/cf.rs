//! Continued fraction expansions, convergents and semiconvergents.
//!
//! # Canonical form
//!
//! Every rational number has exactly one *simple* (regular) continued
//! fraction expansion
//!
//! ```text
//! x = a0 + 1/(a1 + 1/(a2 + ... + 1/an))
//! ```
//!
//! with `a0` any integer, `a1..an` positive integers, and — unless the
//! expansion has a single term — `an > 1`. The classic ambiguity
//! `[..., an] = [..., an - 1, 1]` is removed by requiring the last term to
//! exceed one, so the expansion of a given rational is unique. This crate
//! always produces that canonical form, and the trailing `1` case never
//! appears.
//!
//! For negative rationals the expansion uses `a0 = floor(x)`, so that the
//! fractional part stays positive and every later partial quotient is
//! positive. For example `-40/3 = [-14; 1, 2]`.
//!
//! # Example
//!
//! ```
//! use continued_fractions::Rational;
//!
//! let x = Rational::new(13, 27).unwrap();
//! let digits: Vec<i128> = x.cf().collect();
//! assert_eq!(digits, vec![0, 2, 13]);
//! ```

use crate::rational::Rational;
use crate::CfError;

impl Rational {
    /// The canonical continued fraction expansion of this number.
    ///
    /// # Example
    ///
    /// ```
    /// use continued_fractions::Rational;
    ///
    /// let digits: Vec<i128> = Rational::new(13, 27).unwrap().cf().collect();
    /// assert_eq!(digits, vec![0, 2, 13]);
    /// ```
    pub fn cf(&self) -> CfIter<'_> {
        CfIter::new(self)
    }

    /// The convergents of this number.
    ///
    /// # Example
    ///
    /// ```
    /// use continued_fractions::Rational;
    ///
    /// let cs: Vec<_> = Rational::new(13, 27).unwrap().convergents().collect();
    /// assert_eq!(cs[1].unwrap().num, 1);
    /// ```
    pub fn convergents(&self) -> Convergents<'_> {
        Convergents::new(self)
    }

    /// The semiconvergents of this number.
    ///
    /// # Example
    ///
    /// ```
    /// use continued_fractions::Rational;
    ///
    /// let sc: Vec<_> = Rational::new(13, 27).unwrap().semiconvergents().collect();
    /// assert_eq!(sc.len(), 13);
    /// assert_eq!(sc[0].unwrap().num, 1);
    /// ```
    pub fn semiconvergents(&self) -> Semiconvergents<'_> {
        Semiconvergents::new(self)
    }
}

/// A single partial quotient of a continued fraction.
///
/// Partial quotients are signed only in the first position (where
/// `floor(x)` may be negative); every later partial quotient is a positive
/// integer that always fits in `i128`.
pub type Digit = i128;

/// A lazy iterator over the partial quotients of a rational number.
///
/// The iterator owns no allocation: it holds only the current Euclidean
/// remainder pair.
#[derive(Clone, Debug)]
pub struct CfIter<'a> {
    x: &'a Rational,
    started: bool,
    done: bool,
    n: u128,
    d: u128,
}

/// A lazy iterator over the partial quotients of a rational number.
///
/// This is the type returned by `Rational::cf`.
pub type Cf<'a> = CfIter<'a>;

impl<'a> CfIter<'a> {
    /// Start the expansion of `x`.
    pub fn new(x: &'a Rational) -> CfIter<'a> {
        CfIter {
            x,
            started: false,
            done: false,
            n: 0,
            d: 0,
        }
    }
}

impl<'a> Iterator for CfIter<'a> {
    type Item = Digit;

    fn next(&mut self) -> Option<Digit> {
        if self.done {
            return None;
        }
        if !self.started {
            self.started = true;
            let a0 = self.x.num.div_euclid(self.x.den);
            let r = self.x.num.rem_euclid(self.x.den);
            if r == 0 {
                self.done = true;
                return Some(a0);
            }
            self.n = self.x.den as u128;
            self.d = r as u128;
            return Some(a0);
        }
        let q = self.n / self.d;
        let r = self.n % self.d;
        if r == 0 {
            self.done = true;
            return Some(q as i128);
        }
        self.n = self.d;
        self.d = r;
        Some(q as i128)
    }
}

/// One convergent `p_k / q_k` of a continued fraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Convergent {
    /// Index `k` of the convergent (`k = 0` is `a0/1`).
    pub index: u32,
    /// Numerator `p_k`.
    pub num: i128,
    /// Denominator `q_k` (always positive).
    pub den: i128,
}

/// A lazy iterator over the convergents of a rational number.
///
/// The recurrence `p_k = a_k p_{k-1} + p_{k-2}`, `q_k = a_k q_{k-1} +
/// q_{k-2}` is evaluated with checked arithmetic: an iteration that would
/// overflow yields `Err(CfError::Overflow)` instead of a wrapped value.
#[derive(Clone, Debug)]
pub struct Convergents<'a> {
    cf: CfIter<'a>,
    pm: i128,
    qm: i128,
    p: i128,
    q: i128,
    index: u32,
    have_first: bool,
    done: bool,
}

impl<'a> Convergents<'a> {
    /// Start the convergent sequence of `x`.
    pub fn new(x: &'a Rational) -> Convergents<'a> {
        Convergents {
            cf: CfIter::new(x),
            pm: 1,
            qm: 0,
            p: 0,
            q: 1,
            index: 0,
            have_first: false,
            done: false,
        }
    }
}

impl<'a> Iterator for Convergents<'a> {
    type Item = Result<Convergent, CfError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        if !self.have_first {
            self.have_first = true;
            let a0 = match self.cf.next() {
                Some(a) => a,
                None => {
                    self.done = true;
                    return None;
                }
            };
            self.p = a0;
            self.q = 1;
            self.pm = 1;
            self.qm = 0;
            return Some(Ok(Convergent {
                index: 0,
                num: self.p,
                den: self.q,
            }));
        }
        let a = match self.cf.next() {
            Some(a) => a,
            None => {
                self.done = true;
                return None;
            }
        };
        let new_p = match a.checked_mul(self.p).and_then(|v| v.checked_add(self.pm)) {
            Some(v) => v,
            None => {
                self.done = true;
                return Some(Err(CfError::Overflow));
            }
        };
        let new_q = match a.checked_mul(self.q).and_then(|v| v.checked_add(self.qm)) {
            Some(v) => v,
            None => {
                self.done = true;
                return Some(Err(CfError::Overflow));
            }
        };
        self.pm = self.p;
        self.qm = self.q;
        self.p = new_p;
        self.q = new_q;
        self.index += 1;
        Some(Ok(Convergent {
            index: self.index,
            num: self.p,
            den: self.q,
        }))
    }
}

/// One semiconvergent (intermediate fraction) of a continued fraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Semiconvergent {
    /// Index `k` of the stage: the fraction lies between `C_{k-1}` and `C_k`.
    pub stage: u32,
    /// The interpolation parameter `t` (`1 <= t < a_k`).
    pub t: u32,
    /// Numerator `p_{k-1} + t p_k`.
    pub num: i128,
    /// Denominator `q_{k-1} + t q_k` (always positive).
    pub den: i128,
}

/// A lazy iterator over the semiconvergents of a rational number.
///
/// # Definition
///
/// For the expansion `[a0; a1, ..., an]` with convergents `C_0 .. C_n`,
/// the semiconvergents of stage `k` (`k >= 1`) are
///
/// ```text
/// S_{k,t} = (p_{k-1} + t p_k) / (q_{k-1} + t q_k),   t = 1, 2, ..., a_k - 1
/// ```
///
/// i.e. the mediants between `C_{k-1}` and `C_k`; `t = a_k` would be the
/// next convergent `C_{k+1}`. A stage with `a_k == 1` has no
/// semiconvergents.
#[derive(Clone, Debug)]
pub struct Semiconvergents<'a> {
    cf: CfIter<'a>,
    pm: i128,
    qm: i128,
    p: i128,
    q: i128,
    index: u32,
    have_first: bool,
    done: bool,
    stage: u32,
    cur_a: u64,
    cur_t: u64,
    stage_active: bool,
}

impl<'a> Semiconvergents<'a> {
    /// Start the semiconvergent sequence of `x`.
    pub fn new(x: &'a Rational) -> Semiconvergents<'a> {
        Semiconvergents {
            cf: CfIter::new(x),
            pm: 1,
            qm: 0,
            p: 0,
            q: 1,
            index: 0,
            have_first: false,
            done: false,
            stage: 0,
            cur_a: 0,
            cur_t: 1,
            stage_active: false,
        }
    }
}

impl<'a> Iterator for Semiconvergents<'a> {
    type Item = Result<Semiconvergent, CfError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if self.stage_active {
                let t = self.cur_t;
                if t < self.cur_a {
                    self.cur_t += 1;
                    let num = match self
                        .p
                        .checked_mul(t as i128)
                        .and_then(|v| v.checked_add(self.pm))
                    {
                        Some(v) => v,
                        None => {
                            self.done = true;
                            return Some(Err(CfError::Overflow));
                        }
                    };
                    let den = match self
                        .q
                        .checked_mul(t as i128)
                        .and_then(|v| v.checked_add(self.qm))
                    {
                        Some(v) => v,
                        None => {
                            self.done = true;
                            return Some(Err(CfError::Overflow));
                        }
                    };
                    return Some(Ok(Semiconvergent {
                        stage: self.stage,
                        t: t as u32,
                        num,
                        den,
                    }));
                }
                self.stage_active = false;
            }
            if self.done {
                return None;
            }
            let a = match self.cf.next() {
                Some(a) => a,
                None => {
                    self.done = true;
                    return None;
                }
            };
            if !self.have_first {
                self.have_first = true;
                self.p = a;
                self.q = 1;
                self.pm = 1;
                self.qm = 0;
                continue;
            }
            let new_p = match a.checked_mul(self.p).and_then(|v| v.checked_add(self.pm)) {
                Some(v) => v,
                None => {
                    self.done = true;
                    return Some(Err(CfError::Overflow));
                }
            };
            let new_q = match a.checked_mul(self.q).and_then(|v| v.checked_add(self.qm)) {
                Some(v) => v,
                None => {
                    self.done = true;
                    return Some(Err(CfError::Overflow));
                }
            };
            self.pm = self.p;
            self.qm = self.q;
            self.p = new_p;
            self.q = new_q;
            self.index += 1;
            self.stage = self.index;
            self.cur_a = if a > 0 { a as u64 } else { 0 };
            self.cur_t = 1;
            self.stage_active = self.cur_a >= 2;
        }
    }
}

/// Number of partial quotients a `CfWindow` can hold.
pub const CF_WINDOW_CAPACITY: usize = 64;

/// A fixed-capacity window of partial quotients.
///
/// Useful when the caller wants the digits as a contiguous slice without
/// paying for a heap allocation.
#[derive(Clone, Debug)]
pub struct CfWindow {
    digits: [Digit; CF_WINDOW_CAPACITY],
    len: usize,
}

impl CfWindow {
    /// An empty window.
    pub const fn new() -> CfWindow {
        CfWindow {
            digits: [0; CF_WINDOW_CAPACITY],
            len: 0,
        }
    }

    /// Drop all stored digits.
    pub fn clear(&mut self) {
        self.len = 0;
    }

    /// Number of stored digits.
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Whether no digit is stored.
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The stored digits.
    pub fn as_slice(&self) -> &[Digit] {
        &self.digits[..self.len]
    }

    /// Append one digit, or fail when the window is full.
    pub fn push(&mut self, digit: Digit) -> Result<(), CfError> {
        if self.len == CF_WINDOW_CAPACITY {
            return Err(CfError::WindowFull);
        }
        self.digits[self.len] = digit;
        self.len += 1;
        Ok(())
    }

    /// Fill the window with the expansion of `x` and return the digit count.
    pub fn fill(&mut self, x: &Rational) -> Result<usize, CfError> {
        self.clear();
        for digit in x.cf() {
            self.push(digit)?;
        }
        Ok(self.len)
    }
}

impl Default for CfWindow {
    fn default() -> Self {
        CfWindow::new()
    }
}
