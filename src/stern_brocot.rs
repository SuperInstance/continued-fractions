//! Stern-Brocot paths, path decoding, and the mediant ladder.
//!
//! The Stern-Brocot tree contains every strictly positive rational number
//! exactly once. The tree starts at the root `1/1`; the left child of a
//! node is the mediant of the node and its left boundary, the right child the
//! mediant of the node and its right boundary.
//!
//! # Paths and continued fractions
//!
//! The path from the root to a node is written as a string of `L` and `R`
//! steps. For the canonical expansion `x = [a0; a1, ..., an]` the path is
//! the run-length encoding
//!
//! * `a0 >= 1`: runs `R^{a0}, L^{a1}, R^{a2}, L^{a3}, ...`
//! * `a0 == 0`: runs `L^{a1}, R^{a2}, L^{a3}, ...`
//!
//! with the length of the **last** run reduced by one (a run of length zero
//! disappears). That single adjustment is what makes the encoding exact: it
//! is the `[... , an] = [... , an - 1, 1]` ambiguity removed on the tree
//! side as well.
//!
//! # Example
//!
//! ```
//! use continued_fractions::{from_path, Rational};
//!
//! // 3/2 = [1; 2] has the path "RL".
//! let mut buf = [0u8; 8];
//! let n = continued_fractions::path_to_bytes(&Rational::new(3, 2).unwrap(), &mut buf).unwrap();
//! assert_eq!(&buf[..n], b"RL");
//! assert_eq!(from_path("RL").unwrap(), Rational::new(3, 2).unwrap());
//! ```

use crate::rational::Rational;
use crate::CfError;

/// A step in a Stern-Brocot path.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    /// Step to the left child (the node is smaller than the target).
    Left,
    /// Step to the right child (the node is larger than the target).
    Right,
}

/// Write the Stern-Brocot path of a positive rational, one run at a time.
///
/// Each call reports a direction and the number of consecutive steps in that
/// direction. Runs longer than `u64::MAX` are reported in several chunks.
///
/// The rational must be strictly positive: the tree contains no zero and no
/// negative node.
///
/// # Example
///
/// ```
/// use continued_fractions::{write_path_runs, Direction, Rational};
///
/// let mut runs = Vec::new();
/// write_path_runs(&Rational::new(3, 2).unwrap(), |d, n| runs.push((d, n))).unwrap();
/// assert_eq!(runs, vec![(Direction::Right, 1), (Direction::Left, 1)]);
/// ```
pub fn write_path_runs(x: &Rational, mut f: impl FnMut(Direction, u64)) -> Result<(), CfError> {
    if !x.is_positive() {
        return Err(CfError::InvalidPath);
    }
    let mut digits = x.cf();
    let first = match digits.next() {
        Some(a) => a,
        None => return Err(CfError::InvalidPath),
    };
    // Pending run: (direction, length). Emitted once we know it is not last.
    let mut pending: Option<(Direction, i128)> = None;
    if first >= 1 {
        pending = Some((Direction::Right, first));
    }
    let mut next_dir = Direction::Left;
    for a in digits {
        if let Some((dir, len)) = pending.take() {
            emit_run(dir, len, &mut f);
        }
        pending = Some((next_dir, a));
        next_dir = match next_dir {
            Direction::Left => Direction::Right,
            Direction::Right => Direction::Left,
        };
    }
    if let Some((dir, len)) = pending {
        // The last run is one step shorter.
        emit_run(dir, len - 1, &mut f);
    }
    Ok(())
}

fn emit_run(dir: Direction, len: i128, f: &mut impl FnMut(Direction, u64)) {
    if len <= 0 {
        return;
    }
    let mut remaining = len as u128;
    const CHUNK: u128 = u64::MAX as u128;
    while remaining > 0 {
        let take = if remaining > CHUNK { CHUNK } else { remaining };
        f(dir, take as u64);
        remaining -= take;
    }
}

/// The total number of steps of the Stern-Brocot path of `x`.
///
/// # Example
///
/// ```
/// use continued_fractions::{path_len, Rational};
///
/// assert_eq!(path_len(&Rational::new(3, 2).unwrap()).unwrap(), 2);
/// ```
pub fn path_len(x: &Rational) -> Result<usize, CfError> {
    let mut total: u128 = 0;
    write_path_runs(x, |_, n| {
        total = total.saturating_add(n as u128);
    })?;
    if total > usize::MAX as u128 {
        return Err(CfError::Overflow);
    }
    Ok(total as usize)
}

/// Write the Stern-Brocot path of `x` as `L`/`R` bytes into `buf`.
///
/// Returns the number of bytes written. The buffer must be large enough for
/// the whole path; otherwise `CfError::PathTooLong` is returned.
///
/// # Example
///
/// ```
/// use continued_fractions::{path_to_bytes, Rational};
///
/// let mut buf = [0u8; 4];
/// let n = path_to_bytes(&Rational::new(2, 3).unwrap(), &mut buf).unwrap();
/// assert_eq!(&buf[..n], b"LR");
/// ```
pub fn path_to_bytes(x: &Rational, buf: &mut [u8]) -> Result<usize, CfError> {
    let mut written = 0usize;
    write_path_runs(x, |dir, n| {
        let byte = match dir {
            Direction::Left => b'L',
            Direction::Right => b'R',
        };
        for _ in 0..n {
            if written < buf.len() {
                buf[written] = byte;
            }
            written += 1;
        }
    })?;
    if written > buf.len() {
        return Err(CfError::PathTooLong);
    }
    Ok(written)
}

/// Decode a Stern-Brocot path into the rational number it addresses.
///
/// The empty path is the root `1/1`. Any character other than `L` or `R`
/// is rejected.
///
/// # Example
///
/// ```
/// use continued_fractions::{from_path, Rational};
///
/// assert_eq!(from_path("").unwrap(), Rational::one());
/// assert_eq!(from_path("LLR").unwrap(), Rational::new(2, 5).unwrap());
/// assert_eq!(from_path("LR").unwrap(), Rational::new(2, 3).unwrap());
/// ```
pub fn from_path(path: &str) -> Result<Rational, CfError> {
    let (mut ln, mut ld) = (0i128, 1i128);
    let (mut rn, mut rd) = (1i128, 0i128);
    let (mut pn, mut pd) = (1i128, 1i128);
    for byte in path.bytes() {
        match byte {
            b'L' => {
                rn = pn;
                rd = pd;
            }
            b'R' => {
                ln = pn;
                ld = pd;
            }
            _ => return Err(CfError::InvalidPath),
        }
        pn = ln.checked_add(rn).ok_or(CfError::Overflow)?;
        pd = ld.checked_add(rd).ok_or(CfError::Overflow)?;
    }
    Rational::new(pn, pd).ok_or(CfError::InvalidPath)
}

/// Walk the mediant ladder between two bounds towards a target.
///
/// The ladder starts at the mediant of `lower` and `upper` and repeatedly
/// replaces the bound on the side the target is not on. Each step is reported
/// to `f` together with the mediant that was reached; returning `false`
/// from `f` stops the walk early and the mediant reached so far is
/// returned.
///
/// The bounds must satisfy `lower < upper` and `lower <= x <= upper`.
///
/// # Example
///
/// ```
/// use continued_fractions::{walk, Direction, Rational};
///
/// let lower = Rational::new(1, 3).unwrap();
/// let upper = Rational::new(1, 2).unwrap();
/// let x = Rational::new(2, 5).unwrap();
/// let mut steps = 0;
/// let found = walk(&x, &lower, &upper, |_, _| {
///     steps += 1;
///     true
/// })
/// .unwrap();
/// assert_eq!(found, x);
/// ```
pub fn walk(
    x: &Rational,
    lower: &Rational,
    upper: &Rational,
    f: impl FnMut(Direction, &Rational) -> bool,
) -> Result<Rational, CfError> {
    if lower.cmp_value(*upper) != core::cmp::Ordering::Less {
        return Err(CfError::InvalidPath);
    }
    walk_bounds(x, lower.num(), lower.den(), upper.num(), upper.den(), f)
}

/// Walk the Stern-Brocot ladder from the tree's own boundaries to a target.
///
/// The bounds are \`0/1\` and \`1/0\` (the point at infinity), so this is the
/// plain Stern-Brocot search for a positive rational.
///
/// # Example
///
/// ```
/// use continued_fractions::{walk_from_root, Rational};
///
/// let x = Rational::new(3, 2).unwrap();
/// let found = walk_from_root(&x, |_, _| true).unwrap();
/// assert_eq!(found, x);
/// ```
pub fn walk_from_root(
    x: &Rational,
    f: impl FnMut(Direction, &Rational) -> bool,
) -> Result<Rational, CfError> {
    if !x.is_positive() {
        return Err(CfError::InvalidPath);
    }
    walk_bounds(x, 0, 1, 1, 0, f)
}

/// The ladder itself, over explicit boundary pairs.
///
/// A boundary with denominator zero is the point at infinity.
fn walk_bounds(
    x: &Rational,
    mut ln: i128,
    mut ld: i128,
    mut rn: i128,
    mut rd: i128,
    mut f: impl FnMut(Direction, &Rational) -> bool,
) -> Result<Rational, CfError> {
    loop {
        let pn = ln.checked_add(rn).ok_or(CfError::Overflow)?;
        let pd = ld.checked_add(rd).ok_or(CfError::Overflow)?;
        let mediant = Rational::new(pn, pd).ok_or(CfError::InvalidPath)?;
        match mediant.cmp_value(*x) {
            core::cmp::Ordering::Equal => return Ok(mediant),
            core::cmp::Ordering::Less => {
                if !f(Direction::Right, &mediant) {
                    return Ok(mediant);
                }
                ln = pn;
                ld = pd;
            }
            core::cmp::Ordering::Greater => {
                if !f(Direction::Left, &mediant) {
                    return Ok(mediant);
                }
                rn = pn;
                rd = pd;
            }
        }
    }
}
