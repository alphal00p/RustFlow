//! What is known about the stated errors where the points can miss something: whether the
//! growth of the equations between the points was tested, and whether the values stay when the
//! transport is repeated with more points.
use super::transport::Start;
use crate::{Error, Result};
use rug::Complex;

/// Least number of new points of a cell in the repeat, over those that the transport has seen.
const NEW_POINTS: f64 = 0.6;
/// Points that only test the equations in the repeat. Its errors are not used.
pub(super) const REPEAT_CHECKS: usize = 2;
/// Largest change of a value in the repeat, over its stated error.
const LARGEST_CHANGE: f64 = 0.1;

/// Whether the points were tested for how the equations grow between them. The stated error
/// belongs to the written value, provided the points resolve the true solution: if the start
/// values belong to a smooth solution and the true ones do not, their errors can grow between
/// the points unseen, and no repeat with more points has to show it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorGrowth {
    /// The zeros of the denominators are known, or the caller has stated with
    /// [`super::CollocationOptions::nothing_nearer`] that none is near, in every cell the points
    /// show the growth of the errors to a tenth, and by an estimate no more than a tenth of the
    /// stated errors at the end is rounding of the solutions that carry them. **This is an
    /// estimate that was tested on examples, no bound and no certificate. It does not say that the
    /// stated errors are right: they can be too large by many orders of magnitude.** No case that is
    /// too small by more than a tenth was found, which is no proof; `docs/collocation.md` has the
    /// examples and the cases that are known to be wrong.
    Tested,
    /// The same, but errors fall so far, or fall and grow again by so much, that binary64 numbers
    /// do not show their growth: in a cell, and the cells could not be made shorter, or below the
    /// rounding of other errors on the way, where shorter cells do not help. **Do not use the
    /// stated errors**: they can be too small or too large by any factor, more than 1e11 in tests,
    /// those of the transport itself included. They can also be right, since the estimate of the
    /// rounding is mostly too large. `target_met` is false, also if a repeat agrees.
    BeyondBinary64,
    /// Nobody says what lies between the points: the source does not know the zeros of its
    /// denominators or did not find them, and the caller has not stated that none is near, or
    /// the points are too far apart for the statement. The growth was not measured, and
    /// `target_met` is false. What is said about [`Self::BeyondBinary64`] can be true without a
    /// sign of it.
    NotTested,
}

impl std::fmt::Display for ErrorGrowth {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let tested = match self {
            Self::Tested => "tested, by an estimate",
            Self::BeyondBinary64 => {
                return f.write_str(
                    "The stated error can be wrong by any factor and must not be used: errors fall or grow by more than binary64 numbers show, so that their growth is not tested. Allow more cells, or divide the way if the points are stored; if this does not help, an error falls below the rounding of others and grows again.",
                );
            }
            Self::NotTested => "not tested",
        };
        write!(
            f,
            "The stated error belongs to the written value, provided the points resolve the true solution. The growth of the equations between the points: {tested}."
        )
    }
}

/// Whether the values were compared with those of a repeat with at least 60 % new points in
/// every cell, see [`super::CollocationOptions::repeat`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValueTest {
    /// No value changed by more than a tenth of its stated error. This is no proof that the
    /// values are right: both transports can make the same mistake, and neither sees the errors of
    /// the start values.
    TestedByRepeat {
        /// Points of the solution in the repeat at which the transport had not seen the matrix,
        /// those of its test included: the least number of all cells. Without such points a
        /// repeat tests nothing.
        new_points: usize,
    },
    /// A value changed by more than that, and `target_met` is false.
    NotSettled,
    /// The transport reached its end, but the repeat failed on the way, for this reason. It
    /// counts like [`Self::NotSettled`], and `target_met` is false.
    RepeatFailed(String),
    /// The source has stored points, and too few of them for a repeat.
    TooFewPoints,
    /// No repeat was asked for.
    NotTested,
}

impl ValueTest {
    /// Whether a repeat gives a reason to doubt the values.
    pub(super) fn unsettled(&self) -> bool {
        matches!(self, Self::NotSettled | Self::RepeatFailed(_))
    }
}

impl std::fmt::Display for ValueTest {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TestedByRepeat { new_points } => {
                return write!(
                    f,
                    "a repeat with at least {new_points} new points in every cell agrees, no proof"
                );
            }
            Self::NotSettled => "not settled",
            Self::RepeatFailed(why) => {
                return write!(f, "not settled: the repeat failed: {why}");
            }
            Self::TooFewPoints => "not tested: too few stored points for a repeat",
            Self::NotTested => "not tested",
        })
    }
}

/// The repeat of a transport that goes along with it.
pub(super) enum Repeat {
    /// Its values and errors at the end of the last cell, and the least number of new points of
    /// a cell so far.
    At(Start, usize),
    /// There is none, or no longer one.
    Ended(ValueTest),
}

impl Repeat {
    /// After an error of the numbers the values of the transport stay, but they are not
    /// settled. Any other error ends the transport as well.
    pub(super) fn failed(error: Error) -> Result<Self> {
        match error {
            Error::Accuracy(_)
            | Error::InsufficientPrecision { .. }
            | Error::Limit(_)
            | Error::Numerical(_) => Ok(Self::Ended(ValueTest::RepeatFailed(error.to_string()))),
            _ => Err(error),
        }
    }
}

/// Number of points for the solution in the repeat of a cell in which the transport has seen the
/// matrix at `seen` points, those of its test included: all of these, and new ones. Only the new
/// ones can show something else.
pub(super) fn more_points(seen: usize) -> usize {
    seen + (seen as f64 * NEW_POINTS).ceil() as usize
}

/// Compares the values at the end of the way with those of the repeat, if there are any.
pub(super) fn compare(first: &Start, repeat: Repeat) -> ValueTest {
    let (repeat, new_points) = match repeat {
        Repeat::At(end, new_points) => (end, new_points),
        Repeat::Ended(why) => return why,
    };
    let settled = first.iter().zip(&repeat).all(|(first, repeat)| {
        let (first, repeat) = (&first.point, &repeat.point);
        first
            .values
            .iter()
            .zip(&repeat.values)
            .enumerate()
            .all(|(c, (value, other))| {
                let change = super::long_modulus(&Complex::with_val(value.prec(), value - other));
                let allowed = LARGEST_CHANGE * (first.inherited[c] + first.defect[c]);
                // Not true for an error that is not a number.
                change <= allowed
            })
    });
    if settled {
        ValueTest::TestedByRepeat { new_points }
    } else {
        ValueTest::NotSettled
    }
}
