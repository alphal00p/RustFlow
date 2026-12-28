//! What is known about the stated errors where the points can miss something: whether the
//! growth of the equations between the points was tested, and whether the values stay when the
//! transport is repeated with more points.
use super::transport::Start;
use crate::{Error, Result};
use rug::Complex;

/// Least factor from the points of a cell to those of the repeat.
const MORE_POINTS: f64 = 1.6;
/// Largest change of a value in the repeat, over its stated error.
const LARGEST_CHANGE: f64 = 0.1;

/// Whether the points were tested for how the equations grow between them. The stated error
/// belongs to the written value, provided the points resolve the true solution: if the start
/// values belong to a smooth solution and the true ones do not, their errors can grow between
/// the points unseen, and no repeat with more points has to show it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorGrowth {
    /// The zeros of the denominators are known, and in every cell the points show the growth
    /// of the errors to a tenth. This is an estimate: for errors that come from other functions
    /// it uses four sets of pseudo-random errors.
    Tested,
    /// The zeros are known, but in a cell errors fall so far, or fall and grow again by so
    /// much, that binary64 numbers do not show their growth, and the cells could not be made
    /// shorter.
    BeyondBinary64,
    /// The source does not know the zeros of its denominators.
    NotTested,
}

impl std::fmt::Display for ErrorGrowth {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let tested = match self {
            Self::Tested => "tested",
            Self::BeyondBinary64 => {
                "not tested, because in a cell errors fall or grow by more than binary64 numbers show"
            }
            Self::NotTested => "not tested",
        };
        write!(
            f,
            "The stated error belongs to the written value, provided the points resolve the true solution. The growth of the equations between the points: {tested}."
        )
    }
}

/// Whether the values were compared with those of a repeat with at least 60 % more points in
/// every cell, see [`super::CollocationOptions::repeat`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValueTest {
    /// No value changed by more than a tenth of its stated error.
    TestedByRepeat,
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
            Self::TestedByRepeat => "tested by a repeat",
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
    /// Its values and errors at the end of the last cell.
    At(Start),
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

/// Number of points for the repeat of a cell with `count` of them.
pub(super) fn more_points(count: usize) -> usize {
    (count as f64 * MORE_POINTS).ceil() as usize
}

/// Compares the values at the end of the way with those of the repeat, if there are any.
pub(super) fn compare(first: &Start, repeat: Repeat) -> ValueTest {
    let repeat = match repeat {
        Repeat::At(end) => end,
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
        ValueTest::TestedByRepeat
    } else {
        ValueTest::NotSettled
    }
}
