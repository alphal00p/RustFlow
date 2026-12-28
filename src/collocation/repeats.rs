//! What is known about the stated errors where the points can miss something: whether the
//! growth of the equations between the points was tested, and whether the values stay when the
//! transport is repeated with more points.
use super::transport::Start;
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
    /// of the errors to a tenth.
    Tested,
    /// The source does not know the zeros of its denominators.
    NotTested,
}

impl std::fmt::Display for ErrorGrowth {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let tested = match self {
            Self::Tested => "tested",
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
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ValueTest {
    /// No value changed by more than a tenth of its stated error.
    TestedByRepeat,
    /// A value changed by more than that, and `target_met` is false.
    NotSettled,
    /// No repeat was asked for, or there were not enough points for it.
    NotTested,
}

impl std::fmt::Display for ValueTest {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TestedByRepeat => "tested by a repeat",
            Self::NotSettled => "not settled",
            Self::NotTested => "not tested",
        })
    }
}

/// Number of points for the repeat of a cell with `count` of them.
pub(super) fn more_points(count: usize) -> usize {
    (count as f64 * MORE_POINTS).ceil() as usize
}

/// Compares the values at the end of the way with those of the repeat, if there is one.
pub(super) fn compare(first: &Start, repeat: Option<&Start>) -> ValueTest {
    let Some(repeat) = repeat else {
        return ValueTest::NotTested;
    };
    let settled = first.iter().zip(repeat).all(|(first, repeat)| {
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
