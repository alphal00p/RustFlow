//! Start values in their own equations.
use super::{is_finite, log2, size};
use crate::collocation::{BlockPattern, SampleValues};
use crate::{Error, Result};
use rug::{Complex, Float};

/// What the equations say about start values.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StartCheck {
    /// `log2` of the largest rest of an equation over the size of its own function.
    pub rest_log2: f64,
    /// Function and lane where it is.
    pub at: (usize, usize),
}

/// Put start values and their derivatives, `[lane][function]`, into `dy/dx = A y` with the
/// matrix `A` at the start point.
///
/// The rest of every equation is compared with the size of *its own* function, the larger one
/// of `|y|` and `scale |dy/dx|`, where `scale` is the length on which the functions change, for
/// example the distance from the next singular point. Compared with the largest term instead, a
/// function that is missing would look good beside large ones. Refused are a rest above
/// `2^-bits`, numbers that are not finite, and functions that are zero with their derivative,
/// unless `zeros` names them.
///
/// The matrix has to be computed anew at this point, not from the series that gave the values,
/// with every entry set; another one is refused, by a message that calls the program that filled
/// it "the supplier". Give it some more bits than `bits`: with just as many, its own rounding
/// can refuse good values.
///
/// The check does not see
/// * a factor common to all functions that depend on each other, nor any other solution of the
///   same equations: only a second source of the start values does;
/// * an error of a function that shows only in the equation of a much larger one, where it is
///   small beside the size of that one;
/// * anything if `scale` is much too small: the rest is multiplied by it, the values are not;
/// * anything if the derivatives were computed as `A y`: take them from the series.
pub fn check_start(
    pattern: &BlockPattern,
    matrix: &SampleValues,
    values: &[Vec<Complex>],
    derivatives: &[Vec<Complex>],
    scale: &Float,
    zeros: &[usize],
    bits: u32,
) -> Result<StartCheck> {
    let functions = pattern.dimension();
    let wrong = |lanes: &[Vec<Complex>]| lanes.iter().any(|lane| lane.len() != functions);
    if values.is_empty() || values.len() != derivatives.len() || wrong(values) || wrong(derivatives)
    {
        return Err(Error::InvalidInput(format!(
            "the check of the start needs values and derivatives of all {functions} functions in \
             the same lanes"
        )));
    }
    matrix.check(pattern.entries().len(), values.len(), bits)?;
    if !scale.is_finite() || *scale <= 0 {
        return Err(Error::InvalidInput(
            "the scale of the start is a length: positive and finite".into(),
        ));
    }
    let scale = log2(scale);
    let mut worst = StartCheck {
        rest_log2: f64::NEG_INFINITY,
        at: (0, 0),
    };
    for (lane, (values, derivatives)) in values.iter().zip(derivatives).enumerate() {
        let mut rests = derivatives.clone();
        for (function, value) in values.iter().chain(derivatives).enumerate() {
            if !is_finite(value) {
                let function = function % functions;
                return Err(Error::InvalidInput(format!(
                    "the start value of function {function} in lane {lane} is not finite"
                )));
            }
        }
        for (entry, &(row, column)) in pattern.entries().iter().enumerate() {
            rests[row as usize] -= matrix.get(entry, lane) * &values[column as usize];
        }
        for (function, rest) in rests.iter().enumerate() {
            let own = size(&values[function]).max(scale + size(&derivatives[function]));
            if own == f64::NEG_INFINITY {
                if zeros.contains(&function) && rest.is_zero() {
                    continue;
                }
                return Err(Error::InvalidInput(format!(
                    "the start value of function {function} in lane {lane} is zero with its \
                     derivative: it is missing, or its equation is not solved"
                )));
            }
            let rest = scale + size(rest) - own;
            // A matrix that is no number gives no number here.
            if rest.is_nan() || rest > worst.rest_log2 {
                worst = StartCheck {
                    rest_log2: rest,
                    at: (function, lane),
                };
            }
            if rest.is_nan() || rest > -f64::from(bits) {
                return Err(Error::Accuracy(format!(
                    "the start values do not solve their equations: function {function} in lane \
                     {lane} leaves 2^{rest:.1} of its size, the limit is 2^-{bits}"
                )));
            }
        }
    }
    Ok(worst)
}
