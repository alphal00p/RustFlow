//! What the singular surfaces say about one straight way, as an answer that can be printed.
use super::SystemSource;
use super::surfaces::{RegularAt, SurfaceOnLine};
use super::witness::Zero;
use crate::collocation::{Line, denominator_zeros};
use crate::{Error, Result};
use rug::Rational;
use symbolica::atom::Atom;

/// A zero closer to an end of the way than this, over its length, lies on the end.
const END: f64 = 1e-12;

/// A singular surface that a way crosses.
#[derive(Clone, Debug, PartialEq)]
pub struct Crossing {
    /// Where: 0 is the start of the way and 1 its end. `None` if the whole way lies inside.
    pub place: Option<Rational>,
    /// The polynomial that vanishes on the surface; `None` if it has no formula, see
    /// [`SurfaceOptions::max_formula`](super::SurfaceOptions::max_formula).
    pub surface: Option<Atom>,
    /// Why the transported values are regular there, and the measured difference, if
    /// [somebody has stated it](super::SingularSurfaces::state_regular).
    pub regular: Option<RegularAt>,
}

/// What is known about the singular surfaces on the straight way between two points.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum OnTheWay {
    /// Nothing is known, for this reason. It is no permission.
    NotTested(String),
    /// The way crosses no surface on which any solution is singular. The distance, over the length
    /// of the way, of the nearest one beside it or beyond its ends, if there is one; a transport tests
    /// what is close.
    Clear(Option<f64>),
    /// The way crosses surfaces where some solution is singular. At every one of them
    /// the transported values were found to be regular by a second way.
    RegularBySecondWay(Vec<Crossing>),
    /// The way crosses surfaces where some solution is singular, and nobody has shown for all of them
    /// that the transported values are regular there. They need not be singular.
    Stopped(Vec<Crossing>),
}

impl OnTheWay {
    /// Whether a transport may take the way.
    pub fn may_pass(&self) -> bool {
        matches!(self, Self::Clear(_) | Self::RegularBySecondWay(_))
    }
}

impl std::fmt::Display for Crossing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.surface {
            Some(form) => write!(f, "{form} = 0")?,
            None => write!(f, "a surface without a formula")?,
        }
        match &self.place {
            Some(place) => write!(f, " at {:.6} of the way", place.to_f64())?,
            None => write!(f, " on the whole way")?,
        }
        match &self.regular {
            Some(RegularAt { reason, difference }) => {
                write!(
                    f,
                    " (regular: {reason}; largest difference {difference:.1e})"
                )
            }
            None => write!(f, " (not judged)"),
        }
    }
}

impl std::fmt::Display for OnTheWay {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (words, crossed) = match self {
            Self::NotTested(why) => return write!(f, "not tested: {why}"),
            Self::Clear(None) => return write!(f, "clear"),
            Self::Clear(Some(nearest)) => {
                return write!(f, "clear, the nearest singular point at {nearest:.1e}");
            }
            Self::RegularBySecondWay(all) => ("crosses, regular there by a second way", all),
            Self::Stopped(all) => ("stopped", all),
        };
        let all: Vec<String> = crossed.iter().map(Crossing::to_string).collect();
        write!(f, "{words}: {}", all.join("; "))
    }
}

/// The distance of a point from the way.
fn beside(zero: &(Rational, Rational)) -> f64 {
    let along = zero.0.to_f64();
    (along - along.clamp(0.0, 1.0)).hypot(zero.1.to_f64())
}

fn on_way(zero: &(Rational, Rational)) -> bool {
    zero.1 == 0 && beside(zero) <= END
}

impl SystemSource {
    /// What the singular surfaces say about the straight way `line`, in words that can be
    /// printed beside a result. Without [surfaces](Self::with_surfaces), or if their zeros were
    /// not found, or on a way through complex points, the answer is [`OnTheWay::NotTested`]. An error
    /// is left for points that do not belong to this source.
    pub fn on_the_way(&self, line: &Line) -> Result<OnTheWay> {
        let not_tested = |why: &str| Ok(OnTheWay::NotTested(why.into()));
        let complex = |point: &crate::collocation::ExactPoint| point.0.values().any(|v| v.1 != 0);
        if complex(&line.from) || complex(&line.to) {
            return not_tested("the way goes through complex points");
        }
        let (from, step) = self.way(line)?;
        let Some(surfaces) = &self.surfaces else {
            return not_tested("the singular surfaces of these equations are not known");
        };
        let forms = match surfaces.on_line(&from, &step) {
            Ok(forms) => forms,
            Err(Error::Unsupported(why)) => return not_tested(&why),
            Err(error) => return Err(error),
        };
        let real = |power: &Rational| (power.clone(), Rational::new());
        let (mut crossed, mut nearest) = (vec![], None::<f64>);
        for (surface, SurfaceOnLine { polynomial, .. }) in surfaces.surfaces.iter().zip(&forms) {
            let crossing = |place: Option<Rational>| Crossing {
                place,
                surface: Some(surface.form(&self.variables)),
                regular: surface.regular().cloned(),
            };
            if polynomial.is_empty() {
                crossed.push(crossing(None));
                continue;
            }
            let polynomial = polynomial.iter().map(real).collect();
            let Some(zeros) = denominator_zeros([vec![(polynomial, 1)]]) else {
                return not_tested("the zeros of a surface were not found");
            };
            for zero in zeros {
                if on_way(&zero) {
                    crossed.push(crossing(Some(zero.0)));
                } else if surface.regular().is_none() {
                    nearest = Some(nearest.map_or(beside(&zero), |n| n.min(beside(&zero))));
                }
            }
        }
        let Some(others) = self.zeros_without_formula(&forms, &from, &step) else {
            return not_tested("the zeros of the surfaces without a formula were not found");
        };
        for (zero, _) in others.iter() as std::slice::Iter<'_, Zero> {
            if on_way(zero) {
                crossed.push(Crossing {
                    place: Some(zero.0.clone()),
                    surface: None,
                    regular: None,
                });
            } else {
                nearest = Some(nearest.map_or(beside(zero), |n| n.min(beside(zero))));
            }
        }
        crossed.sort_by(|a, b| a.place.cmp(&b.place));
        Ok(if crossed.is_empty() {
            OnTheWay::Clear(nearest)
        } else if crossed.iter().all(|crossing| crossing.regular.is_some()) {
            OnTheWay::RegularBySecondWay(crossed)
        } else {
            OnTheWay::Stopped(crossed)
        })
    }
}
