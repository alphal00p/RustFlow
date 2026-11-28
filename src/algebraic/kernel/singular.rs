//! Singular points of the connection on one straight line.
use super::*;

// ---------------------------------------------------------------------------
// Singular points
// ---------------------------------------------------------------------------

/// Singular parameters of one line, as binary64 pairs for step selection.
pub(super) struct Singularities {
    pub(super) points: Vec<(f64, f64)>,
}

impl Singularities {
    pub(super) fn radius(&self, center: f64) -> f64 {
        self.points
            .iter()
            .map(|&(re, im)| (re - center).hypot(im))
            .fold(f64::INFINITY, f64::min)
    }
}

impl CanonicalKernel {
    /// Zeros in the line parameter of every singular polynomial. A zero on the
    /// closed segment rejects the path.
    pub(super) fn singularities(
        &self,
        start: &[Rational],
        direction: &[Rational],
        digits: u32,
        context: &RunContext,
    ) -> Result<Singularities> {
        let exact_start = start
            .iter()
            .map(|x| (x.clone(), Rational::zero()))
            .collect::<Vec<_>>();
        let exact_direction = direction
            .iter()
            .map(|x| (x.clone(), Rational::zero()))
            .collect::<Vec<_>>();
        let powers = linear_powers(
            Exact,
            &exact_start,
            &exact_direction,
            &self.max_exponents,
            usize::MAX - 1,
        );
        let variable = symbol!("symbolica_amflow::canonical_kernel_parameter");
        let on_path = || {
            Error::Unsupported(
                "straight path meets a singular point of the canonical connection; use explicit prescribed physical transport".into(),
            )
        };
        let mut points = Vec::new();
        for polynomial in &self.singular {
            context.cancellation.check()?;
            let coefficients = polynomial
                .groups
                .iter()
                .flat_map(|group| &group.terms)
                .map(|term| {
                    (
                        (term.re.clone(), term.im.clone()),
                        term.exponents.as_slice(),
                    )
                })
                .collect::<Vec<_>>();
            let mut line = line_polynomial(
                Exact,
                coefficients.iter().map(|(c, e)| (c, *e)),
                &powers,
                usize::MAX - 1,
            );
            while line.len() > 1 && Exact.is_zero(line.last().unwrap()) {
                line.pop();
            }
            if Exact.is_zero(&line[0]) && line.len() == 1 {
                return Err(Error::InvalidInput(
                    "straight path lies identically on a singular surface of the canonical connection".into(),
                ));
            }
            // Both ends are tested exactly: the start is the constant term and
            // the destination the sum of all coefficients.
            let at_destination = line.iter().fold(Exact.zero(), |sum, coefficient| {
                Exact.add(&sum, coefficient)
            });
            if Exact.is_zero(&line[0]) || Exact.is_zero(&at_destination) {
                return Err(on_path());
            }
            match line.len() {
                1 => {}
                2 if line.iter().all(|c| c.1.is_zero()) => {
                    // Exact rational zero: decide the segment test exactly.
                    let zero = -(&line[0].0 / &line[1].0);
                    if !zero.is_negative() && zero <= Rational::one() {
                        return Err(on_path());
                    }
                    points.push((zero.to_f64(), 0.0));
                }
                3 if line.iter().all(|c| c.1.is_zero()) => {
                    // Real quadratic: its discriminant and its values at both
                    // ends decide the segment test exactly.
                    let (c, b, a) = (&line[0].0, &line[1].0, &line[2].0);
                    let discriminant = &(b * b) - &(&Rational::from(4) * &(a * c));
                    let (a_value, b_value) = (a.to_f64(), b.to_f64());
                    if discriminant.is_negative() {
                        let re = -b_value / (2.0 * a_value);
                        let im = (-discriminant.to_f64()).sqrt() / (2.0 * a_value.abs());
                        points.push((re, im));
                        points.push((re, -im));
                    } else {
                        // The ends are nonzero. A sign change brackets one
                        // zero; otherwise both zeros lie inside exactly when
                        // the vertex does and the ends have the sign of `a`.
                        let vertex = -(b / &(&Rational::from(2) * a));
                        let vertex_inside = !vertex.is_negative() && vertex <= Rational::one();
                        if c.is_negative() != at_destination.0.is_negative()
                            || (vertex_inside && c.is_negative() == a.is_negative())
                        {
                            return Err(on_path());
                        }
                        // Stable binary64 zeros for the step selection.
                        let root = discriminant.to_f64().sqrt();
                        let q = -0.5 * (b_value + root.copysign(b_value));
                        points.push((q / a_value, 0.0));
                        if q != 0.0 {
                            points.push((c.to_f64() / q, 0.0));
                        }
                    }
                }
                _ => {
                    let mut found = None;
                    let mut last = None;
                    for bits in [128_u32, 256, 512] {
                        let p = Precision { bits };
                        let numeric = line
                            .iter()
                            .map(|(re, im)| Ring::rational(p, re, im))
                            .collect::<Vec<_>>();
                        match crate::ode::polynomial_roots(p, &numeric, variable) {
                            Ok(zeros) => {
                                found = Some((p, zeros));
                                break;
                            }
                            Err(error) => last = Some(error),
                        }
                    }
                    let Some((p, zeros)) = found else {
                        return Err(last.unwrap_or_else(|| {
                            Error::Numerical("singular points of the path are unresolved".into())
                        }));
                    };
                    let tolerance = p.tolerance(digits.saturating_add(8).min(p.bits / 4));
                    for zero in zeros {
                        if zero.re >= p.real(0)
                            && zero.re <= p.real(1)
                            && p.norm(&C::new(p.real(0), zero.im.clone())) <= tolerance
                        {
                            return Err(on_path());
                        }
                        points.push((zero.re.to_f64(), zero.im.to_f64()));
                    }
                }
            }
        }
        Ok(Singularities { points })
    }
}
