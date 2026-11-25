//! Mellin moments for products of unit mixed massive–massless bubbles.
//! Set h=D/2, x=t/(1+t), y=1-x, T=Gamma(1-h), and
//! H=Gamma(2-h)Gamma(h-1)^2/Gamma(2h-2). Pfaff's transformation and the
//! connection at infinity give the two convergent representations
//! B(t)=-T*(1-x)*F(x) and B(t)=H*y^(2-h)*(1-y)^(1-h)+T*y*F(y),
//! with F(z)=2F1(1,2h-2;h;z). Split at t=1 so both series have z<=1/2.
use super::mixed_bubbles::RadialTerm;
use crate::{ComplexFloat as C, Precision, Result, RunContext};
use std::collections::BTreeMap;
use symbolica::domains::float::{Float, RoundingDirection::Nearest};
use symbolica::prelude::*;

/// Coefficients at z=1/2 of (1-z)^b F(z)^j. The Gauss coefficient ratio
/// for F=2F1(1,a;c;z) gives z(1-z)F'=(c-1)+(az-(c-1))*F. The product rule
/// yields a triangular recurrence coupling adjacent j at the same order.
fn coefficients(
    b: &Rational,
    j: usize,
    a: &Rational,
    c: &Rational,
    p: Precision,
    n: usize,
    context: &RunContext,
) -> Result<Vec<Float>> {
    let bits = p.bits;
    let offset = c - &Rational::one();
    let two = p.real(2);
    let one = p.real(1);
    let mut jc = Vec::new();
    let mut upper = Vec::new();
    let mut lower = Vec::new();
    for k in 0..=j {
        let power = Rational::from(k as i64);
        let v = &offset * &power;
        jc.push(p.rational(&v).re);
        upper.push(p.rational(&(a * &power - b)).re);
        lower.push(p.rational(&(&v + &Rational::one())).re);
    }
    let mut column = vec![one.clone(); j + 1];
    let mut values = Vec::with_capacity(n);
    values.push(one.clone());
    for k in 1..n {
        if k % 64 == 0 {
            context.cancellation.check()?;
        }
        for l in 0..=j {
            let mut sum = column[l]
                .mul_round(&upper[l], bits, Nearest)
                .div_round(&two, bits, Nearest);
            if l > 0 {
                sum = sum.add_round(
                    &jc[l].mul_round(&column[l - 1], bits, Nearest),
                    bits,
                    Nearest,
                );
            }
            column[l] = sum.div_round(&lower[l], bits, Nearest);
            upper[l] = upper[l].add_round(&one, bits, Nearest);
            lower[l] = lower[l].add_round(&one, bits, Nearest);
        }
        values.push(column[j].clone());
    }
    Ok(values)
}

struct Moments<'a> {
    p: Precision,
    a: Rational,
    c: Rational,
    n: usize,
    context: &'a RunContext,
    coefficients: BTreeMap<(Rational, usize), Vec<Float>>,
    values: BTreeMap<(Rational, Rational, usize), Float>,
}

impl<'a> Moments<'a> {
    fn new(a: Rational, c: Rational, p: Precision, context: &'a RunContext) -> Self {
        // Both Gauss profiles have 0<a<=c in the admitted h strip. On
        // |z|=3/4 each F coefficient is <=1, hence |F(z)|<=4.
        // Cauchy's estimate for |u_k| is 4^(ceil(|b|)+j)*(2/3)^k.
        // For the supported indices |alpha|, |b|<40 and j<=8. Beyond n,
        // |alpha+k|>1; (2/3)^2<1/2 bounds the entire geometric tail.
        Self {
            a,
            c,
            p,
            context,
            n: 2 * (p.bits as usize + 144),
            coefficients: BTreeMap::new(),
            values: BTreeMap::new(),
        }
    }

    /// Finite part of the half-interval moment at generic D, obtained by
    /// analytic continuation of 2^(-alpha) sum_k u_k/(alpha+k).
    fn get(&mut self, alpha: Rational, b: Rational, j: usize) -> Result<Option<Float>> {
        if alpha <= Rational::zero() && alpha.is_integer() {
            return Ok(None);
        }
        let key = (alpha.clone(), b.clone(), j);
        if let Some(value) = self.values.get(&key) {
            return Ok(Some(value.clone()));
        }
        let series_key = (b.clone(), j);
        let series = match self.coefficients.entry(series_key) {
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::btree_map::Entry::Vacant(e) => e.insert(coefficients(
                &b,
                j,
                &self.a,
                &self.c,
                self.p,
                self.n,
                self.context,
            )?),
        };
        let p = self.p;
        let mut sum = p.real(0);
        let a = p.rational(&alpha).re;
        for (k, u) in series.iter().enumerate() {
            let denominator = a.add_round(&p.real(k as i64), p.bits, Nearest);
            sum = sum.add_round(&u.div_round(&denominator, p.bits, Nearest), p.bits, Nearest);
        }
        let value = sum.mul_round(&p.pow(&p.i(2), &p.rational(&(-alpha))).re, p.bits, Nearest);
        self.values.insert(key, value.clone());
        Ok(Some(value))
    }
}

fn integrate(
    targets: &[Vec<RadialTerm>],
    h: &Rational,
    p: Precision,
    context: &RunContext,
) -> Result<Option<Vec<C>>> {
    let gamma = |x: &Rational| p.gamma_real(&p.rational(x).re);
    let gh = gamma(h)?;
    let one = Rational::one();
    let u = &one - h;
    let tad = gamma(&u)?;
    let a = h * &Rational::from(2) - Rational::from(2);
    let nu = Rational::from(2) - h;
    let hard = p.div(
        &p.mul(&gamma(&nu)?, &p.powi(&gamma(&(h - &one))?, 2)),
        &gamma(&a)?,
    );
    let mut moments = Moments::new(a, h.clone(), p, context);
    let mut outputs = Vec::with_capacity(targets.len());
    for terms in targets {
        let mut value = p.zero();
        for t in terms {
            context.cancellation.check()?;
            let s = Rational::from(i64::from(t.t_power));
            let r = Rational::from(i64::from(t.one_plus_t_power));
            let n = t.bubbles;
            let weight = p.mul(
                &p.rational(&t.coefficient),
                &p.powi(&tad, t.tadpoles as i64),
            );
            if n == 0 {
                // No scale in a polynomial in t. Other bubble-free moments
                // are Euler beta integrals continued meromorphically in h.
                if t.one_plus_t_power >= 0 {
                    continue;
                }
                let g1 = gamma(&(h + &s))?;
                let g2 = gamma(&(-h.clone() - &s - &r))?;
                let g3 = gamma(&(-r))?;
                value = p.add(&value, &p.mul(&weight, &p.div(&p.mul(&g1, &g2), &g3)));
                continue;
            }
            let ni = Rational::from(n as i64);
            let Some(low) = moments.get(h + &s, &ni - h - &one - &s - &r, n)? else {
                return Ok(None);
            };
            let mut total = p.mul(&p.powi(&p.neg(&tad), n as i64), &C::new(low, p.real(0)));
            let mut choose: i64 = 1;
            for j in 0..=n {
                let m = n - j;
                let mi = Rational::from(m as i64);
                let alpha = -h.clone() - &s - &r + Rational::from(j as i64) + &nu * &mi;
                let b = h + &s - &one + &u * &mi;
                let Some(v) = moments.get(alpha, b, j)? else {
                    return Ok(None);
                };
                let constant = p.mul(&p.powi(&tad, j as i64), &p.powi(&hard, m as i64));
                total = p.add(
                    &total,
                    &p.mul(&p.mul(&p.i(choose), &constant), &C::new(v, p.real(0))),
                );
                choose = choose * m as i64 / (j as i64 + 1);
            }
            value = p.add(&value, &p.mul(&weight, &total));
        }
        outputs.push(p.div(&value, &gh));
    }
    Ok(Some(outputs))
}

pub(crate) fn evaluate(
    targets: &[Vec<RadialTerm>],
    dimension: i64,
    epsilon: &Rational,
    p: Precision,
    context: &RunContext,
) -> Result<Option<Vec<C>>> {
    if targets.iter().flatten().any(|t| {
        t.bubbles > 8
            || t.tadpoles > 8
            || t.t_power.unsigned_abs() > 12
            || t.one_plus_t_power.unsigned_abs() > 12
    }) {
        return Ok(None);
    }
    refined(dimension, epsilon, p, |h, p| {
        integrate(targets, h, p, context)
    })
}

fn refined(
    dimension: i64,
    epsilon: &Rational,
    p: Precision,
    integrator: impl Fn(&Rational, Precision) -> Result<Option<Vec<C>>>,
) -> Result<Option<Vec<C>>> {
    if dimension != 3
        || epsilon.is_zero()
        || epsilon <= &Rational::from((-1, 16))
        || epsilon >= &Rational::from((1, 16))
        || !(64..=4096).contains(&p.bits)
        || epsilon.denominator_ref().significant_bits() > u64::from(p.bits / 3)
    {
        return Ok(None);
    }
    let h = Rational::from((3, 2)) - epsilon;
    // Confirm numerical stability including cancellations between different
    // endpoint moments and radial terms; no single term is rounded to the
    // requested precision until after continuation and summation.
    let Some(first) = integrator(&h, Precision { bits: p.bits + 40 })? else {
        return Ok(None);
    };
    let hi = Precision { bits: p.bits + 88 };
    let Some(second) = integrator(&h, hi)? else {
        return Ok(None);
    };
    let tolerance = hi.powi(&hi.i(2), -(p.bits as i64)).re;
    for (x, y) in first.iter().zip(&second) {
        let magnitude = hi.norm(y);
        let scale = if magnitude > hi.real(1) {
            magnitude
        } else {
            hi.real(1)
        };
        if !hi.finite(x)
            || !hi.finite(y)
            || hi.norm(&hi.sub(x, y)) > tolerance.mul_round(&scale, hi.bits, Nearest)
        {
            return Ok(None);
        }
    }
    Ok(Some(second.iter().map(|v| p.round(v)).collect()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn term(bubbles: usize, mass_power: i32) -> RadialTerm {
        RadialTerm {
            coefficient: Rational::one(),
            t_power: 0,
            one_plus_t_power: mass_power,
            bubbles,
            tadpoles: 0,
        }
    }

    #[test]
    fn half_interval_moments_match_the_two_mass_vacuum_sunset_on_both_sides() -> Result<()> {
        let p = Precision::decimal(45)?;
        // One mixed bubble integrated against a unit massive line. Direct
        // Feynman parametrization gives Gamma(1/2+eps)^2/[eps(1-2 eps)].
        // At negative epsilon this directly tests the UV continuation.
        for eps in [Rational::from((1, 40)), Rational::from((-1, 50))] {
            let values = evaluate(
                &[vec![term(1, -1)], vec![term(0, -2)], vec![term(0, 1)]],
                3,
                &eps,
                p,
                &RunContext::default(),
            )?
            .unwrap();
            let g = p.gamma_real(&p.rational(&(Rational::from((1, 2)) + &eps)).re)?;
            let pole = &eps * &(Rational::one() - Rational::from(2) * &eps);
            let sunset = p.div(&p.mul(&g, &g), &p.rational(&pole));
            assert!(p.close(&values[0], &sunset, 40));
            assert!(p.close(&values[1], &g, 40)); // squared one-loop tadpole
            assert_eq!(values[2], p.zero()); // polynomial with no scale
        }
        Ok(())
    }

    #[test]
    fn rejects_exact_pole_and_unsupported_region() -> Result<()> {
        let ctx = RunContext::default();
        let p = Precision::decimal(40)?;
        for (d, eps) in [
            (3, Rational::zero()),
            (4, Rational::from((1, 50))),
            (3, Rational::from((1, 4))),
        ] {
            assert!(evaluate(&[vec![term(1, -1)]], d, &eps, p, &ctx)?.is_none());
        }
        Ok(())
    }

}
