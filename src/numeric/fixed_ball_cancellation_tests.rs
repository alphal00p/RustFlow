//! Near-total cancellation with full-width operands, where the only thing
//! that keeps a ball an enclosure is the register-error term `(L + 1) T ulp`,
//! and wide radii, where it is the second-order term of the Horner step.
//! Each test fails when its term is dropped from the bound.
use super::*;

fn zero(bits: u32) -> Mpfr {
    Mpfr::new(bits)
}

/// `-fl(x)` at `bits`, to nearest.
fn minus_rounded(bits: u32, x: &Rational) -> Mpfr {
    -Mpfr::with_val(bits, x)
}

/// A degree-one source `[a, b]` with `a = -fl(b c)`: its translation by `c`
/// has the constant `b c - fl(b c)`, about `2^-bits` of the product, so the
/// register's own truncation is the whole error of the stored center.
#[test]
fn shift_near_cancellation_is_enclosed() {
    let mut rng = Rng(0x6361_6e63_656c_0001);
    let mut cases = 0;
    for bits in widths() {
        for round in 0..400 {
            let e = [0i64, 1, -1, 37, -200, 3000, -3000][round % 7];
            let ce = [0i64, 1, -3, 90][round % 4];
            let real = round % 5 == 0;
            let br = float(&mut rng, bits, e);
            let bi = if real { zero(bits) } else { float(&mut rng, bits, e + (round % 3) as i64 - 1) };
            let cr = float(&mut rng, bits, ce);
            let ci = if real { zero(bits) } else { float(&mut rng, bits, ce + (round % 2) as i64) };
            let (xbr, xbi, xcr, xci) = (exact(&br), exact(&bi), exact(&cr), exact(&ci));
            let pr = Rational::from(&xbr * &xcr) - Rational::from(&xbi * &xci);
            let pi = Rational::from(&xbr * &xci) + Rational::from(&xbi * &xcr);
            // Sometimes cancel only one part, sometimes leave a few units.
            let ar = minus_rounded(bits, &pr);
            let ai = match round % 6 {
                1 => zero(bits),
                _ => minus_rounded(bits, &pi),
            };
            let input = vec![
                complex_ball(ar, zero(bits), ai, zero(bits)),
                complex_ball(br, zero(bits), bi, zero(bits)),
            ];
            let output = shift_balls(bits, &input, &cr, &ci).expect("fixed shift");
            check_enclosure(&input, &(xcr, xci), &output);
            cases += 1;
        }
    }
    println!("{cases} near-cancelling shifts enclosed");
}

fn stored<const L: usize>(re: &Mpfr, im: &Mpfr) -> Ball<L> {
    Ball {
        c: Complex::from_mpfr(re, im).unwrap(),
        r: [Mag::ZERO; 2],
    }
}

fn horner_cancellation<const L: usize, const A: usize>(rng: &mut Rng) {
    for round in 0..600 {
        let bits = 64 * L as u32 - (rng.below(64) as u32) * (round % 2) as u32;
        let e = [0i64, 5, -7, 2500, -2500][round % 5];
        let real = round % 4 == 0;
        let sr = float(rng, bits, e);
        let si = if real { zero(bits) } else { float(rng, bits, e + 1) };
        let zr = float(rng, bits, (round % 3) as i64);
        let zi = if real { zero(bits) } else { float(rng, bits, 0) };
        let (xsr, xsi, xzr, xzi) = (exact(&sr), exact(&si), exact(&zr), exact(&zi));
        let pr = Rational::from(&xsr * &xzr) - Rational::from(&xsi * &xzi);
        let pi = Rational::from(&xsr * &xzi) + Rational::from(&xsi * &xzr);
        let ar = minus_rounded(bits, &pr);
        let ai = minus_rounded(bits, &pi);
        let a = [stored::<L>(&ar, &ai), stored::<L>(&sr, &si)];
        let z = stored::<L>(&zr, &zi);
        let out = horner::<L, A>(&a, &z, bits).expect("fixed horner");
        let want_re = pr + exact(&ar);
        let want_im = pi + exact(&ai);
        let (got_re, got_im) = (value(&out.c.re), value(&out.c.im));
        assert!(
            Rational::from(&want_re - &got_re).abs() <= mag(out.r[0]),
            "{L} limbs, {bits} bits, round {round}: re error {} > radius {}",
            Rational::from(&want_re - &got_re).abs().to_f64(),
            mag(out.r[0]).to_f64()
        );
        assert!(
            Rational::from(&want_im - &got_im).abs() <= mag(out.r[1]),
            "{L} limbs, {bits} bits, round {round}: im error {} > radius {}",
            Rational::from(&want_im - &got_im).abs().to_f64(),
            mag(out.r[1]).to_f64()
        );
    }
}

#[test]
fn horner_near_cancellation_is_enclosed() {
    let mut rng = Rng(0x6361_6e63_656c_0002);
    macro_rules! run {
        ($($l:literal => $a:literal),*) => {$( horner_cancellation::<$l, $a>(&mut rng); )*};
    }
    run!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
}

/// `a b - fl(a b) · 1`: the exact sum is a rounding error of the product, so
/// the bracket `[lower, upper]` of the one-norm is only as good as the
/// register error it charges.
fn sum_cancellation<const L: usize, const A: usize>(rng: &mut Rng) {
    let full = 64 * L as u32;
    let one = Mpfr::with_val(full, 1);
    for round in 0..600 {
        let e = [0i64, 9, -9, 2000, -2000][round % 5];
        let real = round % 4 == 0;
        let ar = float(rng, full, e);
        let ai = if real { zero(full) } else { float(rng, full, e - 1) };
        let br = float(rng, full, 1);
        let bi = if real { zero(full) } else { float(rng, full, 2) };
        let (xar, xai, xbr, xbi) = (exact(&ar), exact(&ai), exact(&br), exact(&bi));
        let pr = Rational::from(&xar * &xbr) - Rational::from(&xai * &xbi);
        let pi = Rational::from(&xar * &xbi) + Rational::from(&xai * &xbr);
        let cr = Mpfr::with_val(full, &pr);
        let ci = Mpfr::with_val(full, &pi);
        let (a, b) = (stored::<L>(&ar, &ai), stored::<L>(&br, &bi));
        let (c, unit) = (stored::<L>(&cr, &ci), stored::<L>(&one, &zero(full)));
        let mut sum = BallSum::<A>::default();
        // Either order, either overall sign.
        let flip = round % 2 == 1;
        if round % 3 == 0 {
            sum.add(&c.c, c.norms(), &unit.c, unit.norms(), !flip);
            sum.add(&a.c, a.norms(), &b.c, b.norms(), flip);
        } else {
            sum.add(&a.c, a.norms(), &b.c, b.norms(), flip);
            sum.add(&c.c, c.norms(), &unit.c, unit.norms(), !flip);
        }
        let norm = Rational::from(&pr - exact(&cr)).abs() + Rational::from(&pi - exact(&ci)).abs();
        let upper = mag(sum.upper::<L>());
        let lower = exact(&sum.lower::<L>(96).unwrap());
        assert!(
            norm <= upper,
            "{L} limbs, round {round}: |z| {} > upper {}",
            norm.to_f64(),
            upper.to_f64()
        );
        assert!(
            norm >= lower,
            "{L} limbs, round {round}: |z| {} < lower {}",
            norm.to_f64(),
            lower.to_f64()
        );
    }
}

#[test]
fn ball_sum_near_cancellation_is_bracketed() {
    let mut rng = Rng(0x6361_6e63_656c_0003);
    macro_rules! run {
        ($($l:literal => $a:literal),*) => {$( sum_cancellation::<$l, $a>(&mut rng); )*};
    }
    run!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
}

/// The shift is generic in the degree; production sources stop at 127
/// (`MAX_SOURCE_LEN`), this goes to 189 with radii and cancellation.
#[test]
fn shift_encloses_at_high_degree() {
    let mut rng = Rng(0x6361_6e63_656c_0004);
    for bits in [190u32, 448, 1024] {
        for (degree, real) in [(60usize, false), (189, false), (189, true)] {
            let input = source(&mut rng, bits, degree, 0, real);
            let cr = float(&mut rng, bits, -1);
            let ci = if real { zero(bits) } else { float(&mut rng, bits, -2) };
            let output = shift_balls(bits, &input, &cr, &ci).expect("fixed shift");
            check_enclosure(&input, &(exact(&cr), exact(&ci)), &output);
        }
    }
}

/// A radius whose exponent sits at an end of MPFR's default range, next to
/// centers inside the fixed guard: the shift declines, or keeps the huge
/// radius whole and lets the tiny one add next to nothing. Exact rationals at
/// these exponents take minutes, so the outputs are compared with the shift of
/// the same balls without the extreme radii, which is checked exactly; every
/// radius the shift returns is monotone in every input radius.
#[test]
fn huge_and_tiny_radii_do_not_wrap() {
    let mut rng = Rng(0x6361_6e63_656c_0005);
    let bits = 128;
    let mut input = source(&mut rng, bits, 6, 0, false);
    input[3].re.radius = Float::from_raw(zero(bits));
    input[5].im.radius = Float::from_raw(zero(bits));
    let cr = float(&mut rng, bits, 3);
    let ci = float(&mut rng, bits, 2);
    let plain = shift_balls(bits, &input, &cr, &ci).expect("fixed shift");
    check_enclosure(&input, &(exact(&cr), exact(&ci)), &plain);
    let radii = |balls: &[ComplexBall]| {
        balls
            .iter()
            .flat_map(|z| [z.re.radius.as_raw().clone(), z.im.radius.as_raw().clone()])
            .collect::<Vec<_>>()
    };
    let narrow = radii(&plain);
    for exponent in [rug::float::exp_max() - 2, rug::float::exp_min() + 200] {
        let radius = Mpfr::with_val(bits, 1) << exponent;
        let mut extreme = input.clone();
        extreme[3].re.radius = Float::from_raw(radius.clone());
        extreme[5].im.radius = Float::from_raw(radius.clone());
        let Some(output) = shift_balls(bits, &extreme, &cr, &ci) else {
            println!("declined at radius exponent {exponent}");
            continue;
        };
        let wide = radii(&output);
        for (k, (wide, narrow)) in wide.iter().zip(&narrow).enumerate() {
            assert!(wide >= narrow, "radius {k} at exponent {exponent}");
            if exponent < 0 {
                // A wrapped exponent would show far above the plain radius.
                let ceiling = if narrow.is_zero() {
                    Mpfr::with_val(bits, 1) << (exponent + 400)
                } else {
                    Mpfr::with_val(bits, narrow + &(Mpfr::with_val(bits, narrow) >> 40))
                };
                assert!(*wide <= ceiling, "radius {k} at exponent {exponent}");
            }
        }
        if exponent > 0 {
            // `t^3` and `t^5` carry the radius with coefficient one.
            assert!(*output[3].re.radius.as_raw() >= radius);
            assert!(*output[5].im.radius.as_raw() >= radius);
        }
    }
}

/// A ball whose radii are a sizeable fraction of its center (or larger), so
/// that the second-order term `δ ε` of the Horner step is visible.
fn wide_ball<const L: usize>(rng: &mut Rng, bits: u32, e: i64) -> (Ball<L>, [Rational; 4]) {
    let part = |rng: &mut Rng| {
        if rng.below(9) == 0 {
            return Real::<L>::ZERO;
        }
        let at = e + rng.signed(3);
        Real::<L>::from_mpfr(&float(rng, bits, at)).unwrap()
    };
    let c = Complex {
        re: part(rng),
        im: part(rng),
    };
    let mut r = [Mag::ZERO; 2];
    for slot in &mut r {
        *slot = match rng.below(4) {
            0 => Mag::ZERO,
            1 => random_mag(rng, 0).scale(e - 1 - rng.below(4) as i64),
            2 => random_mag(rng, 0).scale(e + 2),
            _ => random_mag(rng, 0).scale(e - 30),
        };
    }
    let exact = [value(&c.re), value(&c.im), mag(r[0]), mag(r[1])];
    (Ball { c, r }, exact)
}

fn horner_wide<const L: usize, const A: usize>(rng: &mut Rng) {
    for round in 0..300 {
        let bits = 64 * L as u32 - (rng.below(64) as u32) * (round % 2) as u32;
        let degree = 1 + rng.below(5) as usize;
        let e = [0i64, 3, -4, 900][round % 4];
        let (balls, exacts): (Vec<Ball<L>>, Vec<[Rational; 4]>) =
            (0..=degree).map(|_| wide_ball::<L>(rng, bits, e)).unzip();
        let (z, ez) = wide_ball::<L>(rng, bits, (round % 3) as i64 - 1);
        let out = horner::<L, A>(&balls, &z, bits).expect("fixed horner");
        let (cr, ci) = (value(&out.c.re), value(&out.c.im));
        for corner in 0..24 {
            let pick = |rng: &mut Rng| {
                if corner == 0 {
                    [0, 0]
                } else {
                    [rng.below(3) as i32 - 1, rng.below(3) as i32 - 1]
                }
            };
            let (zr, zi) = point(&ez, pick(rng));
            let (mut sr, mut si) = (Rational::new(), Rational::new());
            for ball in exacts.iter().rev() {
                let (xr, xi) = point(ball, pick(rng));
                let nr = Rational::from(&sr * &zr) - Rational::from(&si * &zi) + xr;
                let ni = Rational::from(&sr * &zi) + Rational::from(&si * &zr) + xi;
                (sr, si) = (nr, ni);
            }
            assert!(
                Rational::from(&sr - &cr).abs() <= mag(out.r[0])
                    && Rational::from(&si - &ci).abs() <= mag(out.r[1]),
                "{L} limbs, {bits} bits, round {round}, corner {corner}"
            );
        }
    }
}

#[test]
fn horner_with_wide_balls_encloses_every_corner() {
    let mut rng = Rng(0x6361_6e63_656c_0006);
    macro_rules! run {
        ($($l:literal => $a:literal),*) => {$( horner_wide::<$l, $a>(&mut rng); )*};
    }
    run!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
}
