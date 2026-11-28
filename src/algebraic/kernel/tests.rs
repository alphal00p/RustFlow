use super::*;
use crate::algebraic::SquareRoot;

fn atom(text: &str) -> Atom {
    Atom::parse(text, "canonical_kernel_tests", Default::default()).unwrap()
}
fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => unreachable!(),
    }
}

#[test]
fn series_helpers_match_closed_forms() {
    for bits in [0_u32, 200] {
        fn check<A: Arithmetic>(ar: A, tolerance: f64) {
            let r = |n: i64, d: i64| ar.rational(&Rational::from((n, d)), &Rational::zero());
            // sqrt(1 + x) = 1 + x/2 - x^2/8 + x^3/16 - 5 x^4/128
            let root = series_sqrt(ar, &[r(1, 1), r(1, 1)], &r(1, 1), 5);
            for (value, expected) in
                root.iter()
                    .zip([r(1, 1), r(1, 2), r(-1, 8), r(1, 16), r(-5, 128)])
            {
                assert!(ar.magnitude(&ar.sub(value, &expected)) < tolerance);
            }
            // d/dx log(1 + 2 x) = 2 - 4 x + 8 x^2 - 16 x^3
            let dlog = logarithmic_derivative(ar, &[r(1, 1), r(2, 1)], 4);
            for (value, expected) in dlog.iter().zip([r(2, 1), r(-4, 1), r(8, 1), r(-16, 1)]) {
                assert!(ar.magnitude(&ar.sub(value, &expected)) < tolerance);
            }
            // (1 + x) / (1 - x) = 1 + 2 x + 2 x^2 + ...
            let quotient = series_quotient(ar, &[r(1, 1), r(1, 1)], &[r(1, 1), r(-1, 1)], 4);
            for (value, expected) in quotient.iter().zip([r(1, 1), r(2, 1), r(2, 1), r(2, 1)]) {
                assert!(ar.magnitude(&ar.sub(value, &expected)) < tolerance);
            }
            let (value, derivative) = horner(ar, &[r(1, 1), r(2, 1), r(3, 1)], &r(1, 2));
            assert!(ar.magnitude(&ar.sub(&value, &r(11, 4))) < tolerance);
            assert!(ar.magnitude(&ar.sub(&derivative, &r(5, 1))) < tolerance);
            let a = [r(1, 1), r(2, 1), r(3, 1)];
            let b = [r(4, 1), r(5, 1), r(6, 1)];
            let shape = ar.shape(&a);
            assert!(
                ar.magnitude(&ar.sub(&ar.convolution(&a, shape, &b, 2, 0), &r(28, 1))) < tolerance
            );
            assert!(
                ar.magnitude(&ar.sub(&ar.convolution(&a, shape, &b, 2, 1), &r(22, 1))) < tolerance
            );
        }
        if bits == 0 {
            check(DoubleDouble, 1e-30);
        } else {
            check(Precision { bits }, 1e-55);
        }
    }
}

#[test]
fn double_double_square_root_follows_the_principal_convention() {
    let ar = DoubleDouble;
    let value = |re: f64, im: f64| DoubleComplex {
        re: DoubleFloat::from(re),
        im: DoubleFloat::from(im),
    };
    let root = ar.principal_sqrt(&value(-4.0, 0.0)).unwrap();
    assert_eq!((root.re.to_f64(), root.im.to_f64()), (0.0, 2.0));
    for (re, im) in [(3.0, 4.0), (-3.0, 4.0), (-3.0, -4.0), (3.0, -4.0)] {
        let root = ar.principal_sqrt(&value(re, im)).unwrap();
        assert!(root.re.to_f64() > 0.0);
        let square = ar.mul(&root, &root);
        assert!(ar.magnitude(&ar.sub(&square, &value(re, im))) < 1e-30);
    }
    assert!(ar.principal_sqrt(&value(0.0, 0.0)).is_err());
}

#[test]
fn double_double_dot_products_match_multiprecision_for_every_shape() {
    let p = Precision { bits: 400 };
    let ar = DoubleDouble;
    // Deterministic values with full 106-bit mantissas and mixed signs.
    let value = |seed: u64, zero: bool| {
        if zero {
            return DoubleFloat::from(0.0);
        }
        let x = (seed as f64 * 0.618_033_988_749_894_9).fract() - 0.5;
        DoubleFloat::from(x) / DoubleFloat::from(3.0) + DoubleFloat::from(x * 1e-17)
    };
    for (shape, real_zero, imaginary_zero) in [
        (Shape::Real, false, true),
        (Shape::Imaginary, true, false),
        (Shape::Complex, false, false),
    ] {
        let a = (0..37)
            .map(|i| DoubleComplex {
                re: value(3 * i + 1, real_zero),
                im: value(5 * i + 2, imaginary_zero),
            })
            .collect::<Vec<_>>();
        let b = (0..37)
            .map(|i| DoubleComplex {
                re: value(7 * i + 3, false),
                im: value(11 * i + 4, false),
            })
            .collect::<Vec<_>>();
        assert_eq!(ar.shape(&a), shape);
        let mut expected = Ring::zero(p);
        let mut scale = 0.0;
        for l in 0..a.len() {
            let x = ar.export(&a[l], 400);
            let y = ar.export(&b[a.len() - 1 - l], 400);
            expected = Ring::add(p, &expected, &Ring::mul(p, &x, &y));
            scale += ar.magnitude(&a[l]) * ar.magnitude(&b[a.len() - 1 - l]);
        }
        // Dispatched, portable and fused variants agree with MPFR.
        let k = a.len() - 1;
        let (matrix, shapes, solution) = ([a.as_slice()], [shape], [b.as_slice()]);
        let mut results = vec![
            ar.convolution(&a, shape, &b, k, 0),
            double_row_with::<false, _, _>(0..1, &[0], 0, &matrix, &shapes, &solution, k, 0),
        ];
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: guarded by the runtime detection above.
            results
                .push(unsafe { double_row_fma(0..1, &[0], 0, &matrix, &shapes, &solution, k, 0) });
        }
        for result in results {
            let error = p.norm(&p.sub(&ar.export(&result, 400), &expected)).to_f64();
            assert!(error <= 64.0 * ar.epsilon() * scale, "{shape:?}: {error:e}");
            assert!(error <= 1e-29 * scale, "{shape:?}: {error:e}");
        }
    }
}

#[test]
fn singular_points_of_a_line_are_decided_exactly_at_low_degree() {
    let kernel_of = |letter: &str| {
        CanonicalKernel::new(
            &CanonicalAlgebraicSystem::new(
                symbol("eps"),
                &[symbol("x"), symbol("y")],
                &[atom(letter)],
                &[vec![vec![Atom::one()]]],
                vec![],
            )
            .unwrap(),
        )
        .unwrap()
    };
    let line = |kernel: &CanonicalKernel, from: [(i64, i64); 2], to: [(i64, i64); 2]| {
        let start = from.map(Rational::from);
        let direction = [0, 1].map(|i| &Rational::from(to[i]) - &start[i]);
        kernel.singularities(&start, &direction, 20, &RunContext::default())
    };
    let has = |points: &Singularities, re: f64, im: f64| {
        points
            .points
            .iter()
            .any(|&(a, b)| (a - re).abs() < 1e-12 && (b - im).abs() < 1e-12)
    };
    // A circle of radius sqrt(2): real zeros of a quadratic.
    let circle = kernel_of("x^2 + y^2 - 2");
    let inside = line(&circle, [(1, 2), (1, 2)], [(3, 4), (1, 2)]).unwrap();
    // 1/2 + l/4 = +-sqrt(7)/2
    assert!(has(&inside, 2.0 * 7.0_f64.sqrt() - 2.0, 0.0));
    assert!(has(&inside, -2.0 * 7.0_f64.sqrt() - 2.0, 0.0));
    assert!((inside.radius(0.0) - (2.0 * 7.0_f64.sqrt() - 2.0)).abs() < 1e-12);
    // One zero between the ends: the end values change sign.
    assert!(matches!(
        line(&circle, [(1, 2), (1, 2)], [(2, 1), (1, 2)]),
        Err(Error::Unsupported(_))
    ));
    // Both zeros between the ends: equal signs, vertex inside.
    assert!(matches!(
        line(&circle, [(-2, 1), (1, 2)], [(2, 1), (1, 2)]),
        Err(Error::Unsupported(_))
    ));
    // Both zeros before the start.
    let outside = line(&circle, [(2, 1), (1, 2)], [(3, 1), (1, 2)]).unwrap();
    assert!(has(&outside, 7.0_f64.sqrt() / 2.0 - 2.0, 0.0));
    // A tangent line: an exact double zero on the segment.
    assert!(matches!(
        line(
            &kernel_of("x^2 - y + 1"),
            [(-1, 1), (1, 1)],
            [(1, 1), (1, 1)]
        ),
        Err(Error::Unsupported(_))
    ));
    // Complex conjugate zeros never obstruct a real segment.
    let complex = line(
        &kernel_of("x^2 + y^2 + 1"),
        [(0, 1), (0, 1)],
        [(1, 1), (0, 1)],
    )
    .unwrap();
    assert!(has(&complex, 0.0, 1.0) && has(&complex, 0.0, -1.0));
    // Linear factors are exact rational zeros.
    let linear = kernel_of("x");
    assert!(matches!(
        line(&linear, [(1, 1), (0, 1)], [(-1, 1), (0, 1)]),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        line(&linear, [(0, 1), (1, 1)], [(1, 1), (1, 1)]),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        line(&linear, [(1, 1), (1, 1)], [(0, 1), (1, 1)]),
        Err(Error::Unsupported(_))
    ));
    assert!(has(
        &line(&linear, [(1, 1), (0, 1)], [(2, 1), (0, 1)]).unwrap(),
        -1.0,
        0.0
    ));
    // Higher degrees use the checked numerical root finder.
    let cubic = kernel_of("x^3 - 2");
    assert!(matches!(
        line(&cubic, [(0, 1), (0, 1)], [(2, 1), (0, 1)]),
        Err(Error::Unsupported(_))
    ));
    let free = line(&cubic, [(0, 1), (0, 1)], [(1, 1), (0, 1)]).unwrap();
    assert!((free.radius(0.0) - 2.0_f64.cbrt()).abs() < 1e-12);
    // A path inside a singular surface is not a transport problem.
    assert!(matches!(
        line(&kernel_of("x - y"), [(1, 1), (1, 1)], [(2, 1), (2, 1)]),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn exact_data_keeps_letters_roots_and_singular_factors() {
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x"), symbol("y")],
        &[atom("x"), atom("(1+r)/(1-r)"), atom("x+y")],
        &[
            vec![vec![atom("1"), atom("0")], vec![atom("0"), atom("0")]],
            vec![vec![atom("0"), atom("0")], vec![atom("2"), atom("0")]],
            vec![vec![atom("0"), atom("0")], vec![atom("0"), atom("0")]],
        ],
        vec![SquareRoot {
            symbol: symbol("r"),
            radicand: atom("1+x*y"),
        }],
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    assert_eq!(kernel.dimension(), 2);
    // The letter with a zero matrix is not evaluated, but still restricts
    // the domain.
    assert_eq!(kernel.letter_count(), 2);
    assert_eq!(kernel.nonzero_entries(), 2);
    assert_eq!(kernel.patterns, vec![vec![], vec![(0, 1)]]);
    assert!(kernel.letters[1].denominator.is_some());
    // x, x + y, 1 + x y, and the norm x y of 1 +- r.
    assert!(kernel.singular_polynomials() >= 3);
}

#[test]
fn exact_restrictions_shift_and_scale_without_rounding() {
    let r = |n: i64, d: i64| Rational::from((n, d));
    // p(l) = 2 - 3 l + l^3 + i (1 + l^2) at center 1/2 in m = (l - 1/2) / (1/8):
    // p(1/2 + m/8) = 5/8 + i 5/4 + (-9/4 + i 1) m/8 + (3/2 + i) m^2/64 + m^3/512.
    let p = LinePolynomial(vec![
        (r(2, 1), r(1, 1)),
        (r(-3, 1), r(0, 1)),
        (r(0, 1), r(1, 1)),
        (r(1, 1), r(0, 1)),
    ]);
    let shifted = p.shifted(&r(1, 2), &r(1, 8), 4);
    let expected = [
        (r(5, 8), r(5, 4)),
        (r(-9, 32), r(1, 8)),
        (r(3, 128), r(1, 64)),
        (r(1, 512), r(0, 1)),
    ];
    assert_eq!(shifted, expected);
    assert_eq!(p.shifted(&r(1, 2), &r(1, 8), 2), expected[..2]);
    // A center close to a zero keeps the small value exactly: for
    // u = 1000 - x - y on x = 600, y = 399 + l, u(1 - 10^-12) = 10^-12.
    let u = LinePolynomial(vec![(r(1, 1), r(0, 1)), (r(-1, 1), r(0, 1))]);
    let tiny = r(1, 1_000_000_000_000);
    let near = u.shifted(&(&Rational::one() - &tiny), &r(1, 1), 1);
    assert_eq!(near[0], (tiny, r(0, 1)));
}

#[test]
fn conjugate_letter_parts_get_exact_norms_on_a_segment() {
    let r = |n: i64, d: i64| (Rational::from((n, d)), Rational::zero());
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x"), symbol("y")],
        &[
            atom("x - y*v"),
            atom("x + v + w"),
            atom("(1 + v*w)/(2 + v^3)"),
        ],
        &[
            vec![vec![atom("1")]],
            vec![vec![atom("1")]],
            vec![vec![atom("1")]],
        ],
        vec![
            SquareRoot {
                symbol: symbol("v"),
                radicand: atom("x"),
            },
            SquareRoot {
                symbol: symbol("w"),
                radicand: atom("x + y"),
            },
        ],
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    // The segment (x, y) = (1, 2) + l (1, -1).
    let gaussian = |values: &[(i64, i64)]| values.iter().map(|&(n, d)| r(n, d)).collect::<Vec<_>>();
    let powers = linear_powers(
        Exact,
        &gaussian(&[(1, 1), (2, 1)]),
        &gaussian(&[(1, 1), (-1, 1)]),
        &kernel.max_exponents,
        usize::MAX - 1,
    );
    let line = ExactLine::new(&kernel, powers);
    // x - y v: P = x, Q = -y, m = v, so N = x^2 - y^2 x on the segment:
    // (1 + l)^2 - (2 - l)^2 (1 + l) = -3 + 2 l + 4 l^2 - l^3.
    let LinePart::Conjugate {
        p,
        q,
        pattern,
        lines,
    } = &line.letters[0].0
    else {
        panic!("x - y v has the shape P + Q m");
    };
    let conjugate = line.conjugate(&kernel, p, q, *pattern, lines);
    assert_eq!(conjugate.p.0, [r(1, 1), r(1, 1)]);
    assert_eq!(conjugate.q.0, [r(-2, 1), r(1, 1)]);
    assert_eq!(conjugate.norm.0, [r(-3, 1), r(2, 1), r(4, 1), r(-1, 1)]);
    // Two root monomials, and a monomial with a repeated root, are
    // evaluated numerically; a product of distinct roots is conjugate.
    assert!(matches!(line.letters[1].0, LinePart::Numerical));
    assert!(matches!(line.letters[2].0, LinePart::Conjugate { .. }));
    assert!(matches!(line.letters[2].1, Some(LinePart::Numerical)));
    let LinePart::Conjugate {
        p,
        q,
        pattern,
        lines,
    } = &line.letters[2].0
    else {
        unreachable!()
    };
    // 1 + v w: N = 1 - x (x + y) = 1 - (1 + l) 3 = -2 - 3 l.
    let conjugate = line.conjugate(&kernel, p, q, *pattern, lines);
    assert_eq!(conjugate.norm.0, [r(-2, 1), r(-3, 1)]);
    // Exact arithmetic on restrictions, with trailing zeros removed.
    let a = LinePolynomial(vec![r(1, 2), r(0, 1), (Rational::zero(), Rational::one())]);
    let b = LinePolynomial(vec![r(2, 1), r(-1, 1)]);
    assert_eq!(
        a.product(&b).0,
        [
            r(1, 1),
            r(-1, 2),
            (Rational::zero(), Rational::from(2)),
            (Rational::zero(), Rational::from(-1))
        ]
    );
    assert_eq!(a.difference(&a).0, [r(0, 1)]);
}

#[test]
fn error_account_maxima_keep_nan() {
    assert!(nan_max(f64::NAN, 1.0).is_nan());
    assert!(nan_max(1.0, f64::NAN).is_nan());
    assert_eq!(nan_max(1.0, 2.0), 2.0);
    assert_eq!(nan_max(3.0, f64::INFINITY), f64::INFINITY);
    // The standard maximum drops a NaN, which the accounts must not.
    assert_eq!(f64::NAN.max(1.0), 1.0);
}

#[test]
fn step_rounding_keeps_short_exact_centers() {
    let step = round_step(0.123456789123456789);
    assert!(step <= 0.123456789123456789 && step > 0.1234567);
    let exact = exact_f64(step).unwrap();
    assert!(exact.denominator() <= Integer::from(1_u64 << 27));
    assert_eq!(dyson(2.0, 3), 5.0);
}
