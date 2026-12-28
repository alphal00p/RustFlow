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
            assert!(error <= ar.rounding(64.0 * scale), "{shape:?}: {error:e}");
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
        kernel.singularities(&start, &direction, &RunContext::default())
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
    assert!((inside.radius(&Rational::zero()) - (2.0 * 7.0_f64.sqrt() - 2.0)).abs() < 1e-12);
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
    assert!((free.radius(&Rational::zero()) - 2.0_f64.cbrt()).abs() < 1e-12);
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
        ..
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
    assert!(matches!(line.letters[1].0, LinePart::Numerical(_)));
    assert!(matches!(line.letters[2].0, LinePart::Conjugate { .. }));
    assert!(matches!(line.letters[2].1, Some(LinePart::Numerical(_))));
    let LinePart::Conjugate {
        p,
        q,
        pattern,
        lines,
        ..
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
fn letter_parts_take_their_shapes_from_their_restricted_factors() {
    // The review of PR #37: what a letter part with registered roots must
    // expand for its tail is decided on each segment from the degrees of its
    // restricted factors (`PartShape`).
    let r = |n: i64, d: i64| (Rational::from((n, d)), Rational::zero());
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x"), symbol("z")],
        &[
            atom("5 + (1 + x)*a"),
            atom("1 + (21 - 20*x)*b^200/2^111"),
            atom("1 + (c - 1)^2"),
            atom("2 + (1 + z^64)*b"),
            atom("1 + (1 - x)*b^241"),
        ],
        &vec![vec![vec![atom("1")]]; 5],
        vec![
            SquareRoot {
                symbol: symbol("a"),
                radicand: atom("(5 + x)/(5 + x + z)"),
            },
            SquareRoot {
                symbol: symbol("b"),
                radicand: atom("1 + x/4"),
            },
            SquareRoot {
                symbol: symbol("c"),
                radicand: atom("1 + x^36*(2*x - 1)^2*(40*x - 41)/2^95"),
            },
        ],
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    let line = |start: [(i64, i64); 2], direction: [(i64, i64); 2]| {
        let gaussian = |values: [(i64, i64); 2]| values.map(|(n, d)| r(n, d)).to_vec();
        ExactLine::new(
            &kernel,
            linear_powers(
                Exact,
                &gaussian(start),
                &gaussian(direction),
                &kernel.max_exponents,
                usize::MAX - 1,
            ),
        )
    };
    // The segment z = 0, x = l.
    let along_x = line([(0, 1), (0, 1)], [(1, 1), (0, 1)]);
    // Astra's fourth finding: (5 + x)/(5 + x + z) is the constant one where
    // z = 0, which the lengths of its restrictions did not show; with it
    // 5 + (1 + x) a is a polynomial of degree one there.
    assert!(matches!(
        along_x.letters[0].0,
        LinePart::Numerical(PartShape::Polynomial(1))
    ));
    // The third finding: b^200 = (1 + x/4)^100 makes the second letter, kept
    // as 2^111 + (21 - 20 x) b^200 without its constant denominator, a
    // root-free polynomial of degree 101, restricted exactly.
    let LinePart::Exact(reduced) = &along_x.letters[1].0 else {
        panic!("an even power of a root with a polynomial radicand is reduced");
    };
    assert_eq!(reduced.0.len(), 102);
    let constant = &Rational::from(2).pow(111) + &Rational::from(21);
    assert_eq!(reduced.0[0], (constant, Rational::zero()));
    // The second finding: 1 + (c - 1)^2 = 2 + c^2 - 2 c vanishes to the
    // order 72 at zero; its norm bounds that by 2 deg(c^2) = 78.
    assert!(matches!(
        along_x.letters[2].0,
        LinePart::Numerical(PartShape::Algebraic(78))
    ));
    // The fifth finding (z^4096 there, z^64 here, whose restriction along
    // the second segment stays small): z does not move, so it adds nothing.
    assert!(matches!(
        along_x.letters[3].0,
        LinePart::Conjugate {
            shape: PartShape::Algebraic(1),
            ..
        }
    ));
    // An odd power: b^241 = (1 + x/4)^120 b, of weighted degree 121 + 1/2
    // with the factor 1 - x, so the bound is 2 (122 + 1/2) = 243.
    assert!(matches!(
        along_x.letters[4].0,
        LinePart::Numerical(PartShape::Algebraic(243))
    ));
    assert_eq!(along_x.tail_length, 243 + 6);
    // The segment x = 1/2, z = l/8: b is constant there, so the parts with b
    // are polynomials, and a varies with a rational radicand of degree
    // (0, 1): 5 + (3/2) a times (11/2 + l/8) clears to a polynomial in s with
    // s^2 = 11/2 (11/2 + l/8), of weighted degree one, and 2^1 = 2.
    let along_z = line([(1, 2), (0, 1)], [(0, 1), (1, 8)]);
    assert!(matches!(
        along_z.letters[0].0,
        LinePart::Numerical(PartShape::Algebraic(2))
    ));
    let LinePart::Exact(constant) = &along_z.letters[1].0 else {
        panic!("an even power of a constant root is reduced");
    };
    assert_eq!(constant.0.len(), 1);
    assert!(matches!(
        along_z.letters[3].0,
        LinePart::Conjugate {
            shape: PartShape::Polynomial(64),
            ..
        }
    ));
    assert!(matches!(
        along_z.letters[4].0,
        LinePart::Numerical(PartShape::Polynomial(0))
    ));
    // The bound counts the sign patterns of the root monomials, `2^rank` for
    // the rank over GF(2) of their parities: one pattern for `1 + x u v`
    // (`2 D = 2 * 2`), however many roots `m = u v` has, and two independent
    // ones for `1 + u + v` and `1 + u + v + u v` (`4 D`, `D = 1/2` and `1`).
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x")],
        &[
            atom("1 + x*u*v"),
            atom("1 + u + v"),
            atom("1 + u + v + u*v"),
        ],
        &vec![vec![vec![atom("1")]]; 3],
        vec![
            SquareRoot {
                symbol: symbol("u"),
                radicand: atom("1 + x"),
            },
            SquareRoot {
                symbol: symbol("v"),
                radicand: atom("2 + x"),
            },
        ],
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    let line = ExactLine::new(
        &kernel,
        linear_powers(
            Exact,
            &[r(0, 1)],
            &[r(1, 1)],
            &kernel.max_exponents,
            usize::MAX - 1,
        ),
    );
    assert!(matches!(
        line.letters[0].0,
        LinePart::Conjugate {
            shape: PartShape::Algebraic(4),
            ..
        }
    ));
    assert!(matches!(
        line.letters[1].0,
        LinePart::Numerical(PartShape::Algebraic(2))
    ));
    assert!(matches!(
        line.letters[2].0,
        LinePart::Numerical(PartShape::Algebraic(4))
    ));
}

#[test]
fn part_tails_bound_polynomial_letters_and_estimate_the_others() {
    // Review of PR #37 (Gemini, finding 7): the tails of the letters' series
    // beyond the order. L = 1 - m/2 has the logarithmic derivative
    // -(1/2) sum_k (m/2)^k, whose tail beyond four terms is at most
    // (1/2) (1/4)^4 / (1 - 1/4) = 1/384 on |m| <= 1/2, where its only zero
    // makes the ratio 1/4; the zero gives that bound exactly.
    let ar = DoubleDouble;
    let r = |n: i64, d: i64| ar.rational(&Rational::from((n, d)), &Rational::zero());
    let series = [r(1, 1), r(-1, 2)];
    let derivative = logarithmic_derivative(ar, &series, 4);
    let tail = polynomial_tail(ar, &series, &derivative, 4);
    assert_eq!(tail.polynomial_degree(), 1);
    let bound = tail
        .bound(4, 0.5, &span_powers(0.5, 5), 0.25)
        .unwrap()
        .value();
    let exact = 1.0 / 384.0;
    assert!(bound >= exact && bound <= 1.001 * exact, "{bound}");
    // A constant part has no tail.
    let constant = polynomial_tail(ar, &[r(3, 1)], &[], 4);
    assert_eq!(
        constant
            .bound(4, 0.5, &span_powers(0.5, 5), 0.25)
            .unwrap()
            .value(),
        0.0
    );
    // Any other part, from the moduli of its terms: terms falling like the
    // ratio give at least the sum beyond the order.
    let observed = |normalized: Vec<f64>, complete: bool| PartTail::Observed {
        scale: Wide::from(1.0),
        normalized,
        complete,
    };
    let powers = span_powers(1.0, 11);
    let falling = (0..20).map(|k| 0.25_f64.powi(k)).collect::<Vec<_>>();
    let estimate = observed(falling, true)
        .bound(10, 1.0, &powers, 0.25)
        .unwrap()
        .value();
    let sum = 0.25_f64.powi(10) * 4.0 / 3.0;
    assert!(estimate >= sum && estimate <= 4.0 * sum, "{estimate}");
    // Terms that still grow, or fall more slowly than 1/2, ask for a
    // shorter step instead of a geometric continuation (the cap at 0.9).
    let growing = (0..20).map(|k| 1.5_f64.powi(k)).collect::<Vec<_>>();
    assert!(
        observed(growing, true)
            .bound(10, 1.0, &powers, 0.25)
            .is_none()
    );
    let slow = (0..20).map(|k| 0.6_f64.powi(k)).collect::<Vec<_>>();
    assert!(observed(slow, true).bound(10, 1.0, &powers, 0.25).is_none());
    // A lacunary series whose block before the last three vanishes: the
    // decay comes from its last earlier term, here (10^-9)^(1/18), below one
    // half; a burst above that term grows.
    let mut lacunary = vec![0.0; 20];
    lacunary[0] = 1.0;
    lacunary[18] = 1e-9;
    assert!(
        observed(lacunary.clone(), true)
            .bound(10, 1.0, &powers, 0.25)
            .is_some()
    );
    lacunary[18] = 2.0;
    assert!(
        observed(lacunary, true)
            .bound(10, 1.0, &powers, 0.25)
            .is_none()
    );
    // An expansion that stopped short of the bound of the part's order of
    // vanishing and shows no term beyond the order tells a constant part
    // from one that is not constant there by nothing: no estimate.
    let mut leading = vec![0.0; 20];
    leading[0] = 1.0;
    assert!(
        observed(leading.clone(), false)
            .bound(10, 1.0, &powers, 0.25)
            .is_none()
    );
    assert!(
        observed(leading, true)
            .bound(10, 1.0, &powers, 0.25)
            .is_some()
    );
}

#[test]
fn wide_accounts_and_polynomial_tails_keep_exponents_beyond_the_binary64_range() {
    // Review of PR #37 (Gemini, findings 5 and 7; Astra's first finding): the
    // accounts that carry the tails and the constants.
    let tiny = Wide::from(1.0).scaled(-2000);
    let huge = Wide::from(1.0).scaled(1500);
    assert_eq!(tiny.product(huge).value(), 2.0_f64.powi(-500));
    assert_eq!(tiny.exponent(), Some(-2000));
    assert_eq!(Wide::ZERO.exponent(), None);
    assert_eq!(huge.value(), f64::INFINITY);
    assert_eq!(tiny.value(), f64::MIN_POSITIVE);
    assert_eq!(tiny.smaller(huge).exponent(), Some(-2000));
    assert_eq!(tiny.larger(huge).exponent(), Some(1500));
    assert_eq!(huge.ratio(huge.scaled(10)), 2.0_f64.powi(-10));
    // A constant beyond the binary64 range keeps its modulus (an infinite
    // one aborted the transport), one inside it is the binary64 modulus.
    let big = Rational::from(2).pow(1184);
    assert_eq!(wide_modulus(&big, &Rational::zero()).exponent(), Some(1184));
    assert_eq!(
        wide_modulus(&Rational::from(3), &Rational::from(4)).value(),
        5.0
    );
    let p = Precision { bits: 128 };
    let small = Ring::rational(p, &Rational::from(2).pow(2000).inv(), &Rational::zero());
    assert_eq!(
        Arithmetic::wide_magnitude(p, &small).exponent(),
        Some(-2000)
    );
    // In MPFR arithmetic the quotients of a nearly constant letter below the
    // binary64 range form its remainder scaled: 1 + 2^-1120 m^40 (m - 2) has
    // a tail of about 2^-1114 on |m| <= 1/2, which the underflow slack, about
    // 2^-1065, would replace.
    let mut series = vec![Ring::rational(p, &Rational::one(), &Rational::zero())];
    series.resize(42, Ring::zero(p));
    let coefficient = Rational::from(2).pow(1120).inv();
    series[40] = Ring::rational(p, &-(&coefficient * &Rational::from(2)), &Rational::zero());
    series[41] = Ring::rational(p, &coefficient, &Rational::zero());
    let derivative = logarithmic_derivative(p, &series, 8);
    let tail = polynomial_tail(p, &series, &derivative, 8);
    assert_eq!(tail.polynomial_degree(), 41);
    let bound = tail.bound(8, 0.5, &span_powers(0.5, 9), 0.125).unwrap();
    let exponent = bound.exponent().unwrap();
    assert!((-1200..-1100).contains(&exponent), "{exponent}");
}

#[test]
fn distances_to_singular_points_are_lower_bounds() {
    // Astra's first finding on the second round of PR #37: a linear zero
    // rounded to 256 bits, 1 + 9 2^-259, lay 24 2^-259 from the chart center
    // 1 - 2^-256 instead of 17 2^-259, and the bound of the tail of a
    // polynomial letter relies on that distance (23 times too small at the
    // step 2^-258 and order 8). Linear zeros are now exact, and the others
    // come with inclusion radii, computed again at a higher precision where
    // they are not small next to the distance of the zero from the segment.
    let zeros_of = |letter: &str| {
        CanonicalKernel::new(
            &CanonicalAlgebraicSystem::new(
                symbol("eps"),
                &[symbol("x")],
                &[atom(letter)],
                &[vec![vec![Atom::one()]]],
                vec![],
            )
            .unwrap(),
        )
        .unwrap()
        .singularities(
            &[Rational::zero()],
            &[Rational::one()],
            &RunContext::default(),
        )
        .unwrap()
    };
    let half_to = |k: u64| &Rational::one() / &Rational::from(2).pow(k);
    let below = |radius: f64, exact: f64, accuracy: f64| {
        radius <= exact && radius >= exact * (1.0 - accuracy)
    };
    let center = &Rational::one() - &half_to(256);
    // The linear zero: 17 2^-259 from the center.
    let radius = zeros_of("x - 1 - 9/2^259").radius(&center);
    assert!(
        below(radius, 17.0 * 2.0_f64.powi(-259), 1e-15),
        "{radius:e}"
    );
    // An irreducible cubic, (x - 1)(x^2 + 1) - 2^-255, whose real zero
    // 1 + 2^-256 - 2^-512 + ... rounds to 1 or 1 + 2^-255 at 256 bits:
    // 2^-255 - 2^-512 + ... from the center.
    let radius = zeros_of("(x - 1)*(x^2 + 1) - 1/2^255").radius(&center);
    assert!(below(radius, 2.0_f64.powi(-255), 1e-9), "{radius:e}");
    // The complex zeros a +- i b with a = 1 - 22 2^-262 and b = 2^-266 of
    // the letter of Astra's transport, (x - a + i b)/(x - a - i b), and of
    // the real quadratic (x - a)^2 + b^2, whose zeros at 256 bits are 1 +- i b:
    // b from a, exactly for the linear zero, and for the quadratic ones less
    // an inclusion radius below 2^-30 of their distance from the segment.
    let a = &Rational::one() - &(&Rational::from(22) * &half_to(262));
    let b = 2.0_f64.powi(-266);
    for (letter, accuracy) in [
        ("x - 1 + 22/2^262 + 𝑖/2^266", 1e-15),
        ("(x - 1 + 22/2^262)^2 + 1/2^532", 1e-9),
    ] {
        let radius = zeros_of(letter).radius(&a);
        assert!(below(radius, b, accuracy), "{letter}: {radius:e}");
    }
    // Far from the segment the binary64 distance stands, less the inclusion
    // radius.
    let radius = zeros_of("x^3 - 2").radius(&Rational::zero());
    assert!((radius - 2.0_f64.cbrt()).abs() <= 1e-14, "{radius:e}");
}

#[test]
fn letter_parts_leave_out_vanishing_groups_and_divide_their_radicands() {
    // Astra's fourth and fifth findings on the second round of PR #37. Along
    // z = 0, L = 2 + z x^512 a with a^2 = 1 + x/4 is the constant two: its
    // group with the root kept the degree 512 of x^512 and the bound 1025,
    // and the series of the constant showed no term to tell it from a part
    // that is not constant, so every step was refused. And the radicand
    // b^2 = ((8 + x)(1 + 2^-100 x + (x/4)^9) + z)/(8 + x) is the polynomial
    // 1 + 2^-100 x + (x/4)^9 there, which the test for a constant quotient
    // missed: L = b^2 took the estimated tail of an algebraic part.
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x"), symbol("z")],
        &[
            atom("2 + z*x^512*a"),
            atom("b^2"),
            atom("b"),
            atom("2 + (1 + z)*x^512*a"),
        ],
        &vec![vec![vec![atom("1")]]; 4],
        vec![
            SquareRoot {
                symbol: symbol("a"),
                radicand: atom("1 + x/4"),
            },
            SquareRoot {
                symbol: symbol("b"),
                radicand: atom("((8 + x)*(1 + x/2^100 + (x/4)^9) + z)/(8 + x)"),
            },
        ],
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    let r = |n: i64, d: i64| (Rational::from((n, d)), Rational::zero());
    let exact = ExactLine::new(
        &kernel,
        linear_powers(
            Exact,
            &[r(0, 1), r(0, 1)],
            &[r(1, 1), r(0, 1)],
            &kernel.max_exponents,
            usize::MAX - 1,
        ),
    );
    let LinePart::Exact(constant) = &exact.letters[0].0 else {
        panic!("the group with the root vanishes along z = 0");
    };
    assert_eq!(constant.0, vec![r(2, 1)]);
    let LinePart::Exact(square) = &exact.letters[1].0 else {
        panic!("the radicand of b is a polynomial along z = 0");
    };
    assert_eq!(square.0.len(), 10);
    let quotient = |k: usize| &square.0[k].0 / &square.0[0].0;
    assert_eq!(quotient(1), &Rational::one() / &Rational::from(2).pow(100));
    assert_eq!(quotient(9), &Rational::one() / &Rational::from(4).pow(9));
    assert!((2..9).all(|k| Exact.is_zero(&square.0[k])));
    // b itself: s = b with s^2 of degree nine and the rank one, so
    // 2^1 9/2 = 9.
    assert!(matches!(
        exact.letters[2].0,
        LinePart::Numerical(PartShape::Algebraic(9))
    ));
    // Where the factor of the root does not vanish, its degree counts:
    // (1 + z) x^512 a = x^512 a along z = 0, of weighted degree 512 + 1/2,
    // and 2 (512 + 1/2) = 1025 for P + Q m.
    assert!(matches!(
        exact.letters[3].0,
        LinePart::Conjugate {
            shape: PartShape::Algebraic(1025),
            ..
        }
    ));
}

#[test]
fn polynomial_letters_beyond_the_expansion_cap_are_bounded_by_their_zeros() {
    // Astra's second finding on the second round of PR #37: with r^2 = 1024 y
    // on the principal sheet and y = 1/1024, L = 1 + r (y^230 x^9 + y^206
    // x^1025) is 1 + 2^-2300 x^9 + 2^-2060 x^1025 along x. Its degree beyond
    // MAX_TAIL_LENGTH made it an algebraic part with an incomplete expansion,
    // whose estimate from the term of degree nine was 5.1e-72 units of
    // 2^-2060 at order 8 on a unit step from x = 0, against more than 1024 at
    // x = 1. Its tail now comes from its degree and the distance of its
    // zeros, at least four away (2^-2300 4^9 + 2^-2060 4^1025 < 1), and it is
    // expanded to the order only.
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x"), symbol("y")],
        &[atom("1 + r*(y^230*x^9 + y^206*x^1025)")],
        &[vec![vec![atom("1")]]],
        vec![SquareRoot {
            symbol: symbol("r"),
            radicand: atom("1024*y"),
        }],
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    let y = Rational::from((1, 1024));
    let gaussian = |values: [&Rational; 2]| {
        values
            .map(|value| (value.clone(), Rational::zero()))
            .to_vec()
    };
    let exact = ExactLine::new(
        &kernel,
        linear_powers(
            Exact,
            &gaussian([&Rational::zero(), &y]),
            &gaussian([&Rational::one(), &Rational::zero()]),
            &kernel.max_exponents,
            usize::MAX - 1,
        ),
    );
    let shape = match &exact.letters[0].0 {
        LinePart::Conjugate { shape, .. } | LinePart::Numerical(shape) => *shape,
        LinePart::Exact(_) => panic!("a letter part with a constant root"),
    };
    assert_eq!(shape, PartShape::Polynomial(1025));
    assert_eq!((shape.expansion(), exact.tail_length), (0, 0));
    let p = Precision { bits: 3000 };
    let tables = Tables::new(p, &kernel);
    let number = |value: &Rational| Ring::rational(p, value, &Rational::zero());
    let connection = kernel
        .connection(
            p,
            &tables,
            &exact,
            &Rational::zero(),
            &Rational::one(),
            &[number(&Rational::zero()), number(&y)],
            &[number(&Rational::one()), number(&Rational::zero())],
            &[number(&Rational::one())],
            8,
            f64::INFINITY,
            true,
        )
        .unwrap();
    let [PartTail::Zeros(degree)] = connection.tails[0][..] else {
        panic!("the tail of a polynomial beyond the cap comes from its zeros");
    };
    assert_eq!(degree, 1025);
    // On the unit step, zeros at least four away give the ratio 1/4.
    let bound = connection.tails[0][0]
        .bound(8, 1.0, &span_powers(1.0, 9), 0.25)
        .unwrap()
        .value();
    let expected = 1025.0 * 0.25_f64.powi(9) / 0.75;
    assert!(bound >= expected && bound <= 1.001 * expected, "{bound:e}");
}

#[test]
fn observed_decay_compares_the_last_terms_with_significant_ones() {
    // Astra's third finding on the second round of PR #37: dlog(r) for
    // r^2 = 1 + 2^-100 x + (x/4)^9 falls by bursts nine apart, by 4^-9 each,
    // with terms far below them in between. Compared with those, the burst
    // at index 35 of the order-38 expansion grew by more than 2^400 over
    // three terms, and every halving was refused. The burst at index 26 is
    // now the last earlier significant term, and the decay over the nine
    // indices between them is 1/4.
    let observed = |normalized: Vec<f64>| PartTail::Observed {
        scale: Wide::from(1.0),
        normalized,
        complete: true,
    };
    let powers = span_powers(1.0, 39);
    let mut bursts = vec![1e-150; 38];
    for (k, burst) in [8, 17, 26, 35].into_iter().enumerate() {
        bursts[burst] = 0.25_f64.powi(9 * (k as i32 + 1));
    }
    let estimate = observed(bursts)
        .bound(38, 1.0, &powers, 0.25)
        .unwrap()
        .value();
    assert!(estimate > 0.0 && estimate < 1e-20, "{estimate:e}");
    // Last terms that rise from insignificant ones, with no significant one
    // before them, still grow.
    let rising = (0..38)
        .map(|k| if k < 35 { 1e-150 } else { 1e-20 })
        .collect::<Vec<_>>();
    assert!(observed(rising).bound(38, 1.0, &powers, 0.25).is_none());
    // A significant block before them keeps the comparison of the blocks.
    let slow = (0..38).map(|k| 0.6_f64.powi(k)).collect::<Vec<_>>();
    assert!(observed(slow).bound(38, 1.0, &powers, 0.25).is_none());
}

#[test]
fn observed_tails_scale_with_the_step_and_see_growth_in_their_last_terms() {
    // Gemini's third and fifth findings on the second round of PR #37.
    let observed = |normalized: Vec<f64>| PartTail::Observed {
        scale: Wide::from(1.0),
        normalized,
        complete: true,
    };
    // Terms falling like 0.6^k fall like 0.6 / 256 on a step of 2^-8, where
    // the powers of the step leave the binary64 range from the index 128 on:
    // raised to its floor, they stopped falling, and the observed decay was
    // 0.6 at every halving.
    let span = 2.0_f64.powi(-8);
    let falling = (0..140).map(|k| 0.6_f64.powi(k)).collect::<Vec<_>>();
    let estimate = observed(falling)
        .bound(38, span, &span_powers(span, 39), 0.25 * span)
        .unwrap()
        .value();
    let beyond = (38..140)
        .map(|k| 0.6_f64.powi(k) * span.powi(k))
        .sum::<f64>();
    assert!(
        estimate >= 0.999 * beyond && estimate <= 4.0 * beyond,
        "{estimate:e}"
    );
    // Growth that the largest terms of two blocks miss: a burst whose last
    // three terms vanish, a burst after a gap that still grows, and growth
    // after a decay within the last six terms.
    let order = |terms: &Vec<f64>| terms.len();
    for terms in [
        vec![1.0, 0.0, 0.0, 0.0, 0.0, 1e6, 0.0, 0.0, 0.0],
        vec![
            1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-10, 1e-9, 1e-8,
        ],
        vec![1.0, 1.0, 0.1, 0.01, 0.001, 0.01, 0.1],
    ] {
        let n = order(&terms);
        assert!(
            observed(terms.clone())
                .bound(n, 1.0, &span_powers(1.0, n + 1), 0.25)
                .is_none(),
            "{terms:?}"
        );
    }
    // Bursts twelve apart, each followed by a term 3e-15 times it (the
    // logarithm of r^2 = 1 + 2^-48 x + (x/6)^12 at the step 1/2, from the
    // second round of the review sweep): the last burst falls from the
    // previous one, not from the small term that follows it.
    let mut bursts = vec![1e-130; 38];
    for (burst, value) in [(11, 1e-12), (23, 1e-25), (35, 1e-38)] {
        bursts[burst] = value;
        bursts[burst + 1] = 3e-15 * value;
    }
    assert!(
        observed(bursts)
            .bound(38, 1.0, &span_powers(1.0, 39), 0.25)
            .is_some()
    );
    // A burst of a lacunary mode, every four terms and falling by 1/4 per
    // term, above the trough of a faster one falling by 1/8 (the logarithm
    // of (2 + x) r with r^2 = 1 + x^4 on a step of 1/4): it falls from the
    // previous burst, not from the trough before it.
    let two_modes = (0..38)
        .map(|k| {
            0.125_f64.powi(k) / 2.0
                + if k % 4 == 3 {
                    2.0 * 0.25_f64.powi(k)
                } else {
                    0.0
                }
        })
        .collect::<Vec<_>>();
    assert!(
        observed(two_modes)
            .bound(38, 1.0, &span_powers(1.0, 39), 0.25)
            .is_some()
    );
    // A rise over the last three terms that a term of the last six still
    // reaches, falling by one half per term: three modes falling at different
    // rates on consecutive terms, continued.
    assert!(
        observed(vec![
            1.0, 0.3, 0.1, 0.03, 1e-2, 1e-9, 1e-8, 1e-6, 2e-5, 1e-4
        ])
        .bound(10, 1.0, &span_powers(1.0, 11), 0.25)
        .is_some()
    );
    // The same blocks falling are continued.
    for terms in [
        vec![1.0, 0.0, 0.0, 0.0, 0.0, 1e-6, 0.0, 0.0, 0.0],
        vec![1.0, 0.5, 0.2, 0.1, 0.04, 0.02, 0.008],
        vec![1.0, 0.0, 0.1, 0.0, 0.01, 0.0, 0.001, 0.0, 0.0001],
    ] {
        let n = order(&terms);
        assert!(
            observed(terms.clone())
                .bound(n, 1.0, &span_powers(1.0, n + 1), 0.25)
                .is_some(),
            "{terms:?}"
        );
    }
}

#[test]
fn constant_moduli_keep_exponents_below_the_binary64_range() {
    // Gemini's sixth finding on the second round of PR #37: a constant of
    // 2^-1184 had the modulus 2^-1022.
    let tiny = Rational::from(2).pow(1184).inv();
    assert_eq!(
        wide_modulus(&tiny, &Rational::zero()).exponent(),
        Some(-1184)
    );
    assert_eq!(
        wide_modulus(&Rational::zero(), &Rational::zero()).value(),
        0.0
    );
    let smallest = Rational::try_from(f64::MIN_POSITIVE).unwrap();
    assert_eq!(
        wide_modulus(&smallest, &Rational::zero()).exponent(),
        Some(-1022)
    );
}

#[test]
fn radicands_keep_their_constant_content() {
    // Second review follow-up: a letter may lose a constant factor, which
    // its logarithmic derivative does not see; a radicand may not, since
    // the root of `c R` is `sqrt(c)` times the root of `R`.
    let r = |n: i64, d: i64| (Rational::from((n, d)), Rational::zero());
    let roots = [
        ("a", "x + 1/4"),
        ("b", "(2 - x)/(-2)"),
        ("c", "(x + 𝑖)/4"),
        ("d", "x/(1 + 𝑖)"),
        ("e", "x/(4*x + 4)"),
        ("f", "4*x + 1"),
    ];
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x")],
        &[
            atom("(1 + a)/9"),
            atom("1 + b"),
            atom("2 + d"),
            atom("2 + e"),
        ],
        &[
            vec![vec![atom("1")]],
            vec![vec![atom("1")]],
            vec![vec![atom("1")]],
            vec![vec![atom("1")]],
        ],
        roots
            .iter()
            .map(|(root, radicand)| SquareRoot {
                symbol: symbol(root),
                radicand: atom(radicand),
            })
            .collect(),
    )
    .unwrap();
    let kernel = CanonicalKernel::new(&system).unwrap();
    // A letter's integer constant denominator is not stored.
    assert!(kernel.letters[0].denominator.is_none());
    // The segment x = 1/2 + l.
    let powers = linear_powers(
        Exact,
        &[r(1, 2)],
        &[r(1, 1)],
        &kernel.max_exponents,
        usize::MAX - 1,
    );
    let line = ExactLine::new(&kernel, powers);
    let (zero, quarter) = (Rational::zero(), Rational::from((1, 4)));
    // x + 1/4 = 3/4 + l, not 4 x + 1.
    assert_eq!(line.radicands[0].0.0, [r(3, 4), r(1, 1)]);
    // (2 - x)/(-2) = -3/4 + l/2.
    assert_eq!(line.radicands[1].0.0, [r(-3, 4), r(1, 2)]);
    // (x + i)/4 = 1/8 + i/4 + l/4.
    assert_eq!(
        line.radicands[2].0.0,
        [(Rational::from((1, 8)), quarter.clone()), r(1, 4)]
    );
    // x/(1 + i) = (1 - i) x / 2 = (1 - i)/4 + (1 - i) l/2.
    assert_eq!(
        line.radicands[3].0.0,
        [
            (quarter.clone(), -quarter.clone()),
            (Rational::from((1, 2)), Rational::from((-1, 2)))
        ]
    );
    // A radicand with a constant content keeps no denominator; a polynomial
    // denominator is kept: x/(4 x + 4) is 1/12 at the start x = 1/2.
    for (index, (_, denominator)) in line.radicands.iter().enumerate() {
        assert_eq!(denominator.is_some(), index == 4, "radicand {index}");
    }
    let value = |line: &LinePolynomial| line.0[0].clone();
    let (numerator, denominator) = &line.radicands[4];
    let denominator = value(denominator.as_ref().unwrap());
    assert_eq!(denominator.1, zero);
    assert_eq!(
        &value(numerator).0 / &denominator.0,
        Rational::from((1, 12))
    );
    assert_eq!(line.radicands[5].0.0, [r(3, 1), r(4, 1)]);
    // The exact norm of 1 + a uses the radicand with its constant:
    // 1 - (x + 1/4) = 1/4 - l on this segment.
    let LinePart::Conjugate {
        p,
        q,
        pattern,
        lines,
        ..
    } = &line.letters[0].0
    else {
        panic!("1 + a has the shape P + Q m");
    };
    assert_eq!(
        line.conjugate(&kernel, p, q, *pattern, lines).norm.0,
        [r(1, 4), r(-1, 1)]
    );
    // So do the norms of roots with a Gaussian constant content; a root
    // whose radicand has a polynomial denominator is evaluated numerically.
    assert!(matches!(line.letters[1].0, LinePart::Conjugate { .. }));
    assert!(matches!(line.letters[2].0, LinePart::Conjugate { .. }));
    assert!(matches!(line.letters[3].0, LinePart::Numerical(_)));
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
    // Third review of PR #34, finding 2: the rounding unit was computed with
    // powi, which gives zero below 2^-1023, so every step below about 2^-1000
    // became NaN at run time. Every normal step keeps 24 significant bits
    // and stays normal; subnormal ones are returned unchanged, for the
    // callers to refuse. black_box keeps the compiler from evaluating the
    // calls exactly at compile time.
    use std::hint::black_box;
    for step in [
        f64::MIN_POSITIVE,
        1.5 * f64::MIN_POSITIVE,
        0.123456789123456789 * 2.0_f64.powi(-1010),
        1e-305,
        2.5e-304,
        0.999 * 2.0_f64.powi(-1000),
        2.0_f64.powi(-1000),
        0.123456789123456789,
    ] {
        let rounded = round_step(black_box(step));
        assert!(
            rounded.is_normal() && rounded <= step && rounded >= step * (1.0 - 2.0_f64.powi(-23)),
            "{step:e} -> {rounded:e}"
        );
        assert_eq!(
            rounded.to_bits() & ((1 << 29) - 1),
            0,
            "{step:e} -> {rounded:e}"
        );
    }
    for subnormal in [1e-310, 5e-324, 0.0] {
        assert_eq!(round_step(black_box(subnormal)), subnormal);
    }
}

/// `int_0^L max(f, g)` and the true second-order growth of the error of
/// `dY = eps A Y`, `A = [[0, a], [b, 0]]`, by the midpoint rule.
fn growth_of_two_rows(a: impl Fn(f64) -> f64, b: impl Fn(f64) -> f64, length: f64) -> (f64, f64) {
    let steps = 200_000;
    let h = length / steps as f64;
    let (mut ia, mut ib, mut iiab, mut iiba, mut imax) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for k in 0..steps {
        let x = (k as f64 + 0.5) * h;
        let (am, bm) = (a(x), b(x));
        iiab += am * (ib + bm * h / 2.0) * h;
        iiba += bm * (ia + am * h / 2.0) * h;
        imax += am.abs().max(bm.abs()) * h;
        ia += am * h;
        ib += bm * h;
    }
    let growth = (1.0 + ia.abs() + iiab.abs()).max(1.0 + ib.abs() + iiba.abs());
    (imax, growth)
}

/// `dY = eps (M1 dlog(1 - x) + M2 dlog(1 - x^2)) Y` with one nonzero entry
/// in each matrix, so that the two rows peak at different ends of [0, 1/4].
fn two_row_kernel() -> CanonicalKernel {
    let zero = Atom::new();
    CanonicalKernel::new(
        &CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &[atom("1 - x"), atom("1 - x^2")],
            &[
                vec![
                    vec![zero.clone(), zero.clone()],
                    vec![atom("-35"), zero.clone()],
                ],
                vec![vec![zero.clone(), atom("-155")], vec![zero.clone(), zero]],
            ],
            vec![],
        )
        .unwrap(),
    )
    .unwrap()
}

#[test]
fn the_weighted_norm_bounds_the_integral_of_the_row_maximum() {
    // Review of PR #34, finding 1: a maximum over rows of integrals is below
    // the integral of the maximum when the rows peak in different parts of a
    // step, and the Dyson bound built from it underestimates the growth.
    let kernel = two_row_kernel();
    // Row 0 holds 310 x / (1 - x^2) = 310 (x + x^3 + ...), row 1
    // 35 / (1 - x) = 35 (1 + x + ...); one chart of length 1/4 at x = 0.
    let order = 40;
    let row0 = (0..order)
        .map(|l| if l % 2 == 1 { 310.0 } else { 0.0 })
        .collect::<Vec<f64>>();
    let row1 = vec![35.0; order];
    // Entry order follows the rows.
    assert_eq!(kernel.entries.len(), 2);
    assert_eq!(kernel.entries[0].column, 1);
    let moduli = vec![row0, row1];
    let count = 3;
    let weights = vec![1.0; 2 * count];
    let powers = span_powers(0.25, order);
    let exact = EntryRounding::Plain(vec![0.0; 2]);
    let (integrals, norm) = connection_bounds(
        &kernel, count, &weights, &moduli, &exact, 0.25, &powers, 0.25,
    );
    let (integral_of_maximum, growth) =
        growth_of_two_rows(|x| 310.0 * x / (1.0 - x * x), |x| 35.0 / (1.0 - x), 0.25);
    // Each entry integral bounds its own exact value.
    assert!(integrals[0] >= 155.0 * (16.0_f64 / 15.0).ln());
    assert!(integrals[1] >= 35.0 * (4.0_f64 / 3.0).ln());
    let maximum_of_integrals = integrals[0].max(integrals[1]);
    assert!(
        dyson(maximum_of_integrals, count) < growth,
        "the counterexample needs the old bound below the true growth"
    );
    assert!(norm >= integral_of_maximum, "{norm} {integral_of_maximum}");
    assert!(
        dyson(norm, count) >= growth,
        "{} {growth}",
        dyson(norm, count)
    );
    // Entries whose computed series are zero but whose rounding estimates
    // are not: both bounds consist of the estimates.
    let zeros = vec![vec![0.0; order]; 2];
    let errors = EntryRounding::Plain(vec![0.5, 2.0]);
    let (errors_only, norm_only) = connection_bounds(
        &kernel, count, &weights, &zeros, &errors, 0.25, &powers, 0.25,
    );
    assert_eq!(errors_only, [0.125, 0.5]);
    assert_eq!(norm_only, 0.5);
    // Four sub-intervals stay within 15 % of the integral of the maximum.
    assert!(
        norm <= 1.15 * integral_of_maximum,
        "{norm} {integral_of_maximum}"
    );
}

#[test]
fn geometric_tails_survive_vanishing_last_terms() {
    // Review of PR #34, finding 1: an even series has every other term zero,
    // so a tail estimated from the last term alone would vanish.
    let ratio = 0.5_f64;
    let terms = (0..8)
        .map(|l| if l % 2 == 0 { ratio.powi(l) } else { 0.0 })
        .collect::<Vec<_>>();
    let exact = (8..200).step_by(2).map(|l| ratio.powi(l)).sum::<f64>();
    assert_eq!(terms[7], 0.0);
    let tail = geometric_tail(&terms, ratio);
    assert!(tail >= exact, "{tail} {exact}");
    assert!(geometric_tail(&[1.0, f64::NAN, 0.0], ratio).is_nan());
}

#[test]
fn zeros_beyond_the_end_keep_their_distance_to_the_end() {
    // Review of PR #34, finding 2: a zero at 1 + 2^-60 rounds to 1 in
    // binary64; measured from the rounded value, a chart center within 2^-53
    // of the end would sit on it.
    let kernel = CanonicalKernel::new(
        &CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &[atom("x - 1 - 1/1152921504606846976")],
            &[vec![vec![Atom::one()]]],
            vec![],
        )
        .unwrap(),
    )
    .unwrap();
    let zeros = kernel
        .singularities(
            &[Rational::zero()],
            &[Rational::one()],
            &RunContext::default(),
        )
        .unwrap();
    let delta = 2.0_f64.powi(-60);
    for exponent in [2_u64, 20, 58, 70, 100] {
        let gap = &Rational::one() / &Rational::from(2_i64).pow(exponent);
        let center = &Rational::one() - &gap;
        let expected = 2.0_f64.powi(-(exponent as i32)) + delta;
        let radius = zeros.radius(&center);
        // Binary64 distances are used down to 2^-30 and are accurate to
        // 1e-6 there; below, the multiprecision zero is used.
        assert!(
            (radius - expected).abs() <= 1e-6 * expected,
            "{exponent}: {radius:e} {expected:e}"
        );
        if exponent >= 58 {
            assert!(
                (radius - expected).abs() <= 1e-14 * expected,
                "{exponent}: {radius:e} {expected:e}"
            );
        }
    }
    assert!((zeros.radius(&Rational::zero()) - 1.0).abs() < 1e-15);
}

#[test]
fn quadratic_zeros_of_large_coefficients_stay_in_range() {
    // Review of PR #34, finding 2: the discriminant of these restrictions
    // exceeds the binary64 range.
    let zeros_of = |letter: &str| {
        CanonicalKernel::new(
            &CanonicalAlgebraicSystem::new(
                symbol("eps"),
                &[symbol("x")],
                &[atom(letter)],
                &[vec![vec![Atom::one()]]],
                vec![],
            )
            .unwrap(),
        )
        .unwrap()
        .singularities(
            &[Rational::zero()],
            &[Rational::one()],
            &RunContext::default(),
        )
        .unwrap()
    };
    // Complex zeros next to the segment, (1/2 +- i sqrt(3)/2) to O(10^-160).
    let complex = zeros_of("(10^160 + 1) x^2 - 10^160 x + 10^160 + 1");
    for sign in [1.0, -1.0] {
        assert!(complex.points.iter().any(|&(re, im)| {
            (re - 0.5).abs() < 1e-12 && (im - sign * 0.75_f64.sqrt()).abs() < 1e-12
        }));
    }
    assert!((complex.radius(&Rational::from((1, 2))) - 0.75_f64.sqrt()).abs() < 1e-12);
    // Real zeros near -10^-170 and -10^170: the small one is no zero at the
    // start.
    let real = zeros_of("x^2 + 10^170 x + 1");
    let radius = real.radius(&Rational::zero());
    assert!((radius - 1e-170).abs() < 1e-12 * 1e-170, "{radius:e}");
    assert!(
        real.points
            .iter()
            .any(|&(re, _)| (re + 1e170).abs() < 1e158)
    );
}

#[test]
fn near_real_complex_quadratic_zeros_come_from_the_exact_discriminant() {
    // Third review of PR #34, finding 3: the discriminant of these real
    // quadratics, recomputed at 256 bits from rounded coefficients, cancelled
    // to zero and gave a double real zero on the segment.
    let zeros_of = |letter: &str| {
        CanonicalKernel::new(
            &CanonicalAlgebraicSystem::new(
                symbol("eps"),
                &[symbol("x")],
                &[atom(letter)],
                &[vec![vec![Atom::one()]]],
                vec![],
            )
            .unwrap(),
        )
        .unwrap()
        .singularities(
            &[Rational::zero()],
            &[Rational::one()],
            &RunContext::default(),
        )
        .unwrap()
    };
    let close = |radius: f64, expected: f64| (radius - expected).abs() <= 1e-12 * expected;
    // Zeros 1/2 +- 10^-40 i.
    let first = zeros_of("(2 x - 1)^2 + 4/10^80");
    let radius = first.radius(&Rational::from((1, 2)));
    assert!(close(radius, 1e-40), "{radius:e}");
    for sign in [1.0, -1.0] {
        assert!(
            first
                .points
                .iter()
                .any(|&(re, im)| (re - 0.5).abs() < 1e-15 && close(sign * im, 1e-40)),
            "{:?}",
            first.points
        );
    }
    // Zeros (1 +- 10^-39 i) / 3.
    let second = zeros_of("(3 x - 1)^2 + 1/10^78");
    let radius = second.radius(&Rational::from((1, 3)));
    assert!(close(radius, 1e-39 / 3.0), "{radius:e}");
    let radius = second.radius(&Rational::from((1, 2)));
    assert!(close(radius, 1.0 / 6.0), "{radius:e}");
}

#[test]
fn cubic_surfaces_are_decided_exactly_on_tangent_and_near_real_lines() {
    // Review of PR #34, finding 3.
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
        kernel.singularities(&start, &direction, &RunContext::default())
    };
    // The line y = 12 x - 16 touches y = x^3 at x = 2, beyond the segment
    // from x = -1 to x = 0: y - x^3 restricts to -(l - 3)^2 (l + 3), whose
    // double zero the numerical root finder alone cannot separate.
    let cubic = kernel_of("y - x^3");
    assert_eq!(cubic.singular_degrees(), [3]);
    let tangent = line(&cubic, [(-1, 1), (-28, 1)], [(0, 1), (-16, 1)]).unwrap();
    for zero in [3.0, -3.0] {
        assert!(
            tangent
                .points
                .iter()
                .any(|&(re, im)| (re - zero).abs() < 1e-12 && im.abs() < 1e-12)
        );
    }
    // The same surface crossed inside the segment.
    assert!(matches!(
        line(&cubic, [(-1, 1), (0, 1)], [(1, 1), (0, 1)]),
        Err(Error::Unsupported(_))
    ));
    // An irreducible cubic with complex zeros 1/2 +- 1.002e-30 i: no real
    // zero obstructs the segment, however close to it the zeros are. The
    // former numerical test, an imaginary part below 10^-(digits + 8),
    // refused it.
    let near = kernel_of("4*10^61 x^3 + 16*10^61 x^2 + (40 - 19*10^61) x + 5*10^61 + 201 + 0*y");
    assert_eq!(near.singular_degrees(), [3]);
    let admitted = line(&near, [(0, 1), (0, 1)], [(1, 1), (0, 1)]).unwrap();
    let radius = admitted.radius(&Rational::from((1, 2)));
    assert!((radius - 1.0022e-30).abs() < 1e-33, "{radius:e}");
    // A real zero inside: (x - 1/3)(x^2 + 1) + y is irreducible and has
    // its real zero at x = 1/3 on the line y = 0.
    let inside = kernel_of("3 x^3 - x^2 + 3 x - 1 + 3 y");
    assert!(matches!(
        line(&inside, [(0, 1), (0, 1)], [(1, 1), (0, 1)]),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn gaussian_constants_are_not_singular_polynomials() {
    // Review of PR #34, finding 11: the imaginary unit is a variable of the
    // factorization, so 1 + I is not a constant there.
    let kernel = CanonicalKernel::new(
        &CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x")],
            &[atom("(1 + 𝑖) (x - 2)")],
            &[vec![vec![Atom::one()]]],
            vec![],
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!(kernel.singular_degrees(), [1]);
}

#[test]
fn letter_rounding_counts_the_whole_derivative_series() {
    // Review of PR #34, finding 6: at a stationary point of a letter both its
    // first Taylor coefficient and the leading coefficient of its logarithmic
    // derivative vanish; the next coefficients carry the same rounding.
    let ar = DoubleDouble;
    let r = |n: i64| ar.rational(&Rational::from(n), &Rational::zero());
    // L = 2 - m^2 around m = 0, with terms of modulus 1000 cancelling to 2.
    let Logarithm {
        derivative, error, ..
    } = logarithm(ar, vec![r(2), r(0), r(-1)], 1000.0, 0.0, 2).unwrap();
    assert!(ar.magnitude(&derivative[0]) == 0.0);
    assert!((ar.magnitude(&derivative[1]) - 1.0).abs() < 1e-30);
    let error = error.value();
    let expected = ar.rounding(4.0 * (1000.0 / 2.0) * 1.0);
    assert!(error >= expected, "{error:e} {expected:e}");
}

#[test]
fn double_double_division_and_roots_keep_extreme_magnitudes() {
    // Review of PR #34, finding 7: squares of components beyond 1e154 or
    // below 1e-154 leave the binary64 range. (Double-double products split
    // their factors, which limits the arithmetic itself to about 1e300.)
    let ar = DoubleDouble;
    let p = Precision { bits: 200 };
    let pair = |re: f64, im: f64| DoubleComplex {
        re: DoubleFloat::from(re),
        im: DoubleFloat::from(im),
    };
    let reference = |z: &DoubleComplex| ar.export(z, 200);
    for scale in [1e200, 1e-200, 1e250, 1e-250, 1.0] {
        let a = pair(3.0 * scale, -4.0 * scale);
        let b = pair(1.0 * scale, 2.0 * scale);
        let quotient = ar.div(&a, &b);
        let expected = p.div(&reference(&a), &reference(&b));
        let difference = p.norm(&p.sub(&reference(&quotient), &expected)).to_f64();
        assert!(
            difference <= 1e-30 * p.norm(&expected).to_f64(),
            "{scale:e}"
        );
        for z in [a, b, pair(-scale, 1e-3 * scale)] {
            let root = ar.principal_sqrt(&z).unwrap();
            let expected = principal_sqrt(p, &reference(&z)).unwrap();
            let difference = p.norm(&p.sub(&reference(&root), &expected)).to_f64();
            assert!(
                difference <= 1e-30 * p.norm(&expected).to_f64(),
                "{scale:e}: {difference:e}"
            );
        }
    }
}

#[test]
fn accepted_estimates_pass_the_multiprecision_accuracy_test() {
    // Review of PR #34, finding 5: an estimate at the threshold must not be
    // accepted when its widened export fails CachedBoundary's test.
    let bits = 107;
    let p = Precision { bits };
    for digits in [8_u32, 16, 20, 30] {
        let tolerance = p.tolerance(digits);
        for scale in [1.0_f64, 3.7, 1e12] {
            for k in 0..200 {
                let total =
                    10.0_f64.powi(-(digits as i32)) * scale * (1.0 - k as f64 * f64::EPSILON);
                let worst = total * WIDENING / scale;
                if meets_digits(worst, digits) {
                    let error = Float::with_val(bits, total * WIDENING);
                    let modulus = p.real(1) * Float::with_val(bits, scale);
                    assert!(error <= tolerance.clone() * modulus, "{digits} {scale} {k}");
                }
            }
            // Exactly at the threshold the widened error exceeds it.
            assert!(!meets_digits(
                10.0_f64.powi(-(digits as i32)) * WIDENING,
                digits
            ));
        }
    }
}

#[test]
fn every_higgs_jet_root_letter_part_of_shape_p_plus_q_m_is_recognised() {
    // The documented counts: all 48 nonplanar letters with registered roots
    // and 8 of the 11 planar ones have their root parts of the shape P + Q m.
    use crate::gg_hg::{HiggsJetIntegralSystem, PluginFamilyKind};
    for (kind, with_roots, conjugate) in [
        (PluginFamilyKind::Planar, 11, 8),
        (PluginFamilyKind::Nonplanar, 48, 48),
    ] {
        let system = HiggsJetIntegralSystem::load(kind, "kernel_letter_shapes").unwrap();
        let kernel = CanonicalKernel::new(system.canonical_system()).unwrap();
        // Every Higgs+jet radicand is a polynomial with integer coefficients,
        // which the exact radicand conversion of the second review follow-up
        // stores as before.
        assert_eq!(
            kernel.radicands.len(),
            system.canonical_system().roots().len()
        );
        for radicand in &kernel.radicands {
            assert!(radicand.denominator.is_none(), "{kind:?}");
            assert!(
                radicand
                    .numerator
                    .groups
                    .iter()
                    .flat_map(|group| &group.terms)
                    .all(|term| term.re.is_integer() && term.im.is_zero()),
                "{kind:?}"
            );
        }
        // A generic line: on the diagonal, where every coordinate is the
        // same, some `Q` vanish and their parts are free of roots there.
        let start = (0..kernel.variables.len())
            .map(|k| Rational::from((k as i64 + 1, k as i64 + 3)))
            .collect::<Vec<_>>();
        let direction = (0..kernel.variables.len())
            .map(|k| Rational::from((1, 2 * k as i64 + 7)))
            .collect::<Vec<_>>();
        let gaussian = |values: &[Rational]| {
            values
                .iter()
                .map(|x| (x.clone(), Rational::zero()))
                .collect::<Vec<_>>()
        };
        let exact = ExactLine::new(
            &kernel,
            linear_powers(
                Exact,
                &gaussian(&start),
                &gaussian(&direction),
                &kernel.max_exponents,
                usize::MAX - 1,
            ),
        );
        let mut rooted = 0;
        let mut shaped = 0;
        for (numerator, denominator) in &exact.letters {
            let parts = std::iter::once(numerator).chain(denominator.as_ref());
            let parts = parts.collect::<Vec<_>>();
            if parts.iter().all(|part| matches!(part, LinePart::Exact(_))) {
                continue;
            }
            rooted += 1;
            if parts
                .iter()
                .all(|part| !matches!(part, LinePart::Numerical(_)))
            {
                shaped += 1;
            }
        }
        assert_eq!((rooted, shaped), (with_roots, conjugate), "{kind:?}");
    }
}

/// `value` as a 64-bit multiprecision number, exactly.
fn exact(value: f64) -> Float {
    Float::with_val(64, value)
}

/// `value * 2^exponent`, exactly.
fn exact_scaled(value: f64, exponent: i64) -> Float {
    let p = Precision { bits: 64 };
    exact(value) * p.powi(&p.i(2), exponent).re
}

#[test]
fn rounding_estimates_never_vanish_below_the_binary64_range() {
    // Fourth review of PR #34, finding 1: the rounding unit 2^(1 - bits) was
    // zero from 1024 bits on (powi) and is below the binary64 range from
    // 1076 bits on. Every estimate is now a magnitude times the unit by
    // exponent arithmetic: equal to the exact product where that is normal,
    // f64::MIN_POSITIVE where it is positive and smaller.
    let magnitudes = [
        0.0,
        f64::from_bits(1),
        1e-310,
        f64::MIN_POSITIVE,
        1e-300,
        1e-150,
        1.0 / 3.0,
        1e150,
        1e300,
        f64::MAX,
    ];
    let mut cases = vec![(DoubleDouble.rounding_exponent(), DoubleDouble.rounding(1.0))];
    for bits in [
        53, 106, 107, 500, 1000, 1023, 1024, 1025, 1074, 1075, 1076, 1100, 2000, 5000, 100_000,
    ] {
        let ar = Precision { bits };
        assert_eq!(ar.rounding_exponent(), 1 - i64::from(bits));
        cases.push((ar.rounding_exponent(), ar.rounding(1.0)));
        for magnitude in magnitudes {
            // black_box: with constant arguments the compiler may fold the
            // arithmetic exactly.
            let rounding = ar.rounding(std::hint::black_box(magnitude));
            let product = exact_scaled(magnitude, ar.rounding_exponent());
            if magnitude == 0.0 {
                assert_eq!(rounding, 0.0);
            } else if product >= exact(f64::MIN_POSITIVE) {
                assert!(exact(rounding) == product, "{bits} bits, {magnitude:e}");
            } else {
                assert_eq!(rounding, f64::MIN_POSITIVE, "{bits} bits, {magnitude:e}");
            }
        }
    }
    // The double-double unit is 2^-100.
    assert_eq!(cases[0], (-100, power_of_two(-100)));
    // NaN and infinity pass through for the callers to refuse.
    assert!(scaled_up(f64::NAN, -2000).is_nan());
    assert_eq!(scaled_up(f64::INFINITY, -2000), f64::INFINITY);
}

#[test]
fn binary64_accounts_stay_upper_bounds_below_the_normal_range() {
    // Fourth review of PR #34, finding 2: floors, conversions and quotients.
    let ten = |digits: u32| {
        let p = Precision { bits: 128 };
        p.powi(&p.i(10), -i64::from(digits)).re
    };
    // The relative floor 10^-digits: within a rounding unit of the exact
    // power up to 307 digits (see `decimal_floors_are_upper_bounds_after_the_
    // export_widening`), then the normal floor, which exceeds it; never zero,
    // also beyond i32::MAX digits.
    for digits in [0, 1, 16, 300, 307, 308, 309, 324, 400, 1 << 31, u32::MAX] {
        let floor = decimal_floor(std::hint::black_box(digits));
        assert!(floor >= f64::MIN_POSITIVE, "{digits}");
        if digits <= 307 {
            if digits <= 64 {
                assert_eq!(floor, 10.0_f64.powi(-(digits as i32)));
            }
            let ratio = (exact(floor) / ten(digits)).to_f64();
            assert!((ratio - 1.0).abs() < 1e-14, "{digits}: {ratio}");
        } else {
            assert_eq!(floor, f64::MIN_POSITIVE, "{digits}");
            if digits < 1000 {
                assert!(exact(floor) >= ten(digits), "{digits}");
            }
        }
    }
    // The absolute floor scale * 10^-digits keeps what a large scale lifts
    // into the binary64 range, within a few rounding units (rounded upward
    // beyond 307 digits).
    for scale in [1.0, 3.5, 1e100, 1e290, f64::MAX] {
        for digits in [16, 300, 307, 308, 325, 600, 700, 1000, u32::MAX] {
            let floor = scaled_decimal_floor(std::hint::black_box(scale), digits);
            let product = exact(scale) * ten(digits.min(1000));
            assert!(floor >= f64::MIN_POSITIVE, "{scale:e} {digits}");
            if product >= exact(f64::MIN_POSITIVE) {
                let ratio = (exact(floor) / product).to_f64();
                assert!((ratio - 1.0).abs() < 1e-14, "{scale:e} {digits}: {ratio}");
            } else {
                assert_eq!(floor, f64::MIN_POSITIVE, "{scale:e} {digits}");
            }
        }
    }
    // Positive multiprecision accounts below the binary64 range.
    let p = Precision { bits: 200 };
    let power = |k: i64| p.powi(&p.i(10), k).re;
    assert_eq!(account_f64(&power(-400)), f64::MIN_POSITIVE);
    assert_eq!(account_f64(&power(-320)), f64::MIN_POSITIVE);
    assert_eq!(account_f64(&power(-300)), 1e-300);
    assert_eq!(account_f64(&p.real(0)), 0.0);
    let negative = -power(-400);
    assert!(account_f64(&negative) <= 0.0 && negative.is_negative());
    // Products and quotients of positive accounts never vanish.
    assert_eq!(
        mul_up(std::hint::black_box(1e-200), 1e-200),
        f64::MIN_POSITIVE
    );
    assert_eq!(mul_up(0.0, 1e-200), 0.0);
    assert_eq!(mul_up(3.0, 0.5), 1.5);
    assert_eq!(
        div_up(std::hint::black_box(1e-35), 1e290),
        f64::MIN_POSITIVE
    );
    assert_eq!(div_up(0.0, 1e290), 0.0);
    assert_eq!(div_up(1.0, 4.0), 0.25);
    assert!(mul_up(f64::NAN, 1.0).is_nan() && div_up(f64::NAN, 1.0).is_nan());
    // Moduli: at least the binary64 floor for nonzero numbers, and a lower
    // bound of the modulus for divisors.
    let tiny = DoubleComplex {
        re: DoubleFloat::from(1e-310),
        im: DoubleFloat::from(0.0),
    };
    assert_eq!(DoubleDouble.magnitude(&tiny), f64::MIN_POSITIVE);
    assert_eq!(DoubleDouble.magnitude_bound(&tiny), f64::MIN_POSITIVE);
    assert_eq!(DoubleDouble.nearest_magnitude(&tiny), 1e-310);
    assert!(magnitude_below(DoubleDouble, &tiny) < 1e-310);
    let small = C::new(power(-400), p.real(0));
    assert_eq!(p.magnitude(&small), f64::MIN_POSITIVE);
    assert_eq!(p.nearest_magnitude(&small), 0.0);
    assert_eq!(magnitude_below(p, &small), 0.0);
    assert_eq!(
        modulus(&Rational::from((1, 3)), &Rational::zero()),
        1.0 / 3.0
    );
    let constant = Rational::from(1) / Rational::from(Integer::from(10).pow(400));
    assert_eq!(modulus(&constant, &Rational::zero()), f64::MIN_POSITIVE);
}

#[test]
fn wide_accounts_match_binary64_and_extend_its_exponent() {
    // Inside the normal range every operation is the binary64 operation.
    let values = [1.0 / 3.0, 7.25e-200, 3.0e150, 2.5e-30, 1.0e10, 6.02e23];
    for &a in &values {
        for &b in &values {
            for &c in &values {
                let wide = Wide::from(a).times(b).plus(Wide::from(c).over(b));
                let plain = a * b + c / b;
                if plain.is_normal() && (a * b).is_normal() && (c / b).is_normal() {
                    assert_eq!(wide.value(), plain, "{a:e} {b:e} {c:e}");
                    assert_eq!(wide.normal(), Some(plain));
                }
            }
        }
    }
    // Beyond it the exponent is kept: 3 2^-2000 10^300 is normal although
    // its first factor is not.
    let wide = Wide::from(3.0).scaled(-2000).times(1e300);
    assert!(wide.normal().is_some());
    let expected = exact_scaled(3.0, -2000) * exact(1e300);
    let ratio = (exact(wide.value()) / expected).to_f64();
    assert!((ratio - 1.0).abs() < 1e-15, "{ratio}");
    assert_eq!(Wide::from(3.0).scaled(-2000).normal(), None);
    // Below the range the value is the binary64 floor, above it infinite.
    assert_eq!(Wide::from(3.0).scaled(-2000).value(), f64::MIN_POSITIVE);
    assert_eq!(Wide::from(3.0).scaled(2000).value(), f64::INFINITY);
    // Sums keep the larger exponent; zero is neutral.
    let sum = Wide::from(1.0)
        .scaled(-2000)
        .plus(Wide::from(1.0).scaled(-1990))
        .plus(Wide::ZERO);
    let expected = exact_scaled(1.0, -2000) + exact_scaled(1.0, -1990);
    let back = sum.times(power_of_two(1000)).times(power_of_two(1000));
    assert!(
        exact(back.value()) == expected * exact(power_of_two(1000)) * exact(power_of_two(1000))
    );
    assert!(Wide::ZERO.plus(Wide::from(f64::NAN)).value().is_nan());
}

#[test]
fn letter_values_below_the_double_double_range_escalate() {
    // A letter value whose low part would be subnormal is not held to 106
    // bits by double-double arithmetic: the run is repeated in MPFR.
    let ar = DoubleDouble;
    let value = |x: f64| DoubleComplex {
        re: DoubleFloat::from(x),
        im: DoubleFloat::from(0.0),
    };
    let result = logarithm(ar, vec![value(1e-300), value(1e-301)], 1e-300, 0.0, 1);
    assert!(
        matches!(result, Err(Error::InsufficientPrecision { .. })),
        "{result:?}"
    );
    // In multiprecision arithmetic above 1075 bits the estimate is positive.
    let p = Precision { bits: 2000 };
    let r = |n: i64| p.rational(&Rational::from(n), &Rational::zero());
    let error = logarithm(p, vec![r(2), r(1), r(-1)], 1000.0, 0.0, 2)
        .unwrap()
        .error;
    let expected = Wide::from(1000.0 / 2.0)
        .times(4.0)
        .times(0.5)
        .scaled(p.rounding_exponent());
    assert!(error.value() > 0.0);
    assert!(
        exact(
            error
                .times(power_of_two(1000))
                .times(power_of_two(1000))
                .value()
        ) >= exact(
            expected
                .times(power_of_two(1000))
                .times(power_of_two(1000))
                .value()
        )
    );
}

/// The weights of the verifier's replication of the floor (fourth follow-up
/// of PR #34): fixed values, values near the ends of the binary64 range and
/// 200 pseudo-random ones from 1 to about 10^298.
fn floor_weights() -> Vec<f64> {
    let mut weights = vec![
        1.0,
        3.0,
        7.0 / 3.0,
        1e10,
        3.333_333_333_333_333_3e289,
        1e290,
        1e300,
        1.7e308,
        f64::MAX,
        std::f64::consts::PI * 1e200,
    ];
    let mut x = 1.234_567_890_123_456_7_f64;
    for k in 0..200 {
        x = (x * 1.618_033_988_749_895 + 0.1).fract() + 1.0;
        weights.push(x * 10.0_f64.powi(k * 3 / 2));
    }
    weights
}

#[test]
fn decimal_floors_are_upper_bounds_after_the_export_widening() {
    // Verification of the fourth follow-up of PR #34: beyond 307 digits the
    // absolute floor weight * 10^-digits was formed by round-to-nearest
    // decimal steps and fell up to 6.5e-16 relative below the exact floor,
    // which the export widening did not cover. It is now the exact product
    // rounded upward. Up to 307 digits the relative floor is within one unit
    // of the exact power (`powi` where it is that close, every count up to
    // 64 digits as before), and the exported floor, after the product with
    // the weight and the widening by four units, is never below the exact
    // one. Exact rational comparisons, digits 1 to 700.
    let ten = Rational::from(10);
    let unit = Rational::from((1, 1_i64 << 52));
    let mut power = Rational::one();
    let weights = floor_weights()
        .into_iter()
        .map(|weight| (weight, Rational::try_from(weight).unwrap()))
        .collect::<Vec<_>>();
    let mut replaced = Vec::new();
    for digits in 0..=700_u32 {
        if digits > 0 {
            power = &power / &ten;
        }
        let relative = decimal_floor(std::hint::black_box(digits));
        let relative_exact = Rational::try_from(relative).unwrap();
        if digits <= 307 {
            assert!(
                relative_exact >= &power * &(Rational::one() - unit.clone()),
                "{digits}"
            );
            let powi = 10.0_f64.powi(-std::hint::black_box(digits as i32));
            if relative != powi {
                assert!(relative_exact >= power, "{digits}");
                replaced.push(digits);
            }
        } else {
            assert_eq!(relative, f64::MIN_POSITIVE);
            assert!(relative_exact >= power, "{digits}");
        }
        for (weight, weight_exact) in &weights {
            if digits == 0 {
                continue;
            }
            let floor = scaled_decimal_floor(std::hint::black_box(*weight), digits);
            let exact = weight_exact * &power;
            if digits <= 307 {
                let exported = Rational::try_from(floor * WIDENING).unwrap();
                assert!(exported >= exact, "{weight:e}, {digits} digits");
            } else {
                let floor_exact = Rational::try_from(floor).unwrap();
                assert!(floor_exact >= exact, "{weight:e}, {digits} digits");
                // The smallest such binary64 number, or the normal floor.
                if floor > f64::MIN_POSITIVE {
                    let below = Rational::try_from(f64::from_bits(floor.to_bits() - 1)).unwrap();
                    assert!(below < exact, "{weight:e}, {digits} digits");
                }
            }
        }
    }
    // Every count up to 64 digits keeps the floor of earlier versions (196
    // of the 308 counts up to 307 change).
    assert!(replaced.iter().all(|&digits| digits > 64), "{replaced:?}");
    assert_eq!(replaced.len(), 196);
    // Beyond 616 digits and for every u32 the floor is the normal floor.
    for digits in [617, 1000, 1 << 31, u32::MAX] {
        assert_eq!(scaled_decimal_floor(f64::MAX, digits), f64::MIN_POSITIVE);
    }
}

#[test]
fn numbers_of_the_system_outside_the_double_double_domain_select_multiprecision() {
    // Verification of the fourth and fifth follow-ups of PR #34: a constant
    // or a coefficient of a letter part with roots outside the double-double
    // domain [2^-400, 2^400] is held without its relative precision, or a
    // product with it leaves the range where double-double numbers keep it.
    // Such kernels start every transport in MPFR arithmetic. Coefficients of
    // root-free letters are not imported: they are restricted exactly.
    let kernel = |constant: &str, letter: &str| {
        CanonicalKernel::new(
            &CanonicalAlgebraicSystem::new(
                symbol("eps"),
                &[symbol("x")],
                &[atom("x + 1"), atom(letter)],
                &[vec![vec![Atom::one()]], vec![vec![atom(constant)]]],
                vec![SquareRoot {
                    symbol: symbol("r"),
                    radicand: atom("x"),
                }],
            )
            .unwrap(),
        )
        .unwrap()
    };
    for (constant, double_double) in [
        ("-1/3", true),
        ("1/2^400", true),
        ("3/2^401", true),
        ("1/2^401", false),
        ("1/10^120", true),
        ("1/10^121", false),
        ("1/10^290", false),
        ("1/2^969", false),
        ("1/10^400", false),
        ("𝑖/2^400", true),
        ("(1 + 𝑖)/2^400", true),
        ("(1 + 𝑖)/2^401", false),
        ("2^400", true),
        ("2^401", false),
        ("10^120", true),
        ("10^121", false),
        ("10^300", false),
        ("10^310", false),
    ] {
        assert_eq!(
            kernel(constant, "x + 2").double_double_domain,
            double_double,
            "{constant}"
        );
    }
    for (letter, double_double) in [
        ("2^400*x + r", true),
        ("2^401*x + r", false),
        ("10^290*x^2 + r", false),
        ("10^300*x + r", false),
        ("x^2/10^300 + r", false),
        ("10^300*x + 1", true),
        ("x + 10^400", true),
    ] {
        assert_eq!(
            kernel("1", letter).double_double_domain,
            double_double,
            "{letter}"
        );
    }
}

#[test]
fn the_larger_of_two_wide_accounts_keeps_not_a_number() {
    let wide = |value: f64, exponent: i64| Wide::from(value).scaled(exponent);
    for (a, b, expected) in [
        (wide(1.0, 0), wide(1.5, 0), 1.5),
        (wide(1.0, 1), wide(1.5, 0), 2.0),
        (wide(1.0, -2000), wide(1.0, 3), 8.0),
        (Wide::ZERO, wide(1.0, -900), power_of_two(-900)),
        (Wide::ZERO, Wide::ZERO, 0.0),
        (wide(f64::INFINITY, 0), wide(1.0, 1000), f64::INFINITY),
    ] {
        assert_eq!(a.larger(b).value(), expected);
        assert_eq!(b.larger(a).value(), expected);
    }
    for other in [Wide::ZERO, wide(1.0, 5), wide(f64::INFINITY, 0)] {
        assert!(wide(f64::NAN, 0).larger(other).value().is_nan());
        assert!(other.larger(wide(f64::NAN, 0)).value().is_nan());
    }
}

#[test]
fn partial_products_are_tested_unless_they_vanish_by_truncation() {
    // 3 x y at x = y = 0 with direction (1, 1): [0, 3] after the factor x,
    // and zero to first order after y, which is no number outside the
    // domain; to second order it is 3. At y = 1 both partial products count,
    // and the first one that is refused ends the evaluation.
    let dd = DoubleDouble;
    let integer = |n: i64| dd.rational(&Rational::from(n), &Rational::zero());
    let terms = [(integer(3), [1_u16, 1])];
    let evaluate = |y: i64, order: usize, accept: &mut dyn FnMut(&[DoubleComplex]) -> bool| {
        let powers = linear_powers(
            dd,
            &[integer(0), integer(y)],
            &[integer(1), integer(1)],
            &[1, 1],
            order,
        );
        line_polynomial(
            dd,
            terms.iter().map(|(c, e)| (c, e.as_slice())),
            &powers,
            order,
            accept,
        )
        .map(|series| series.iter().map(|a| a.re.to_f64()).collect::<Vec<_>>())
    };
    for (y, order, expected, tested) in [
        (0, 1, vec![0.0, 0.0], 1),
        (0, 2, vec![0.0, 0.0, 3.0], 2),
        (1, 1, vec![0.0, 3.0], 2),
    ] {
        let mut count = 0;
        let series = evaluate(y, order, &mut |_| {
            count += 1;
            true
        });
        assert_eq!((series, count), (Some(expected), tested), "{y} {order}");
        assert_eq!(evaluate(y, order, &mut |_| false), None);
    }
}

#[test]
fn numbers_outside_the_double_double_domain_restart_in_multiprecision() {
    // Verification of the fourth and fifth follow-ups of PR #34 and their
    // audits: every number that a double-double run imports or forms where
    // the estimates rely on it is zero or lies in the domain [2^-400, 2^400],
    // or the run is repeated in MPFR arithmetic.
    let dd = DoubleDouble;
    let p = Precision { bits: 300 };
    let zero = Rational::zero();
    let tenth = |k: u64| Rational::one() / Rational::from(Integer::from(10).pow(k));
    let tens = |k: u64| Rational::from(Integer::from(10).pow(k));
    let insufficient =
        |error: Option<Error>| matches!(error, Some(Error::InsufficientPrecision { .. }));
    let value = |re: f64, im: f64| DoubleComplex {
        re: DoubleFloat::from(re),
        im: DoubleFloat::from(im),
    };
    // The bounds, for each component of a complex number (since the seventh
    // follow-up; before, for the sum of their moduli).
    assert_eq!(DOMAIN_LOW, power_of_two(-400));
    assert_eq!(DOMAIN_HIGH, power_of_two(400));
    for (re, im, inside) in [
        (DOMAIN_LOW, 0.0, true),
        (DOMAIN_LOW / 2.0, 0.0, false),
        (DOMAIN_LOW / 2.0, DOMAIN_LOW / 2.0, false),
        (0.0, -DOMAIN_HIGH, true),
        (DOMAIN_HIGH * 2.0, 0.0, false),
        (1e-300, 1.0, false),
        (f64::NAN, 1.0, false),
        (f64::INFINITY, 0.0, false),
    ] {
        assert_eq!(
            value_in_domain(dd, &value(re, im), false),
            inside,
            "{re:e} {im:e}"
        );
    }
    assert!(!value_in_domain(dd, &value(0.0, 0.0), false));
    assert!(value_in_domain(dd, &value(0.0, 0.0), true));
    assert!(value_in_domain(p, &p.zero(), false));
    assert!(scale_in_domain(
        dd,
        &[value(1.0, 0.0), value(1e-300, 0.0)],
        false
    ));
    assert!(!scale_in_domain(
        dd,
        &[value(1e-130, 0.0), value(1e-300, 0.0)],
        false
    ));
    assert!(!scale_in_domain(
        dd,
        &[value(1.0, 0.0), value(1e130, 0.0)],
        false
    ));
    assert!(scale_in_domain(dd, &[value(0.0, 0.0)], true));
    assert!(!scale_in_domain(dd, &[value(0.0, 0.0)], false));
    // A coefficient of the solution below the domain needs an error bound in
    // or above it; one above the domain is never admitted.
    for (modulus, bound, admitted) in [
        (1e-200, 1e-26, true),
        (0.0, DOMAIN_LOW, true),
        (0.5 * DOMAIN_LOW, DOMAIN_LOW, true),
        (0.5 * DOMAIN_LOW, 0.5 * DOMAIN_LOW, false),
        (1e-200, 0.0, false),
        (1e-200, f64::INFINITY, false),
        (1e-200, f64::NAN, false),
        (f64::NAN, 1.0, false),
        (2.0 * DOMAIN_HIGH, f64::MAX, false),
    ] {
        assert_eq!(
            below_its_error(modulus, bound),
            admitted,
            "{modulus:e} {bound:e}"
        );
    }
    // Imported series: a value outside the domain, held with or without its
    // precision; derivative coefficients all below it (a segment of length
    // 10^-300) or one beyond it; exact zeros and single small higher
    // coefficients are kept.
    let series = |values: &[Rational]| {
        values
            .iter()
            .map(|v| (v.clone(), zero.clone()))
            .collect::<Vec<_>>()
    };
    let one = Rational::one();
    for (values, refused) in [
        (vec![tenth(300), one.clone()], true),
        (vec![tenth(330), one.clone()], true),
        (vec![tenth(121), one.clone()], true),
        (vec![tenth(120), one.clone()], false),
        (vec![tens(121), one.clone()], true),
        (vec![tens(120), one.clone()], false),
        (vec![one.clone(), tenth(300), tenth(600)], true),
        (vec![one.clone(), tenth(121)], true),
        (vec![one.clone(), tens(121)], true),
        (vec![one.clone(), one.clone(), tenth(600)], false),
        (vec![zero.clone(), one.clone()], false),
        (vec![one.clone(), zero.clone()], false),
        (vec![tenth(120), tenth(120)], false),
    ] {
        let exact = series(&values);
        assert_eq!(
            insufficient(rounded_series(dd, &exact, 4, "a test series").err()),
            refused,
            "{values:?}"
        );
        assert!(rounded_series(p, &exact, 4, "a test series").is_ok());
    }
    // Letter values and their reciprocals: L = 10^299 + m and L = 10^-299 + m
    // leave the domain; L = 10^120 + 10^120 m keeps it, with a logarithmic
    // derivative of size one. The derivative 10^-300 of 1 + 10^-300 m, and
    // the logarithmic derivative 10^-240 of 10^120 + 10^-120 m, lie below
    // it.
    let number = |ar: DoubleDouble, x: &Rational| ar.rational(x, &zero);
    for (letter, refused) in [
        (vec![tens(299), one.clone()], true),
        (vec![tenth(299), one.clone()], true),
        (vec![tens(120), tens(120)], false),
        (vec![one.clone(), tenth(300)], true),
        (vec![tens(120), tenth(120)], true),
        (vec![one.clone(), zero.clone()], false),
    ] {
        let series = letter.iter().map(|x| number(dd, x)).collect::<Vec<_>>();
        assert_eq!(
            insufficient(logarithm(dd, series, 1.0, 0.0, 3).err()),
            refused,
            "{letter:?}"
        );
    }
    let large = tens(299);
    let multiprecision =
        logarithm(p, vec![p.rational(&large, &zero), p.one()], 1e299, 0.0, 3).unwrap();
    assert!(multiprecision.size > 0.0 && multiprecision.size < 1e-298);
    // A derivative that cancels, to a small number or to zero, carries the
    // rounding of its terms: four operations of 2^-104 in double-double and
    // of 2^(1 - bits) in MPFR arithmetic, over the value.
    for (slope, spread) in [(zero.clone(), 64.0), (tenth(30), 64.0), (one.clone(), 2.0)] {
        for (error, operation, rounding) in [
            (
                logarithm(
                    dd,
                    vec![number(dd, &tens(0)), number(dd, &slope)],
                    1.0,
                    spread,
                    3,
                ),
                -104,
                -100,
            ),
            (
                logarithm(p, vec![p.one(), p.rational(&slope, &zero)], 1.0, spread, 3).map(
                    |value| Logarithm {
                        derivative: Vec::new(),
                        error: value.error,
                        size: value.size,
                    },
                ),
                -299,
                -299,
            ),
        ]
        .map(|(value, operation, rounding)| (value.unwrap().error.value(), operation, rounding))
        {
            let expected = (4.0 * spread * power_of_two(operation))
                .max(4.0 * slope.to_f64() * power_of_two(rounding));
            assert_eq!(error, expected, "{slope} {spread}");
        }
    }
    // A letter value that cancels to zero in the working arithmetic: the
    // segment decision has excluded zeros of every letter, so more precision
    // resolves it.
    assert!(insufficient(
        logarithm(dd, vec![dd.zero(), dd.one()], 1.0, 0.0, 2).err()
    ));
    assert!(insufficient(
        logarithm(p, vec![p.zero(), p.one()], 1.0, 0.0, 2).err()
    ));
}

// ---------------------------------------------------------------------------
// Seventh review follow-up (PR #34)
// ---------------------------------------------------------------------------

#[test]
fn wide_zeros_and_infinities_keep_their_values() {
    // Fourth review, finding 3: a product or quotient with a zero factor
    // kept the exponents of its factors, and `normal` multiplied zero by
    // 2^exponent: zero times infinity beyond 2^1023, a NaN account. A sum
    // with an infinite account shifted it by 2^-1075: infinity times zero.
    let huge = Wide::from(3.0).scaled(1500);
    let tiny = Wide::from(3.0).scaled(-1500);
    for zero in [
        huge.times(0.0),
        tiny.times(0.0),
        Wide::from(0.0)
            .times(1e300)
            .times(1e300)
            .times(1e300)
            .times(1e300),
        Wide::from(0.0)
            .over(1e-300)
            .over(1e-300)
            .over(1e-300)
            .over(1e-300),
        Wide::from(0.0).scaled(5000),
        huge.times(0.0).scaled(-5000).over(1e-300),
    ] {
        assert_eq!(zero.value(), 0.0);
        assert_eq!(zero.normal(), Some(0.0));
        assert_eq!(zero.plus(tiny).value(), tiny.value());
        assert_eq!(tiny.plus(zero).normal(), None);
        assert_eq!(zero.plus(huge).value(), f64::INFINITY);
        assert_eq!(zero.larger(tiny).value(), tiny.value());
    }
    let infinite = Wide::from(f64::INFINITY);
    let nan = Wide::from(f64::NAN);
    for finite in [
        Wide::ZERO,
        Wide::from(1.0).scaled(2000),
        Wide::from(1.0).scaled(-2000),
        Wide::from(5.0),
    ] {
        assert_eq!(finite.plus(infinite).value(), f64::INFINITY);
        assert_eq!(infinite.plus(finite).value(), f64::INFINITY);
        assert!(finite.plus(nan).value().is_nan());
        assert!(nan.plus(finite).value().is_nan());
    }
    assert!(infinite.plus(nan).value().is_nan());
    assert!(nan.plus(infinite).value().is_nan());
    assert_eq!(infinite.plus(infinite).value(), f64::INFINITY);
    // An exact zero factor gives zero also for an infinite account, which
    // stands for a finite bound beyond binary64; NaN is kept.
    assert_eq!(infinite.over(3.0).times(0.0).value(), 0.0);
    assert_eq!(Wide::ZERO.times(f64::INFINITY).value(), 0.0);
    assert!(nan.times(0.0).value().is_nan());
    assert!(Wide::ZERO.times(f64::NAN).value().is_nan());
    // The letter estimate of a letter constant along the segment whose terms
    // exceed binary64: its scale is infinite, its derivative exactly zero.
    let p = Precision { bits: 300 };
    let constant = logarithm(p, vec![p.one(), p.zero(), p.zero()], f64::INFINITY, 0.0, 2)
        .unwrap()
        .error;
    assert_eq!((constant.value(), constant.normal()), (0.0, Some(0.0)));
    // Sizes of such terms: a zero size times an infinite one is zero.
    assert_eq!(size_product(f64::INFINITY, 0.0), 0.0);
    assert_eq!(size_product(0.0, f64::INFINITY), 0.0);
    assert_eq!(size_product(f64::INFINITY, 2.0), f64::INFINITY);
    assert!(size_product(f64::NAN, 0.0).is_nan());
    assert_eq!(size_product(1e-200, 1e-200), f64::MIN_POSITIVE);
    let term = Sizes {
        value: f64::INFINITY,
        rest: 0.0,
    };
    let constant = Sizes {
        value: 1.0,
        rest: 0.0,
    };
    assert_eq!(term.times(constant).rest, 0.0);
    // Entry estimates of zero letters stay plain zeros.
    let constants = vec![
        vec![(0_usize, (), Wide::from(1e300))],
        vec![(0, (), Wide::from(1e-300))],
    ];
    match entry_rounding(&constants, &[huge.times(0.0)]) {
        EntryRounding::Plain(errors) => assert_eq!(errors, vec![0.0, 0.0]),
        EntryRounding::Wide(_) => panic!("zero estimates are plain"),
    }
}

#[test]
fn geometric_tails_carry_terms_whose_powers_leave_the_binary64_range() {
    // Fourth review, finding 5: the carried term multiplied each of the last
    // six terms by a power of the ratio formed first, which vanishes below
    // 2^-1074 although its product with a large term is normal.
    let ratio = power_of_two(-220);
    let terms = [1e300, 0.0, 0.0, 0.0, 0.0, 0.0];
    // 1e300 2^-1100 2 ratio / (1 - ratio), exactly up to rounding.
    let carried = 1e300 * power_of_two(-1000) * power_of_two(-100);
    let expected = 2.0 * carried * ratio;
    let tail = geometric_tail(&terms, ratio);
    assert!(
        tail >= expected * (1.0 - 1e-15) && tail <= expected * (1.0 + 1e-15),
        "{tail:e} {expected:e}"
    );
}

#[test]
fn derivative_rounding_of_huge_spreads_keeps_its_exponent() {
    // Fourth review, finding 6: four times a spread above f64::MAX / 4
    // overflowed before the division by the value.
    let p = Precision { bits: 300 };
    let error = logarithm(p, vec![p.one(), p.one()], 1.0, f64::MAX, 2)
        .unwrap()
        .error;
    let expected = Wide::from(f64::MAX)
        .times(4.0)
        .scaled(p.operation_exponent());
    assert!(error.value().is_finite());
    assert_eq!(error.value(), expected.value());
}

#[test]
fn every_component_of_a_double_double_number_lies_in_the_domain() {
    // Fourth review, blocker: a complex number was measured by the sum of
    // the moduli of its components, so a component far below the domain,
    // or rounded to zero, passed next to a large one. The sign of an
    // imaginary part decides the principal square root on the negative real
    // axis; -1 - i/2^1080 rounds to -1 in double-double arithmetic.
    let dd = DoubleDouble;
    let value = |re: f64, im: f64| DoubleComplex {
        re: DoubleFloat::from(re),
        im: DoubleFloat::from(im),
    };
    for (re, im, inside) in [
        (1.0, 0.0, true),
        (0.0, -1.0, true),
        (1.0, DOMAIN_LOW, true),
        (1.0, 0.5 * DOMAIN_LOW, false),
        (1e-300, 1.0, false),
        (-1.0, -1e-320, false),
        (DOMAIN_HIGH, 2.0 * DOMAIN_HIGH, false),
        (DOMAIN_LOW / 2.0, DOMAIN_LOW / 2.0, false),
    ] {
        assert_eq!(
            value_in_domain(dd, &value(re, im), false),
            inside,
            "{re:e} {im:e}"
        );
    }
    // An exact component that is not zero must not round to zero or below
    // the domain.
    let tiny = Rational::one() / Rational::from(Integer::from(2).pow(1080));
    let one = Rational::one();
    let zero = Rational::zero();
    for (re, im, refused) in [
        (-one.clone(), -tiny.clone(), true),
        (tiny.clone(), one.clone(), true),
        (-one.clone(), zero.clone(), false),
        (zero.clone(), one.clone(), false),
    ] {
        let refusal = rounded_series(dd, &[(re.clone(), im.clone())], 2, "a test value").err();
        assert_eq!(
            matches!(refusal, Some(Error::InsufficientPrecision { .. })),
            refused,
            "{re} {im}"
        );
    }
}

#[test]
fn principal_roots_at_the_ends_take_their_sheets_from_the_exact_values() {
    // Fourth review, blocker: the principal square root jumps across the
    // negative real axis, so at the ends of the segment, where the root
    // sheets of a request and of a result are defined, it is taken from the
    // exact radicand: the rounded value gives its magnitude, the exact signs
    // its sheet. Each component that is not exactly zero must lie in the
    // double-double domain.
    let dd = DoubleDouble;
    let p = Precision { bits: 300 };
    let q = |n: i64, d: i64| Rational::from((n, d));
    let export = |root: &DoubleComplex| dd.export(root, 300);
    let close = |root: &C, (re, im): (f64, f64)| {
        (root.re.to_f64() - re).abs() <= 1e-15 && (root.im.to_f64() - im).abs() <= 1e-15
    };
    let seventh = (1.0_f64 / 7.0).sqrt();
    for (value, expected) in [
        ((q(4, 1), q(0, 1)), (2.0, 0.0)),
        ((q(-4, 1), q(0, 1)), (0.0, 2.0)),
        ((q(3, 1), q(-4, 1)), (2.0, -1.0)),
        ((q(-3, 1), q(4, 1)), (1.0, 2.0)),
        ((q(-3, 1), q(-4, 1)), (1.0, -2.0)),
        ((q(0, 1), q(-2, 1)), (1.0, -1.0)),
        ((q(-1, 7), q(0, 1)), (0.0, seventh)),
    ] {
        let root = exact_principal_sqrt(dd, &value, "a test value").unwrap();
        assert!(close(&export(&root), expected), "{value:?}");
        let root = exact_principal_sqrt(p, &value, "a test value").unwrap();
        assert!(close(&root, expected), "{value:?}");
    }
    // Next to the axis: -1 - i/2^b lies below it and -1 + i/2^b above it.
    // Double-double arithmetic holds the imaginary part down to 2^-400 and
    // restarts in MPFR below; MPFR keeps its sign at any size.
    for power in [100_u64, 400, 401, 1080, 5000] {
        let tiny = Rational::one() / Rational::from(Integer::from(2).pow(power));
        for sign in [-1_i64, 1] {
            let value = (q(-1, 1), &tiny * &q(sign, 1));
            let expected = (0.0, sign as f64);
            let root = exact_principal_sqrt(p, &value, "a test value").unwrap();
            assert!(close(&root, expected), "{power} {sign}: {root}");
            assert_eq!(root.im.is_negative(), sign < 0);
            match exact_principal_sqrt(dd, &value, "a test value") {
                Ok(root) => {
                    assert!(power <= 400, "{power}");
                    assert!(close(&export(&root), expected), "{power} {sign}");
                }
                Err(Error::InsufficientPrecision { .. }) => assert!(power > 400, "{power}"),
                Err(error) => panic!("{power} {sign}: {error:?}"),
            }
        }
    }
    // A branch point is refused in both arithmetics.
    for refusal in [
        exact_principal_sqrt(dd, &(q(0, 1), q(0, 1)), "a test value").err(),
        exact_principal_sqrt(p, &(q(0, 1), q(0, 1)), "a test value").err(),
    ] {
        assert!(matches!(refusal, Some(Error::Numerical(_))), "{refusal:?}");
    }
}

/// The binary64 zeros that select the steps of general connections against the
/// exact ones: distances from the segment agree to `DISTANCE_ACCURACY`.
#[test]
fn approximate_zeros_keep_their_distances_from_the_segment() {
    use super::singular::approximate_zeros;
    let rational = |n: i64, d: i64| Rational::from((n, d));
    // The product of (x - re)^2 + im^2, or of x - re.
    let product = |zeros: &[(Rational, Rational)], leading: &Rational| {
        let mut result = vec![leading.clone()];
        for (re, im) in zeros {
            let factor = if im.is_zero() {
                vec![-re.clone(), Rational::one()]
            } else {
                vec![
                    &(re * re) + &(im * im),
                    &Rational::from(-2) * re,
                    Rational::one(),
                ]
            };
            let mut next = vec![Rational::zero(); result.len() + factor.len() - 1];
            for (i, a) in result.iter().enumerate() {
                for (j, b) in factor.iter().enumerate() {
                    next[i + j] = &next[i + j] + &(a * b);
                }
            }
            result = next;
        }
        result
            .into_iter()
            .map(|c| (c, Rational::zero()))
            .collect::<Vec<_>>()
    };
    let check = |zeros: &[(Rational, Rational)], leading: Rational, expected: bool, what: &str| {
        let Some(found) = approximate_zeros(&product(zeros, &leading)) else {
            assert!(!expected, "{what}: not found");
            return;
        };
        let p = Precision { bits: 256 };
        let exact = zeros
            .iter()
            .flat_map(|(re, im)| [(re.clone(), im.clone()), (re.clone(), -im.clone())])
            .map(|(re, im)| Ring::rational(p, &re, &im))
            .collect::<Vec<_>>();
        let (found, radii): (Vec<_>, Vec<_>) = found
            .iter()
            .map(|((re, im), radius)| (Ring::rational(p, re, im), *radius))
            .unzip();
        for zero in &exact {
            let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
            let distance = (re - re.clamp(0.0, 1.0)).hypot(im);
            let distances = found
                .iter()
                .map(|other| p.norm(&Arithmetic::sub(p, zero, other)).to_f64())
                .collect::<Vec<_>>();
            let nearest = distances.iter().copied().fold(f64::INFINITY, f64::min);
            assert!(nearest <= 1e-6 * distance, "{what}: {re} {im} {nearest:e}");
            let mut included = distances.iter().zip(&radii);
            assert!(included.any(|(distance, radius)| distance <= radius));
        }
        for zero in &found {
            let nearest = exact
                .iter()
                .map(|other| p.norm(&Arithmetic::sub(p, zero, other)).to_f64())
                .fold(f64::INFINITY, f64::min);
            let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
            let distance = (re - re.clamp(0.0, 1.0)).hypot(im);
            assert!(nearest <= 1e-6 * distance, "{what}: {re} {im} {nearest:e}");
        }
    };
    let mut state = 0x0123_4567_89AB_CDEF_u64;
    let mut random = |size: i64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % (2 * size as u64 + 1)) as i64 - size
    };
    for case in 0..60 {
        let count = 2 + case % 6;
        let zeros = (0..count)
            .map(|_| {
                let re = rational(random(900), 37);
                let im = rational(random(700), 53);
                if im.is_zero() && re >= Rational::zero() && re <= Rational::one() {
                    (rational(7, 5), im)
                } else {
                    (re, im)
                }
            })
            .collect::<Vec<_>>();
        check(
            &zeros,
            rational(1 + random(50).abs(), 7),
            false,
            &format!("random {case}"),
        );
    }
    // A cluster far from the segment, and the scales of a two-loop system.
    let cluster = (0..5)
        .map(|k| (rational(-100_000_000 + k, 1), rational(k * k, 3)))
        .collect::<Vec<_>>();
    check(&cluster, rational(3, 1), true, "cluster");
    // Zeros of very different size, and repeated ones.
    let spread = [1, 40, 1_000, 1_000_000]
        .map(|k| (rational(-k, 1), rational(k, 7)))
        .to_vec();
    check(&spread, rational(1, 1), false, "spread");
    let repeated = vec![
        (rational(3, 1), Rational::zero()),
        (rational(3, 1), Rational::zero()),
        (rational(-2, 1), rational(1, 1)),
        (rational(-2, 1), rational(1, 1)),
        (rational(9, 2), Rational::zero()),
    ];
    check(&repeated, rational(5, 3), true, "repeated");
    let power = vec![(rational(17, 5), Rational::zero()); 6];
    check(&power, rational(1, 9), true, "power");
    // A pair that binary64 cannot keep apart from the segment is left to the
    // refined zeros.
    let near = vec![
        (rational(1, 2), rational(1, 1_000_000_000_000)),
        (rational(-5, 1), Rational::zero()),
    ];
    check(&near, rational(1, 1), false, "near");
}

#[cfg(feature = "native")]
#[test]
fn close_zeros_of_an_irreducible_polynomial_rebuild_it() {
    use super::singular::{KnownZeros, line_zeros};
    // (x^3 + x - 1/3)^2 + (x + 1)/10^k: pairs of zeros at about 10^(-k/2).
    for k in [20_u32, 60, 200] {
        let small = &Rational::one() / &Rational::from(10_i64).pow(u64::from(k));
        let cube = [(-1, 3), (1, 1), (0, 1), (1, 1)].map(Rational::from);
        let mut line = vec![(Rational::zero(), Rational::zero()); 7];
        for (i, a) in cube.iter().enumerate() {
            for (j, b) in cube.iter().enumerate() {
                line[i + j].0 = &line[i + j].0 + &(a * b);
            }
        }
        for coefficient in &mut line[..2] {
            coefficient.0 = &coefficient.0 + &small;
        }
        let mut known = KnownZeros::default();
        let zeros = line_zeros(line.clone(), &mut known).unwrap();
        assert_eq!(line_zeros(line.clone(), &mut known).unwrap(), zeros);
        assert_eq!((zeros.len(), known.len()), (6, 1), "{k}");
        assert!(zeros.iter().all(|zero| zero.1 == 1), "{k}");
        let p = Precision { bits: 1200 };
        let value = |x: &(Rational, Rational)| Ring::rational(p, &x.0, &x.1);
        let mut product = vec![p.i(1)];
        for (zero, _) in &zeros {
            let zero = value(zero);
            let mut next = vec![p.zero(); product.len() + 1];
            for (i, c) in product.iter().enumerate() {
                next[i + 1] = p.add(&next[i + 1], c);
                next[i] = p.sub(&next[i], &p.mul(c, &zero));
            }
            product = next;
        }
        let bound = p.tolerance(k + 15);
        for (found, wanted) in product.iter().zip(&line) {
            assert!(p.norm(&p.sub(found, &value(wanted))) < bound, "{k}");
        }
    }
}

#[cfg(feature = "native")]
#[test]
fn zeros_of_a_line_come_with_their_multiplicity() {
    use super::singular::{KnownZeros, line_zeros};
    type Gaussian = (Rational, Rational);
    let rational = |n: i64, d: i64| Rational::from((n, d));
    let product = |a: &[Gaussian], b: &[Gaussian]| {
        let zero = (Rational::zero(), Rational::zero());
        let mut result = vec![zero; a.len() + b.len() - 1];
        for (i, a) in a.iter().enumerate() {
            for (j, b) in b.iter().enumerate() {
                let to = &mut result[i + j];
                to.0 = &to.0 + &(&(&a.0 * &b.0) - &(&a.1 * &b.1));
                to.1 = &to.1 + &(&(&a.0 * &b.1) + &(&a.1 * &b.0));
            }
        }
        result
    };
    let real = |n: i64, d: i64| (rational(n, d), Rational::zero());
    let small = rational(1, 10_000_000_000);
    // (x - 1/2)^3 (x - 1/3 - i e)^2 (x - 1/3 + i e)^2 (x + 2), and the same with other powers
    // for the two zeros next to each other, times a complex number.
    for (first, second) in [(2, 2), (3, 1), (1, 4)] {
        let zeros = [
            (real(1, 2), 3),
            ((rational(1, 3), small.clone()), first),
            ((rational(1, 3), -small.clone()), second),
            (real(-2, 1), 1),
        ];
        let mut line = vec![(rational(2, 7), rational(-5, 3))];
        for (zero, multiplicity) in &zeros {
            for _ in 0..*multiplicity {
                let factor = [(-zero.0.clone(), -zero.1.clone()), real(1, 1)];
                line = product(&line, &factor);
            }
        }
        let found = line_zeros(line, &mut KnownZeros::default()).unwrap();
        assert_eq!(found.len(), zeros.len(), "{first} {second}: {found:?}");
        for (zero, multiplicity) in &zeros {
            // The last one is far from the segment and not polished.
            let digits = if zero.0.is_negative() { 6 } else { 300 };
            let bound = &Rational::one() / &Rational::from(10_i64).pow(digits);
            let same = |found: &&(Gaussian, usize)| {
                (&found.0.0 - &zero.0).abs() < bound && (&found.0.1 - &zero.1).abs() < bound
            };
            let found = found.iter().find(same).expect("every zero is found");
            // Of complex lines only the largest one of a factor may be known.
            assert!(found.1 >= *multiplicity, "{first} {second}: {found:?}");
        }
    }
}
