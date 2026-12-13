//! The Fuchsian normalization on fractions gives the same atoms as on atoms:
//! its Laurent coefficients, leading matrices, inverses and constant writes,
//! and the whole normalization against the original one, kept verbatim, on
//! systems that take diagonal shearings, Jordan-chain subsets and refined
//! projectors, and on systems it rejects.
use super::*;

include!("normalize_fuchsian_original_for_test.rs");

struct Stream(u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn int(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
}

fn assert_identical(actual: &[Vec<Atom>], expected: &[Vec<Atom>], label: &str) {
    assert_eq!(actual.len(), expected.len(), "{label}");
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.len(), e.len(), "{label}");
        for (j, (a, e)) in a.iter().zip(e).enumerate() {
            assert_eq!(a, e, "{label}: entry ({i}, {j})");
            assert_eq!(a.to_string(), e.to_string(), "{label}: entry ({i}, {j})");
        }
    }
}

/// A rational function of `x` with a pole or zero of order up to four at
/// zero, normalized or as written.
fn function(s: &mut Stream, x: &Atom) -> Atom {
    let mut numerator = Atom::new();
    for degree in 0..=s.int(0, 3) {
        numerator = numerator + Atom::num((s.int(-9, 9), s.int(1, 6))) * x.clone().pow(degree);
    }
    let roots = [(1, 1), (-2, 1), (3, 2), (1, 3), (-5, 7)];
    let mut denominator = Atom::num(1);
    for _ in 0..s.int(0, 2) {
        let root = roots[s.int(0, 4) as usize];
        denominator = denominator * (x - Atom::num(root)).pow(s.int(1, 2));
    }
    let value = numerator / denominator * x.clone().pow(s.int(-4, 4));
    if s.int(0, 1) == 0 { value.together().cancel() } else { value }
}

fn read(f: &Atom, x: Symbol) -> Fraction {
    Fractions::of_entry(f, x).and_then(|domain| domain.read(f)).expect("a rational function")
}

#[test]
fn laurent_coefficients_equal_series_coefficients() {
    let symbol = symbol!("normalize_fraction_tests::x");
    let x = Atom::var(symbol);
    let mut s = Stream(5);
    let mut nonzero = 0;
    for trial in 0..300 {
        let f = function(&mut s, &x);
        if f.is_zero() {
            continue;
        }
        let fraction = read(&f, symbol);
        let v = order_of(&fraction);
        assert_eq!(v, crate::frobenius::valuation(&f, symbol).unwrap(), "trial {trial}: {f}");
        for k in v - 2..=v + 3 {
            let series = f
                .series(symbol, 0, k + 1)
                .unwrap()
                .coefficient(Rational::from(k))
                .unwrap_or_default();
            let fast = laurent(&fraction, k);
            assert_eq!(fast, series, "trial {trial}: {f} at order {k}");
            assert_eq!(fast.to_string(), series.to_string(), "trial {trial}: {f} at order {k}");
            nonzero += usize::from(!fast.is_zero());
        }
    }
    assert!(nonzero > 600, "{nonzero}");
}

/// A system `A0` with a simple pole at zero, in the gauge `T` of `gauge`.
fn gauged(s: &mut Stream, symbol: Symbol, n: usize, gauge: &[Vec<Atom>]) -> DifferentialSystem {
    let x = Atom::var(symbol);
    let simple = (0..n)
        .map(|_| {
            (0..n)
                .map(|_| match s.int(0, 3) {
                    0 => Atom::new(),
                    1 => Atom::num((s.int(-4, 4), s.int(1, 3))) / &x,
                    2 => Atom::num((s.int(-4, 4), s.int(1, 3))) / &x + Atom::num(s.int(-3, 3)),
                    _ => Atom::num(s.int(-3, 3)) / (&x - Atom::num(s.int(1, 4))),
                })
                .collect()
        })
        .collect();
    DifferentialSystem { variable: symbol, matrix: simple }
        .change_basis(gauge)
        .expect("an invertible gauge")
}

/// `I + U / x (+ V / x^2)` with `U`, `V` nilpotent (strictly upper
/// triangular), or of rank one, as `rank_one`.
fn gauge(s: &mut Stream, x: &Atom, n: usize, rank_one: bool) -> Vec<Vec<Atom>> {
    let mut t = (0..n)
        .map(|i| (0..n).map(|j| Atom::num(i64::from(i == j))).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    if rank_one {
        let (i, j) = (s.int(0, n as i64 - 2) as usize, n - 1);
        t[i][j] = Atom::num((s.int(1, 5), s.int(1, 3))) / x;
        return t;
    }
    for i in 0..n {
        for j in i + 1..n {
            match s.int(0, 5) {
                0 | 1 => t[i][j] = Atom::num(s.int(-3, 3)) / x,
                2 => t[i][j] = Atom::num(s.int(-2, 2)) / x.clone().pow(2),
                _ => {}
            }
        }
    }
    t
}

#[test]
fn leadings_on_fractions_equal_leadings_on_atoms() -> Result<()> {
    let symbol = symbol!("normalize_fraction_tests::x");
    let x = Atom::var(symbol);
    let mut s = Stream(11);
    let mut higher = 0;
    for trial in 0..60 {
        let n = s.int(1, 5) as usize;
        let t = gauge(&mut s, &x, n, trial % 3 == 0 && n > 1);
        let system = gauged(&mut s, symbol, n, &t);
        assert!(fractions(&system).is_some(), "trial {trial}");
        let (order, matrix) = leading(&system)?;
        let (expected_order, expected) = original_leading(&system)?;
        assert_eq!(order, expected_order, "trial {trial}");
        assert_identical(&matrix, &expected, &format!("trial {trial}"));
        higher += usize::from(order < -1);
    }
    assert!(higher > 20, "{higher}");
    // Another symbol keeps the atoms.
    let y = Atom::var(symbol!("normalize_fraction_tests::y"));
    let other = DifferentialSystem {
        variable: symbol,
        matrix: vec![vec![&y / x.clone().pow(3), Atom::num(1) / &x], vec![Atom::new(), &y / &x]],
    };
    assert!(fractions(&other).is_none());
    let (order, matrix) = leading(&other)?;
    let (expected_order, expected) = original_leading(&other)?;
    assert_eq!(order, expected_order);
    assert_identical(&matrix, &expected, "another symbol");
    Ok(())
}

#[test]
fn inverses_on_fractions_equal_inverses_on_atoms() {
    let x = Atom::var(symbol!("normalize_fraction_tests::x"));
    let mut s = Stream(23);
    let mut inverted = 0;
    for trial in 0..120 {
        let n = s.int(1, 6) as usize;
        let symbolic = trial % 2 == 0;
        let mut a = (0..n)
            .map(|_| {
                (0..n)
                    .map(|_| match s.int(0, 4) {
                        0 => Atom::new(),
                        1 => Atom::num((s.int(-999_999, 999_999) * 1_000_003, s.int(1, 999) * 7)),
                        2 if symbolic => function(&mut s, &x),
                        _ => Atom::num((s.int(-9, 9), s.int(1, 7))),
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        // Singular: a repeated or a scaled row.
        if n > 1 && trial % 5 == 0 {
            a[n - 1] = a[0].iter().map(|v| (v * Atom::num((2, 3))).together().cancel()).collect();
        }
        match (inverse(&a), algebra::inverse(&a)) {
            (Ok(fast), Ok(atoms)) => {
                assert_identical(&fast, &atoms, &format!("trial {trial}"));
                inverted += 1;
            }
            (Err(fast), Err(atoms)) => assert_eq!(fast.to_string(), atoms.to_string(), "trial {trial}"),
            (fast, atoms) => panic!("trial {trial}: {fast:?} against {atoms:?}"),
        }
    }
    assert!(inverted > 60, "{inverted}");
}

#[test]
fn constant_fractions_write_their_number() {
    let mut s = Stream(31);
    let domain = Fractions::of(&[]).unwrap();
    for trial in 0..500 {
        let value = match trial % 4 {
            0 => Atom::new(),
            1 => Atom::num(s.int(-9, 9)),
            2 => Atom::num((s.int(-9, 9), s.int(1, 9))),
            _ => Atom::num((s.int(-999_999, 999_999) * 1_000_003, s.int(1, 999_999) * 11)),
        };
        let fraction = domain.read(&value).unwrap();
        let written = Fractions::write(&fraction);
        let expected = fraction.to_expression().together().cancel();
        assert_eq!(written, expected, "trial {trial}");
        assert_eq!(written.to_string(), expected.to_string(), "trial {trial}");
        assert_eq!(written, value, "trial {trial}");
    }
}

thread_local! {
    /// Normalizations that ran on fractions from start to end.
    pub(super) static ON_FRACTIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

fn assert_same_normalization(system: &DifferentialSystem, label: &str) -> bool {
    assert_same_normalization_within(system, label, 32)
}

/// The whole-matrix normalization (the reference switch
/// [`super::WHOLE_MATRIX`]) against the original one; a system of several
/// strongly connected components also takes the block normalization, which
/// must succeed whenever the original one does (each block within the same
/// budget) and be the source's change of basis to a Fuchsian system
/// (counted in [`ON_FRACTIONS`] once, with the whole-matrix one).
fn assert_same_normalization_within(
    system: &DifferentialSystem,
    label: &str,
    budget: usize,
) -> bool {
    let blocks = fractions(system)
        .filter(|read| components(read).len() > 1)
        .map(|_| {
            let blocks = system.fuchsian_form(budget);
            ON_FRACTIONS.with(|count| count.set(count.get() - 1));
            blocks
        });
    if let Some(Ok((normal, t))) = &blocks {
        assert_eq!(
            &system.change_basis(t).unwrap().matrix,
            &normal.matrix,
            "{label}: blocks"
        );
        let normal = fractions(normal).unwrap();
        assert!(
            normal.iter().flatten().all(|f| order_of(f) >= -1),
            "{label}: blocks"
        );
    }
    let whole = super::WHOLE_MATRIX.with(|flag| flag.replace(true));
    let normalized = system.fuchsian_form(budget);
    super::WHOLE_MATRIX.with(|flag| flag.set(whole));
    let original = original_fuchsian_form(system, budget);
    if let (Some(Err(error)), Ok(_)) = (&blocks, &original) {
        panic!("{label}: the block normalization failed where the original succeeded: {error:?}");
    }
    match (normalized, original) {
        (Ok((normal, t)), Ok((expected, expected_t))) => {
            assert_eq!(normal.variable, expected.variable, "{label}");
            assert_identical(&normal.matrix, &expected.matrix, label);
            assert_identical(&t, &expected_t, label);
            true
        }
        (Err(error), Err(expected)) => {
            assert_eq!(error.to_string(), expected.to_string(), "{label}");
            false
        }
        (actual, expected) => panic!("{label}: {actual:?} against {expected:?}"),
    }
}

#[test]
fn fuchsian_forms_equal_the_original_normalization() {
    let symbol = symbol!("normalize_fraction_tests::x");
    let x = Atom::var(symbol);
    let mut s = Stream(41);
    let (mut balanced, mut refined, mut rejected) = (0, 0, 0);
    for trial in 0..40 {
        // Small systems search Jordan-chain subsets; a rank-one gauge of
        // twelve unknowns leaves eleven chains, past the subset search, and
        // takes the refined projector.
        let (n, rank_one) = if trial % 4 == 3 { (12, true) } else { (s.int(2, 5) as usize, trial % 3 == 0) };
        let t = gauge(&mut s, &x, n, rank_one);
        let system = gauged(&mut s, symbol, n, &t);
        let needs_balance = system.diagonal_fuchsian_form().is_err();
        if assert_same_normalization(&system, &format!("trial {trial}")) {
            balanced += usize::from(needs_balance);
            refined += usize::from(needs_balance && n == 12);
        } else {
            rejected += 1;
        }
    }
    // An irregular singularity: a nonnilpotent leading matrix.
    let irregular = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![Atom::num(1) / x.clone().pow(2), Atom::new()],
            vec![Atom::new(), Atom::num(2) / x.clone().pow(2)],
        ],
    };
    assert!(!assert_same_normalization(&irregular, "irregular"));
    // The fixtures of the integration tests: a cubic pole removed by
    // successive balances, and a projector mixing Jordan chains.
    let cubic = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![x.clone().pow(-2), x.clone().pow(-1) - x.clone().pow(-2) - x.clone().pow(-3)],
            vec![x.clone().pow(-1), -x.clone().pow(-2)],
        ],
    };
    let mixing = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![Atom::new(), Atom::num(1) / x.clone().pow(2), Atom::new(), Atom::new()],
            vec![Atom::num(1) / &x, Atom::new(), Atom::num(1) / &x, Atom::new()],
            vec![Atom::new(), Atom::new(), Atom::new(), Atom::num(1) / x.clone().pow(2)],
            vec![Atom::num(-1) / &x, Atom::new(), Atom::num(-1) / &x, Atom::new()],
        ],
    };
    for (label, system) in [("cubic", &cubic), ("mixing", &mixing)] {
        assert!(system.diagonal_fuchsian_form().is_err(), "{label}");
        assert!(assert_same_normalization(system, label), "{label}");
    }
    assert!(balanced > 10 && refined > 3, "{balanced} {refined} {rejected}");
    // Every system above is a matrix of rational functions of `x` with
    // rational coefficients: each normalized on fractions throughout.
    assert_eq!(ON_FRACTIONS.with(std::cell::Cell::take), 43);
    // A budget too small for the cubic pole: the same error after the same
    // balances, and the same result with one more.
    let needed = (0..8)
        .find(|&budget| original_fuchsian_form(&cubic, budget).is_ok())
        .expect("the cubic pole normalizes within eight balances");
    assert!(needed > 0);
    assert!(!assert_same_normalization_within(&cubic, "short budget", needed - 1));
    assert!(assert_same_normalization_within(&cubic, "exact budget", needed));
    assert_eq!(ON_FRACTIONS.with(std::cell::Cell::take), 2);
    // Another symbol among the coefficients: the atom loop, as before.
    let y = Atom::var(symbol!("normalize_fraction_tests::y"));
    let parametric = DifferentialSystem {
        variable: symbol,
        matrix: cubic
            .matrix
            .iter()
            .map(|row| row.iter().map(|a| (a * &y).together().cancel()).collect())
            .collect(),
    };
    assert_same_normalization(&parametric, "parametric");
    assert_eq!(ON_FRACTIONS.with(std::cell::Cell::take), 0);
}
