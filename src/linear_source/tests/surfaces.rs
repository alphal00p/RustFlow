//! Singular surfaces of connections whose solutions are known.
use super::*;

/// The numerator of an entry of the connection: variable, row, column.
type Entry = (u32, u32, u32, Terms);

/// The connection with the given entries over one denominator by variable.
fn explicit(functions: u32, denominators: [Terms; 2], entries: &[Entry]) -> Example {
    let of_row = |row: u32| {
        let entries = entries.iter().filter(|entry| entry.1 == row);
        entries.map(|(v, _, c, n)| (*v, *c, n.clone())).collect()
    };
    Example {
        rows: vec![BTreeMap::from([
            (functions, constant(1)),
            (0, constant(-1)),
        ])],
        order: (0..=functions).collect(),
        free: (0..functions).collect(),
        denominators: denominators.to_vec(),
        derivatives: (0..functions).map(of_row).collect(),
    }
}

fn scaled(terms: &Terms, factor: &Rational) -> Terms {
    times(terms, &Terms::from([([0; 3], factor.clone())]))
}

fn derivative(terms: &Terms, variable: usize) -> Terms {
    let one = |(powers, factor): (&[u16; 3], &Rational)| {
        let mut lower = *powers;
        lower[variable] = lower[variable].checked_sub(1)?;
        Some((lower, Rational::from(factor * powers[variable])))
    };
    terms.iter().filter_map(one).collect()
}

/// `dy = sum_k M_k dlog(forms_k) y`, with the entries `(k, row, column, value)` of `M_k`.
fn logarithmic(functions: u32, forms: &[Terms], residues: &[(usize, u32, u32, Terms)]) -> Example {
    let all = forms
        .iter()
        .fold(constant(1), |all, form| times(&all, form));
    let mut entries: Vec<Entry> = vec![];
    for (k, row, column, residue) in residues {
        let others = (0..forms.len()).filter(|other| other != k);
        let others = others.fold(residue.clone(), |all, other| times(&all, &forms[other]));
        for v in 0..2 {
            let numerator = times(&others, &derivative(&forms[*k], v));
            if !numerator.is_empty() {
                entries.push((v as u32, *row, *column, numerator));
            }
        }
    }
    explicit(functions, [all.clone(), all], &entries)
}

fn ten_to(power: i32) -> Rational {
    let size = Rational::from(rug::Integer::from(10).pow(power.unsigned_abs()));
    if power < 0 { size.recip() } else { size }
}

fn search(source: &SystemSource) -> Result<SingularSurfaces> {
    source.singular_surfaces(&SurfaceOptions::default(), &RunContext::default())
}

/// The surfaces that were found, up to a factor the same as `expected`.
fn assert_surfaces(example: &Example, expected: &[Terms]) -> SystemSource {
    let source = example.record();
    let found = search(&source).unwrap();
    assert_eq!(found.report().singular, expected.len());
    let forms = found.forms(&source).unwrap();
    let (variables, _) = names();
    for form in expected {
        let mut atom = Atom::num(0);
        for (powers, factor) in form {
            let mut term = Atom::num(factor.clone());
            for (variable, power) in variables.iter().zip(powers) {
                term = term * Atom::var(*variable).pow(i64::from(*power));
            }
            atom = atom + term;
        }
        let same = |found: &&(Atom, Option<&RegularAt>)| {
            let ratio = (&found.0 / &atom).together().cancel();
            ratio.get_all_symbols(true).is_empty()
        };
        assert_eq!(forms.iter().filter(same).count(), 1, "{atom}");
    }
    source.clone().with_surfaces(found).unwrap()
}

/// `a + b x + c y + d x y + e x^2 + f y^2`
fn quadric([a, b, c, d, e, f]: [i64; 6]) -> Terms {
    let powers = [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [1, 1, 0],
        [2, 0, 0],
        [0, 2, 0],
    ];
    let all = powers.into_iter().zip([a, b, c, d, e, f]);
    let used = all.filter(|(_, factor)| *factor != 0);
    used.map(|(powers, factor)| (powers, factor.into()))
        .collect()
}

#[test]
fn a_residue_of_any_size_makes_a_surface() {
    // The logarithm of a form times 10^-k in the second function.
    let forms = [linear(-2, [1, 1, 0]), quadric([7, 1, 0, 3, 1, 2])];
    for size in [0, -10, -40, -300] {
        let residues = [
            (0, 1, 0, scaled(&constant(1), &ten_to(size))),
            (1, 1, 0, constant(3)),
        ];
        assert_surfaces(&logarithmic(2, &forms, &residues), &forms);
    }
}

#[test]
fn only_surfaces_with_singular_solutions_are_found() {
    // Powers 2, 5 (not looked for), -1, 1/2 and eps of five forms: the first is false.
    let forms = [
        linear(-2, [1, 1, 0]),
        linear(3, [1, -4, 0]),
        linear(5, [2, 1, 0]),
        quadric([7, 1, 0, 3, 1, 2]),
        quadric([-3, 0, 2, 1, 0, 1]),
    ];
    let half = scaled(&constant(1), &Rational::from((1, 2)));
    let powers = [
        constant(2),
        constant(5),
        constant(-1),
        half,
        linear(0, [0, 0, 1]),
    ];
    let residues = powers.into_iter().enumerate();
    let residues: Vec<_> = residues.map(|(k, power)| (k, 0, 0, power)).collect();
    assert_surfaces(&logarithmic(2, &forms, &residues), &forms[1..]);
    // The exponents 0 and 1 with and without a logarithm: y_0' = y_0 / D + c y_1, y_1' = 0.
    for (factor, singular) in [(0, 0), (1, 1)] {
        let d = linear(-2, [1, 0, 0]);
        let entries = [
            (0, 0, 0, constant(1)),
            (0, 0, 1, scaled(&d, &factor.into())),
        ];
        let example = explicit(2, [d.clone(), constant(1)], &entries);
        assert_surfaces(&example, &[d][..singular]);
    }
}

#[test]
fn relations_between_the_functions_count() {
    let (x, other) = (linear(0, [1, 0, 0]), linear(-2, [1, 0, 0]));
    assert_surfaces(&related(false), &[x.clone(), other]);
    assert_surfaces(&related(true), &[x]);
}

#[test]
fn poles_of_second_order_are_decided() {
    let d = quadric([7, 1, 0, 3, 1, 2]);
    let second = times(&d, &d);
    let with = |terms: &[(u32, u32, Terms)]| {
        let mut entries: Vec<Entry> = vec![];
        for v in 0..2 {
            let step = derivative(&d, v);
            let all = terms.iter();
            entries.extend(all.map(|(r, c, n)| (v as u32, *r, *c, times(n, &step))));
        }
        explicit(2, [second.clone(), second.clone()], &entries)
    };
    // y = (D a + b, D b) with any numbers a and b.
    let harmless = [(0, 0, d.clone()), (0, 1, constant(-1)), (1, 1, d.clone())];
    assert_surfaces(&with(&harmless), &[]);
    // y = (a - b / D, b), and exp(-1 / D).
    assert_surfaces(&with(&[(0, 1, constant(1))]), std::slice::from_ref(&d));
    assert_surfaces(&with(&[(0, 0, constant(1))]), &[d]);
}

#[test]
fn surfaces_that_move_with_the_parameter_are_refused() {
    let forms = [linear(-2, [1, 1, 3])];
    let example = logarithmic(2, &forms, &[(0, 1, 0, constant(1))]);
    assert!(search(&example.record()).is_err());
}

#[test]
fn a_missing_or_foreign_surface_is_refused() {
    let forms = [linear(-2, [1, 1, 0]), quadric([7, 1, 0, 3, 1, 2])];
    let residues = [(0, 1, 0, constant(1)), (1, 1, 0, constant(1))];
    let source = logarithmic(2, &forms, &residues).record();
    let found = search(&source).unwrap();
    let control = |surfaces: &SingularSurfaces| {
        source.control_surfaces(
            surfaces,
            &SurfaceOptions::default(),
            2,
            &RunContext::default(),
        )
    };
    control(&found).unwrap();
    // Known surfaces, and others that do not belong here, save the reconstruction only.
    let given = found.forms(&source).unwrap();
    let mut known: Vec<Atom> = given.iter().map(|form| &form.0 * 7).collect();
    known.extend([
        &known[0] * &known[1],
        &known[0] + 1,
        Atom::num(3),
        Atom::var(names().1),
    ]);
    known.rotate_left(2);
    let options = SurfaceOptions {
        known,
        ..Default::default()
    };
    let again = source
        .singular_surfaces(&options, &RunContext::default())
        .unwrap();
    assert!(found.report().probes > 0);
    assert_eq!((again.report().probes, again.report().singular), (0, 2));
    for left_out in [0, 1] {
        let mut less = found.clone();
        less.surfaces.remove(left_out);
        assert!(control(&less).is_err());
    }
    let bytes = found.to_bytes().unwrap();
    assert_eq!(SingularSurfaces::from_bytes(&bytes).unwrap(), found);
    for place in [0, 9, 50, bytes.len() - 1] {
        let mut changed = bytes.clone();
        changed[place] ^= 1;
        assert!(SingularSurfaces::from_bytes(&changed).is_err());
    }
    assert!(SingularSurfaces::from_bytes(&bytes[..30]).is_err());
    let other = logarithmic(2, &forms, &residues[..1]).record();
    assert!(other.with_surfaces(found.clone()).is_err());
    // A line inside of the surface x + y = 2.
    let source = source.with_surfaces(found).unwrap();
    let inside = way([(0, 1), (2, 1), (2, 1), (0, 1)]);
    assert!(source.on_line(&line(&inside), &lanes(2, 601)).is_err());
}

#[test]
fn a_way_may_cross_a_surface_where_its_values_are_stated_to_be_regular() {
    // f_1' = f_0 / (x - 2) and f_0' = 0: regular only for f_0 = 0, and f_2' = f_2.
    let d = linear(-2, [1, 0, 0]);
    let entries = [(0, 1, 0, constant(1)), (0, 2, 2, d.clone())];
    let source = explicit(3, [d.clone(), constant(1)], &entries).record();
    let mut found = search(&source).unwrap();
    assert_eq!(found.report().singular, 1);
    let statement = |reason: &str, difference: f64| RegularAt {
        reason: reason.into(),
        difference,
    };
    let good = statement("f_0 vanishes", 1e-20);
    assert!(found.state_regular(1, good.clone()).is_err());
    for bad in [
        statement(" ", 1e-20),
        statement("no number", f64::NAN),
        statement("they differ", 1e-3),
        statement("no difference", -1.0),
    ] {
        assert!(found.state_regular(0, bad).is_err());
    }
    // Nothing known is no permission.
    let far = line(&way([(1, 1), (1, 1), (3, 2), (1, 1)]));
    let answer = source.on_the_way(&far).unwrap();
    assert!(matches!(answer, OnTheWay::NotTested(_)) && !answer.may_pass());
    let strict = source.clone().with_surfaces(found.clone()).unwrap();
    let mut complex = far;
    complex.to.0.values_mut().for_each(|v| v.1 += 1u32);
    let answer = strict.on_the_way(&complex).unwrap();
    assert!(matches!(answer, OnTheWay::NotTested(_)) && !answer.may_pass());
    found.state_regular(0, good.clone()).unwrap();
    let found = SingularSurfaces::from_bytes(&found.to_bytes().unwrap()).unwrap();
    let forms = found.forms(&source).unwrap();
    assert_eq!(forms[0].1, Some(&good));
    let open = source.with_surfaces(found.clone()).unwrap();
    let zeros = |source: &SystemSource| {
        let way = way([(1, 1), (1, 1), (18, 5), (1, 1)]);
        let on_line = source.on_line(&line(&way), &lanes(2, 601)).unwrap();
        on_line.denominator_zeros().unwrap().len()
    };
    assert_eq!((zeros(&strict), zeros(&open)), (1, 0));
    // The same in words: a third answer between clear and stopped, with the surface.
    let across = line(&way([(1, 1), (1, 1), (18, 5), (1, 1)]));
    // The place is a zero found by numbers, close to the exact one and not equal to it.
    let at_surface = |place: &Option<Rational>| {
        let place = place.as_ref().unwrap();
        Rational::from(place - Rational::from((5, 13))).abs() < ten_to(-40)
    };
    let answer = strict.on_the_way(&across).unwrap();
    let OnTheWay::Stopped(all) = &answer else {
        panic!("{answer}");
    };
    assert!(all.len() == 1 && at_surface(&all[0].place) && all[0].regular.is_none());
    assert!(!answer.may_pass() && answer.to_string().starts_with("stopped: "));
    let answer = open.on_the_way(&across).unwrap();
    let OnTheWay::RegularBySecondWay(all) = &answer else {
        panic!("{answer}");
    };
    let form = all[0].surface.clone();
    assert!(at_surface(&all[0].place));
    assert_eq!(form, Some(forms[0].0.clone()));
    assert_eq!(all[0].regular.as_ref(), Some(&good));
    let words = answer.to_string();
    let told = [
        "by a second way",
        "= 0 at 0.384615",
        "f_0 vanishes",
        "1.0e-20",
    ];
    assert!(
        answer.may_pass() && told.iter().all(|t| words.contains(t)),
        "{words}"
    );
    let short = line(&way([(1, 1), (1, 1), (3, 2), (1, 1)]));
    let answer = strict.on_the_way(&short).unwrap();
    assert!(matches!(answer, OnTheWay::Clear(Some(d)) if (d - 1.0).abs() < 1e-9));
    assert!(answer.may_pass());
    let lanes = lanes(2, 601);
    let go = |source: &SystemSource, first: u32| {
        let value = |f: u32| Complex::with_val(300, if f == 0 { first } else { f });
        let values = vec![(0..3).map(value).collect(); 2];
        let from = point(&[1.into(), 1.into()]);
        let start = LaneBoundary::supplied(source, from, lanes.clone(), values, 60);
        let to = point(&[Rational::from((18, 5)), 1.into()]);
        let plan = plan(source, &start, &to, &CollocationOptions::default())?;
        transport(source, &start, &plan, &RunContext::default())
    };
    assert!(go(&strict, 0).is_err());
    let good = go(&open, 0).unwrap();
    assert!(good.report.target_met);
    let exact = Float::with_val(300, Rational::from((13, 5))).exp() * 2u32;
    let difference = Complex::with_val(300, &good.boundary.values[0][2] - &exact);
    assert!(Float::with_val(53, difference.abs_ref()) <= good.boundary.errors[0][2]);
    // The wrong statement shows.
    assert!(go(&open, 1).is_err());
}

#[test]
fn the_surfaces_of_a_triangle_are_its_landau_singularities() {
    // Its leading singularity, those of the three bubbles and the two masses, or fewer; the
    // masses are there in any case.
    let source = triangle(3).record();
    let found = search(&source).unwrap();
    let count = found.report().singular;
    assert!((2..=8).contains(&count), "{count}");
    let source = source.with_surfaces(found).unwrap();
    let on_line = source.on_line(&line(&some_way()), &lanes(2, 601)).unwrap();
    assert!(on_line.denominator_zeros().unwrap().len() >= count);
}

/// The surfaces of a source, none of them with a formula.
fn without_formulas(source: &SystemSource) -> SingularSurfaces {
    let options = SurfaceOptions {
        max_formula: 0,
        ..Default::default()
    };
    let found = source.singular_surfaces(&options, &RunContext::default());
    let found = found.unwrap();
    assert_eq!(found.report().singular, 0);
    found
}

#[test]
fn zeros_follow_without_the_formula_of_a_surface() {
    let forms = [linear(-2, [1, 1, 0]), quadric([7, 1, 0, 3, 1, 2])];
    let residues = [
        (0, 1, 0, scaled(&constant(1), &ten_to(-40))),
        (1, 1, 0, constant(3)),
    ];
    let d = &forms[1];
    let second = times(d, d);
    let steps = (0..2).map(|v| (v as u32, 0, 0, derivative(d, v)));
    let steps: Vec<Entry> = steps.collect();
    for example in [
        logarithmic(2, &forms, &residues),
        // exp(-1 / D)
        explicit(2, [second.clone(), second.clone()], &steps),
        triangle(3),
    ] {
        let source = example.record();
        let zeros = |found: &SingularSurfaces, way: &Way| {
            let source = source.clone().with_surfaces(found.clone()).unwrap();
            let on_line = source.on_line(&line(way), &lanes(2, 601)).unwrap();
            let zeros = on_line.denominator_zeros().unwrap().into_iter();
            zeros
                .map(|zero| (zero.0.to_f64(), zero.1.to_f64()))
                .collect::<Vec<_>>()
        };
        let found = without_formulas(&source);
        assert!(found.report().without_formula[0] > 0);
        let bytes = found.to_bytes().unwrap();
        assert_eq!(SingularSurfaces::from_bytes(&bytes).unwrap(), found);
        let exact = search(&source).unwrap();
        // As often as the order says; the entries may have other zeros too.
        let times = |all: &[(f64, f64)], zero: &(f64, f64)| {
            let same = |other: &&(f64, f64)| {
                let apart = (other.0 - zero.0).hypot(other.1 - zero.1);
                apart <= 1e-13 * (1.0 + zero.0.hypot(zero.1))
            };
            all.iter().filter(same).count()
        };
        // The others are parallel to an axis, or to the surface x + y = 2.
        for way in [
            some_way(),
            way([(11, 7), (5, 3), (9, 4), (5, 3)]),
            way([(11, 7), (5, 3), (11, 7), (23, 6)]),
            way([(1, 2), (5, 3), (3, 2), (2, 3)]),
        ] {
            let (exact, fitted) = (zeros(&exact, &way), zeros(&found, &way));
            for zero in &exact {
                assert!(
                    times(&fitted, zero) >= times(&exact, zero),
                    "{zero:?} {fitted:?}"
                );
            }
        }
    }
}

#[test]
fn false_poles_on_the_way_are_left_out_without_a_formula() {
    // y_0 = F with F = x + y - 2, and dy_1 = (5 dlog F + 3 dlog(x - 3)) y_0: every entry has both poles.
    let forms = [linear(-2, [1, 1, 0]), linear(-3, [1, 0, 0])];
    let residues = [
        (0, 0, 0, constant(1)),
        (0, 1, 0, constant(5)),
        (1, 1, 0, constant(3)),
    ];
    let source = logarithmic(2, &forms, &residues).record();
    let source = source
        .clone()
        .with_surfaces(without_formulas(&source))
        .unwrap();
    let on_way = |from: (i64, i64), to: (i64, i64)| {
        let way = way([from, (5, 3), to, (5, 3)]);
        let on_line = source.on_line(&line(&way), &lanes(2, 601)).unwrap();
        let zeros = on_line.denominator_zeros().unwrap();
        let on_way = zeros
            .iter()
            .filter(|z| z.1.is_zero() && z.0 >= 0 && z.0 <= 1);
        on_way.count()
    };
    // Across F only, across x = 3 only, across both.
    assert_eq!(on_way((1, 4), (3, 2)), 0);
    assert_eq!(on_way((5, 2), (4, 1)), 1);
    assert_eq!(on_way((1, 4), (4, 1)), 1);
}

/// `f_1 = x + c atan((x - 2) / (d y))`: two poles at the distance `d` from the way `y = 1`,
/// beside a smooth part that hides them from the samples if `c d` is small.
fn beside_the_way(distance: &Rational, size: &Rational) -> Example {
    let square = Rational::from(distance * distance);
    let mut form = quadric([4, -4, 0, 0, 1, 0]);
    add(&mut form, &Terms::from([([0, 2, 0], square)]));
    let factor = Rational::from(distance * size);
    let mut along = scaled(&linear(0, [0, 1, 0]), &factor);
    add(&mut along, &form);
    let entries = [
        (0, 1, 0, along),
        (1, 1, 0, scaled(&linear(2, [-1, 0, 0]), &factor)),
    ];
    explicit(2, [form.clone(), form], &entries)
}

#[test]
fn no_pole_near_the_way_is_passed_in_silence() {
    let lanes = lanes(2, 601);
    let from = point(&[1.into(), 1.into()]);
    // Not in the middle of the way.
    let to = point(&[Rational::from((18, 5)), 1.into()]);
    let options = CollocationOptions {
        digits: 24,
        ..Default::default()
    };
    // Whether the result is called good, and whether it is.
    let go = |source: &SystemSource, exact: &Float| -> Option<(bool, bool)> {
        let value = |f: usize| Complex::with_val(300, if f == 0 { 1 } else { 0 });
        let values = vec![(0..2).map(value).collect(); 2];
        let start = LaneBoundary::supplied(source, from.clone(), lanes.clone(), values, 60);
        let plan = plan(source, &start, &to, &options).ok()?;
        let result = transport(source, &start, &plan, &RunContext::default()).ok()?;
        let tested = result.report.close_poles;
        match &source.surfaces {
            None => assert_eq!(tested, ClosePoles::NotTested),
            Some(found) if found.report().singular > 0 => assert_eq!(tested, ClosePoles::Tested),
            // Two zeros can be too close to each other for numbers. Then the report says so.
            Some(_) => assert!(matches!(
                tested,
                ClosePoles::Tested | ClosePoles::ZerosNotFound
            )),
        }
        let met = result.report.target_met;
        assert!(!met || source.surfaces.is_some() && tested == ClosePoles::Tested);
        let end = result.boundary;
        let good = (0..2).all(|lane| {
            let difference = Complex::with_val(300, &end.values[lane][1] - exact);
            Float::with_val(53, difference.abs_ref()) <= end.errors[lane][1]
        });
        Some((met, good))
    };
    let (mut passed, mut silent) = (0, 0);
    for size in [0, -12, -20] {
        for power in [-1, -2, -3, -6, -10, -20, -30, -40, -60] {
            let (distance, size) = (ten_to(power), ten_to(size));
            let atan = |x: Rational| Float::with_val(300, x / &distance).atan();
            let exact = (atan(Rational::from((8, 5))) - atan((-1).into())) * &size
                + Rational::from((13, 5));
            let source = beside_the_way(&distance, &size).record();
            // A wrong value with a small error, which only `close_poles` warns of.
            silent += u32::from(go(&source, &exact) == Some((false, false)));
            let found = search(&source).unwrap();
            assert_eq!(found.report().singular, 1);
            for found in [found, without_formulas(&source)] {
                let source = source.clone().with_surfaces(found).unwrap();
                let result = go(&source, &exact);
                let silent = |(met, good): (bool, bool)| met && !good;
                assert!(!result.is_some_and(silent), "{distance}, {size}");
                passed += u32::from(result == Some((true, true)));
                if power >= -2 {
                    let (met, good) = result.unwrap();
                    assert!(good, "{distance}, {size}");
                    // With a weak pair the stated error can stay above 24 digits.
                    assert!(met || size < 1, "{distance}, {size}");
                }
            }
        }
    }
    // The samples alone do not tell. Ten of the ways reach 24 digits and say so: the four with a
    // strong pair at 0.1 and 0.01, and six others.
    assert!(
        silent > 0 && passed >= 10,
        "{silent} silent, {passed} passed"
    );
}

#[test]
fn an_interrupted_search_goes_on_from_its_file() {
    let source = beside_the_way(&ten_to(-2), &ten_to(0)).record();
    let name = format!("rustflow-surfaces-{}", std::process::id());
    let path = std::env::temp_dir().join(name);
    let _ = std::fs::remove_file(&path);
    let options = SurfaceOptions {
        progress: Some(path.clone()),
        ..Default::default()
    };
    let run = || {
        source
            .singular_surfaces(&options, &RunContext::default())
            .unwrap()
    };
    let all = run();
    assert_eq!(all, search(&source).unwrap());
    let lines = |bytes: &[u8]| {
        bytes
            .split(|b| *b == b'\n')
            .filter(|l| !l.is_empty())
            .count()
    };
    let whole = std::fs::read(&path).unwrap();
    let count = lines(&whole);
    assert!(count >= 2);
    // Nothing is decided again.
    assert_eq!(run(), all);
    assert_eq!(lines(&std::fs::read(&path).unwrap()), count);
    // Cut in the last line, and a changed decision in the first: both are made again.
    let mut cut = whole[..whole.len() - 5].to_vec();
    let place = cut.iter().position(|b| *b == b'[').unwrap();
    cut[place + 3] ^= 1;
    std::fs::write(&path, cut).unwrap();
    assert_eq!(run(), all);
    assert_eq!(lines(&std::fs::read(&path).unwrap()), count + 2);
    std::fs::remove_file(&path).unwrap();
}
