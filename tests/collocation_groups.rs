//! Zeros of denominators that the points of a cell do not resolve, alone and in groups: false
//! poles, weak poles and logarithms, with exact solutions. What a zero changes can be small next
//! to it and grow behind it by any factor. Every transport has to give values with errors that
//! cover the truth, or to refuse the way with the place; a false pole of the first power by
//! itself has to work, one of a higher power has to be refused by name.
#![cfg(feature = "native")]
use rug::{Complex, Float, Rational, ops::Pow};
use symbolica::prelude::*;
use symbolica_amflow::collocation::*;
use symbolica_amflow::patch_kernel::RationalSystem;
use symbolica_amflow::{Error, RunContext};

const BITS: u32 = 1200;

fn atom(text: &str) -> Atom {
    Atom::parse(text, "collocation_groups", Default::default()).unwrap()
}

fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(variable) => variable.get_symbol(),
        _ => panic!("{text} is no symbol"),
    }
}

fn ten(power: i32) -> Rational {
    let size = Rational::from(rug::Integer::from(10).pow(power.unsigned_abs()));
    if power < 0 { size.recip() } else { size }
}

fn long(x: &Rational) -> Float {
    Float::with_val(BITS, x)
}

fn point(x: Rational) -> ExactPoint {
    ExactPoint::real([(symbol("x"), x)])
}

fn lanes() -> LaneSet {
    LaneSet {
        parameter: symbol("eps"),
        values: vec![Rational::from((1, 101))],
    }
}

/// `q = (x - at)^2 + d^2`, or `x - at` for a real zero, to the power `power` as a factor of the
/// solution, and a pole `change d / ((x - at)^2 + d^2)` that multiplies it by about
/// `1 + pi change`.
#[derive(Clone)]
struct Place {
    at: Rational,
    d: Rational,
    power: i32,
    real: bool,
    change: Rational,
}

impl Place {
    fn false_pole(at: Rational, d: Rational, power: i32) -> Self {
        Self {
            at,
            d,
            power,
            real: false,
            change: Rational::new(),
        }
    }

    fn weak(at: Rational, d: Rational, change: Rational) -> Self {
        Self {
            change,
            ..Self::false_pole(at, d, 0)
        }
    }

    fn square(&self) -> String {
        format!("((x-({}))^2+({})^2)", self.at, self.d)
    }

    fn factor(&self) -> String {
        if self.real {
            format!("(x-({}))", self.at)
        } else {
            self.square()
        }
    }

    fn value(&self, x: &Rational) -> Rational {
        let u = Rational::from(x - &self.at);
        let factor = if self.real {
            u
        } else {
            Rational::from(&u * &u) + Rational::from(&self.d * &self.d)
        };
        factor.pow(self.power)
    }

    /// The integral of the pole from `from` to `to`.
    fn integral(&self, from: &Rational, to: &Rational) -> Float {
        let part = |x: &Rational| {
            let u = long(&Rational::from(x - &self.at));
            Float::with_val(BITS, u / long(&self.d)).atan()
        };
        (part(to) - part(from)) * long(&self.change)
    }
}

/// `y1 = s Q (1 + sum of the integrals)` with `Q = (1 + x)^growth prod q^power`, `y2 = 1` and,
/// if `third`, `y3 = (x^2 + 3) y1 + 1`.
#[derive(Clone)]
struct System {
    places: Vec<Place>,
    growth: i32,
    /// The power of ten `s`.
    scale: i32,
    third: bool,
    /// From 1 to 0.
    back: bool,
    options: CollocationOptions,
}

enum Outcome {
    /// The largest true error over the stated one.
    Values {
        ratio: f64,
        met: bool,
    },
    Refused(String),
}

impl System {
    fn new(places: Vec<Place>, digits: u32) -> Self {
        Self {
            places,
            growth: 0,
            scale: 0,
            third: false,
            back: false,
            options: CollocationOptions {
                digits,
                ..Default::default()
            },
        }
    }

    fn ends(&self) -> [Rational; 2] {
        let ends = [Rational::new(), Rational::from(1)];
        let [a, b] = ends;
        if self.back { [b, a] } else { [a, b] }
    }

    fn source(&self) -> ExplicitSource {
        let (mut product, mut own) = (
            format!("(1+x)^{}", self.growth),
            format!("{}/(1+x)", self.growth),
        );
        let mut poles = String::from("0");
        for place in &self.places {
            if place.power > 0 {
                product += &format!("*{}^{}", place.factor(), place.power);
                let above = if place.real {
                    place.power.to_string()
                } else {
                    format!("{}*(x-({}))", 2 * place.power, place.at)
                };
                own += &format!("+{above}/{}", place.factor());
            }
            if place.change != 0 {
                let above = Rational::from(&place.change * &place.d);
                poles += &format!("+({above})/{}", place.square());
            }
        }
        let driven = format!("({})*{product}*({poles})", ten(self.scale));
        let mut rows = vec![vec![own.clone(), driven.clone()], vec!["0".into(); 2]];
        if self.third {
            rows.push(vec![
                format!("2*x+(x^2+3)*({own})"),
                format!("(x^2+3)*{driven}"),
            ]);
            rows.iter_mut().for_each(|row| row.push("0".into()));
        }
        let rows = rows.iter().map(|row| row.iter().map(|e| atom(e)).collect());
        let rows = rows.collect::<Vec<Vec<Atom>>>();
        let system = RationalSystem::from_matrix_atoms(&rows, symbol("x")).unwrap();
        ExplicitSource::from_rational(symbol("x"), lanes(), vec![system], vec![]).unwrap()
    }

    fn exact(&self, x: &Rational) -> Vec<Float> {
        let grown = Rational::from(x + 1u32).pow(self.growth) * ten(self.scale);
        let product = self
            .places
            .iter()
            .fold(grown, |p, place| p * place.value(x));
        let [from, _] = self.ends();
        let changes = self.places.iter().filter(|place| place.change != 0);
        let changes = changes.fold(Float::with_val(BITS, 1), |sum, place| {
            sum + place.integral(&from, x)
        });
        let y1 = changes * long(&product);
        let mut values = vec![y1.clone(), Float::with_val(BITS, 1)];
        if self.third {
            values.push(y1 * long(&(Rational::from(x * x) + 3u32)) + 1u32);
        }
        values
    }

    fn start(&self, source: &ExplicitSource) -> LaneBoundary {
        let [from, _] = self.ends();
        let values = self.exact(&from).into_iter();
        let values = values.map(|y| Complex::with_val(BITS, (y, 0))).collect();
        LaneBoundary::supplied(source, point(from), lanes(), vec![values], 300)
    }

    fn judge(&self, result: symbolica_amflow::Result<LaneTransport>) -> Outcome {
        let result = match result {
            Ok(result) => result,
            Err(error) => return Outcome::Refused(refusal(error)),
        };
        let [_, to] = self.ends();
        let exact = self.exact(&to);
        let errors = result.boundary.errors[0].iter();
        let ratios = result.boundary.values[0].iter().zip(&exact).zip(errors);
        let ratios = ratios.map(|((value, exact), stated)| {
            let error = Float::with_val(64, Complex::with_val(BITS, value - exact).abs_ref());
            if error.is_zero() {
                0.0
            } else {
                (error / stated).to_f64()
            }
        });
        Outcome::Values {
            ratio: ratios.fold(0.0, f64::max),
            met: result.report.target_met,
        }
    }

    fn run(&self) -> Outcome {
        let source = self.source();
        let start = self.start(&source);
        let [_, to] = self.ends();
        self.judge(
            plan(&source, &start, &point(to), &self.options)
                .and_then(|plan| transport(&source, &start, &plan, &RunContext::default())),
        )
    }

    /// The same with stored samples at the points of the plan.
    fn run_stored(&self) -> Outcome {
        let source = self.source();
        let start = self.start(&source);
        let [from, to] = self.ends().map(point);
        let line = Line {
            from,
            to: to.clone(),
        };
        self.judge(plan(&source, &start, &to, &self.options).and_then(|plan| {
            let points = plan.points(60);
            let table = TabulatedSource::record(&source, &line, &lanes(), points, 800)?;
            transport(&table, &start, &plan, &RunContext::default())
        }))
    }
}

/// A refusal has to be one of the way, with a place on it.
fn refusal(error: Error) -> String {
    let named = match &error {
        // Beside those next to a zero, functions too small for the numbers of the errors.
        Error::Unsupported(text) => text.contains("x = ") || text.contains("has the size"),
        Error::Accuracy(text) => text.contains("for x between"),
        Error::Limit(_) => true,
        _ => false,
    };
    assert!(named, "a refusal without a place: {error}");
    error.to_string()
}

/// Counts of a set of systems, and those that are wrong without a sign of it.
#[derive(Default)]
struct Count {
    met: usize,
    missed: usize,
    refused: usize,
    wrong: Vec<String>,
}

impl Count {
    fn add(&mut self, name: String, outcome: Outcome) {
        match outcome {
            Outcome::Refused(_) => self.refused += 1,
            // A sum of moduli can be exactly the true error.
            Outcome::Values { ratio, met } if ratio <= 1.0 + 1e-9 => {
                self.met += usize::from(met);
                self.missed += usize::from(!met);
            }
            Outcome::Values { ratio, met } => {
                self.wrong
                    .push(format!("{name}: ratio {ratio:.1e}, target met: {met}"));
            }
        }
    }

    fn check(&self) {
        println!(
            "met {}, not met {}, refused {}, wrong {}",
            self.met,
            self.missed,
            self.refused,
            self.wrong.len()
        );
        assert!(self.wrong.is_empty(), "{:#?}", self.wrong);
    }
}

/// A false pole of the first power is met, one of a higher power refused by name. A pair of
/// zeros has twice the power.
fn first_power_only(name: &str, system: &System) {
    let first = system
        .places
        .iter()
        .all(|place| place.real && place.power == 1);
    match system.run() {
        Outcome::Values { ratio, met } => {
            assert!(first && met && ratio <= 1.0, "{name}: {met}, {ratio:.1e}")
        }
        Outcome::Refused(why) => assert!(!first && why.contains("the power 2"), "{name}: {why}"),
    }
}

fn two_fifths() -> Rational {
    Rational::from((2, 5))
}

#[test]
fn a_false_pole_by_itself_works() {
    // Powers up to four, from the distance 1e-4 down to 1e-30 and on the way, in both
    // directions, for functions of any size.
    for (real, power) in [(false, 1), (false, 2), (false, 4), (true, 1), (true, 3)] {
        for d in [-4, -8, -14, -30] {
            for (back, scale) in [(false, 0), (true, 0), (false, 40), (true, -40)] {
                let mut place = Place::false_pole(Rational::from((13, 31)), ten(d), power);
                place.real = real;
                let mut system = System::new(vec![place], 16);
                (system.back, system.scale, system.third) = (back, scale, power == 2);
                first_power_only(&format!("power {power}, d 1e{d}, back {back}"), &system);
            }
        }
    }
}

#[test]
fn false_poles_in_cells_of_their_own_work() {
    // Zeros far enough from each other for cells between them, on the way and as pairs.
    for (real, d) in [(true, 0), (false, -8), (false, -14), (false, -30)] {
        for back in [false, true] {
            let places = [(1, 10), (2, 5), (23, 40), (17, 20)];
            let mut places = places.map(|at| Place::false_pole(Rational::from(at), ten(d), 1));
            places.iter_mut().for_each(|place| place.real = real);
            let mut system = System::new(places.to_vec(), 16);
            system.back = back;
            system.options.max_cells = 64;
            first_power_only(&format!("real {real}, d 1e{d}, back {back}"), &system);
        }
    }
}

#[test]
fn a_weak_pole_next_to_a_false_one() {
    // The change at the pole is far below the target there, and y1 is small there too: at the
    // end the change is larger by (e / d)^2 and more. In both orders and directions, with a
    // real false pole, and for a function that follows.
    let mut count = Count::default();
    let cases = [
        (-12, -9, -3),
        (-12, -9, -6),
        (-12, -9, -18),
        (-8, -6, -8),
        (-20, -15, -1),
        (-30, -29, 0),
        (-6, -4, -11),
    ];
    for (d, e, change) in cases {
        for (side, power, real) in [(1, 1, false), (-1, 1, false), (1, 3, false), (1, 1, true)] {
            for back in [false, true] {
                let mut place = Place::false_pole(two_fifths(), ten(d), power);
                place.real = real;
                let at = two_fifths() + ten(e) * side;
                let weak = Place::weak(at, ten(d), ten(change));
                let mut system = System::new(vec![place, weak], 16);
                (system.back, system.third) = (back, power == 3);
                let name = format!("d 1e{d} e 1e{e} change 1e{change} side {side} back {back}");
                count.add(name, system.run());
            }
        }
    }
    count.check();
}

#[test]
fn a_small_logarithm_at_a_false_pole() {
    // One zero only, and a smooth term that is smaller than the target by any measure:
    // y1 = q (1 + change atan((x - a) / d)) next to a pole 2 (x - a) / q of the matrix.
    let mut count = Count::default();
    for at in [82, 200, 400, 640, 871, 1500, 2048, 3300, 3900] {
        for (d, change, digits) in [
            (-12, -8, 12),
            (-12, -14, 12),
            (-9, -8, 12),
            (-30, -8, 16),
            (-12, -2, 12),
        ] {
            for back in [false, true] {
                let mut place = Place::false_pole(Rational::from((at, 4096)), ten(d), 1);
                place.change = ten(change);
                let mut system = System::new(vec![place], digits);
                system.back = back;
                let name = format!("at {at}/4096 d 1e{d} change 1e{change} back {back}");
                count.add(name, system.run());
            }
        }
    }
    count.check();
}

#[test]
fn zeros_on_both_sides_of_a_point() {
    // A false pole just before a point of the transport and a pole just behind it, or the
    // reverse: they lie between different points, and the solution still grows from one to the
    // other. The pole goes from far below the target to one that changes the solution.
    let mut count = Count::default();
    let points = |system: &System| {
        let source = system.source();
        let [_, to] = system.ends();
        let plan = plan(&source, &system.start(&source), &point(to), &system.options);
        let mut points = plan.unwrap().points(0);
        points.sort();
        points
    };
    for digits in [12, 16, 24] {
        let apart = [Place::false_pole(two_fifths(), ten(-12), 1)];
        let points = points(&System::new(apart.to_vec(), digits));
        for index in [1, 3, points.len() / 2, points.len() - 4] {
            for (d, near, power) in [(-12, -9, 1), (-12, -9, 3), (-8, -6, 2)] {
                for (side, change) in [(1, -2), (-1, -2), (1, -9), (-1, -9), (1, -16)] {
                    // A point with a short number, so that the matrix has short ones.
                    let point = Rational::from(&points[index] * ten(18)).round() / ten(18);
                    let places = vec![
                        Place::false_pole(Rational::from(&point - ten(near) * side), ten(d), power),
                        Place::weak(point + ten(near) * side, ten(d), ten(change)),
                    ];
                    let name = format!(
                        "digits {digits} point {index} d 1e{d} near 1e{near} side {side} change 1e{change}"
                    );
                    count.add(name, System::new(places, digits).run());
                }
            }
        }
    }
    count.check();
}

#[test]
fn stored_samples_do_not_hide_a_zero() {
    // The samples of a source that knows its zeros, at the points of the plan: the same answer
    // as from the source itself, or a refusal.
    let mut count = Count::default();
    for (d, e, change) in [(-12, 0, -8), (-12, -9, -3), (-8, -6, -8), (-14, -2, -9)] {
        for power in [0, 1, 3] {
            for back in [false, true] {
                let places = vec![
                    Place::false_pole(two_fifths(), ten(d), power),
                    Place::weak(two_fifths() + ten(e) / 2u32, ten(d), ten(change)),
                ];
                let mut system = System::new(places, 12);
                system.back = back;
                let name = format!("d 1e{d} e 1e{e} change 1e{change} power {power}");
                count.add(name, system.run_stored());
            }
        }
    }
    count.check();
    // Zeros that the stored points resolve are no reason to refuse.
    let far = Place::false_pole(two_fifths(), Rational::from((1, 2)), 1);
    match System::new(vec![far], 12).run_stored() {
        Outcome::Values { ratio, met } => assert!(met && ratio <= 1.0, "{met}, {ratio:.1e}"),
        Outcome::Refused(why) => panic!("{why}"),
    }
}

/// Numbers from 0 to 1 that look random.
struct Dice(u64);

impl Dice {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn one_of<T: Copy>(&mut self, values: &[T]) -> T {
        values[((self.next() * values.len() as f64) as usize).min(values.len() - 1)]
    }

    /// A digit times a power of ten between `10^low` and `10^high`.
    fn size(&mut self, low: f64, high: f64) -> Rational {
        let power = low + (high - low) * self.next();
        ten(power.floor() as i32) * Rational::from(1 + (9.0 * self.next()) as u32)
    }

    fn sign(&mut self) -> i32 {
        self.one_of(&[1, -1])
    }
}

#[test]
fn random_groups() {
    // One to five places, close to each other or one behind the other, in any order, with very
    // unequal powers and changes, next to smooth growth and to steep places that the points
    // resolve; both directions, scaled functions, few and many cells.
    let mut count = Count::default();
    for seed in 0..120 {
        let mut dice = Dice(77_000 + seed);
        let digits = dice.one_of(&[8, 12, 16, 16, 24]);
        let at = Rational::from((52 + (920.0 * dice.next()) as u32, 1024));
        let together = -2.0 - 12.0 * dice.next();
        let mut places = Vec::new();
        for index in 0..dice.one_of(&[1, 2, 2, 3, 4, 5]) {
            let spread = dice.one_of(&[0.0, 0.0, 3.0, 8.0]);
            let shift = dice.size(together, (together + spread).min(-1.0)) * dice.sign();
            let shift = if index == 0 { Rational::new() } else { shift };
            let place = Rational::from(&at + shift);
            let d = dice.size((together - 3.0).min(-3.0), (together + 1.0).min(-2.0));
            let power = dice.one_of(&[0, 1, 1, 2, 5, 12]);
            let mut place = Place::false_pole(place, d, power);
            place.real = power > 0 && dice.next() < 0.25;
            if !place.real && (power == 0 || dice.next() < 0.4) {
                place.change = dice.size(-f64::from(digits) - 12.0, 2.0 - f64::from(digits));
            }
            places.push(place);
        }
        if dice.next() < 0.4 {
            let shift = dice.size(-3.0, -1.0) * dice.sign();
            let d = dice.size(-3.0, -1.0);
            let power = dice.one_of(&[1, 2, 4, 6]);
            places.push(Place::false_pole(Rational::from(&at + shift), d, power));
        }
        let mut system = System::new(places, digits);
        system.growth = dice.one_of(&[0, 0, 5, 30]);
        system.scale = dice.one_of(&[0, 0, 30, -30]);
        system.third = dice.next() < 0.5;
        system.back = dice.next() < 0.5;
        system.options.max_cells = dice.one_of(&[1, 16, 16, 64]);
        count.add(format!("seed {seed}"), system.run());
    }
    count.check();
    // The rule must not refuse everything.
    assert!(count.met >= 5, "{} met", count.met);
}
