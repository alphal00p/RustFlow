//! The way over a true threshold with samples at real points: exact solutions, and what a wrong
//! exponent, a wrong place, a logarithm and the other side do. Synthetic numbers only.
#![cfg(all(feature = "native", target_arch = "x86_64"))]
#[path = "common/collocation.rs"]
#[allow(dead_code)]
mod common;
use common::*;
use rug::{Complex, Float, Rational, float::Constant, ops::Pow};
use symbolica::prelude::*;
use symbolica_amflow::collocation::*;
use symbolica_amflow::{Error, Result, RunContext};

const N: usize = 4;
/// The stated errors are estimates; true ones up to this factor above them are accepted.
const FAIR: f64 = 3.0;

/// `Y = T(x) f` with two regular functions `(x + 1)^(1/3)` and `(3 - x)^(-2/5)` and two singular
/// ones, `(x - x0)^(whole - 2 lane)` with other powers of `x + 2`. `T` is a product of triangular
/// matrices with ones on the diagonal, so that the matrix has no false poles.
#[derive(Clone)]
struct Passing {
    at: Rational,
    whole: i64,
    /// Adds `(x - x0)^-1` times the first function to the equation of the third one.
    logarithm: bool,
}

type Matrix = [[Rational; N]; N];

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..N).map(|k| Rational::from(&a[i][k] * &b[k][j])).sum())
    })
}

impl Passing {
    /// `T`, its derivative and its inverse.
    fn mixing(x: &Rational) -> [Matrix; 3] {
        // `1 + S` with the strict triangles of `c + d x`; `(1 + S)^-1 = 1 - S + S^2 - S^3`.
        let strict = |upper: bool| -> [Matrix; 2] {
            let entry = |i: usize, j: usize| {
                let (i, j) = (i as i64, j as i64);
                [q(3 * i - 2 * j + 1, 5), q(i + j - 2, 4)]
            };
            let of = |part: usize| -> Matrix {
                std::array::from_fn(|i| {
                    std::array::from_fn(|j| match (upper && i < j) || (!upper && i > j) {
                        true => entry(i, j)[part].clone(),
                        false => q(0, 1),
                    })
                })
            };
            let (c, d) = (of(0), of(1));
            let s = std::array::from_fn(|i| {
                std::array::from_fn(|j| Rational::from(&d[i][j] * x) + &c[i][j])
            });
            [s, d]
        };
        let one = |i: usize, j: usize| q(i64::from(i == j), 1);
        let plus = |s: &Matrix| -> Matrix {
            std::array::from_fn(|i| std::array::from_fn(|j| one(i, j) + &s[i][j]))
        };
        let inverse = |s: &Matrix| -> Matrix {
            let (s2, s3) = (product(s, s), product(&product(s, s), s));
            std::array::from_fn(|i| {
                std::array::from_fn(|j| one(i, j) - &s[i][j] + &s2[i][j] - &s3[i][j])
            })
        };
        let ([u, du], [l, dl]) = (strict(true), strict(false));
        let (a, b) = (product(&du, &plus(&l)), product(&plus(&u), &dl));
        let slope =
            std::array::from_fn(|i| std::array::from_fn(|j| Rational::from(&a[i][j] + &b[i][j])));
        [
            product(&plus(&u), &plus(&l)),
            slope,
            product(&inverse(&l), &inverse(&u)),
        ]
    }

    fn power(&self, lane: &Rational) -> Rational {
        Rational::from(lane * -2) + self.whole
    }

    fn matrix(&self, x: &Rational, lane: &Rational) -> Option<Matrix> {
        let distance = Rational::from(x - &self.at);
        if distance == 0 {
            return None;
        }
        let singular = self.power(lane) / &distance;
        let regular = |p: Rational, a: i64| p / Rational::from(x + a);
        let mut inner: Matrix = Default::default();
        inner[0][0] = regular(q(1, 3), 1);
        inner[1][1] = q(2, 5) / Rational::from(3 - x);
        inner[2][2] = regular(q(1, 2), 2) + &singular;
        inner[3][3] = regular(q(-3, 4), 2) + &singular;
        if self.logarithm {
            inner[1][0] = Rational::from(1) / distance;
        }
        let [t, mut slope, inverse] = Self::mixing(x);
        for (row, more) in slope.iter_mut().zip(product(&t, &inner)) {
            row.iter_mut().zip(more).for_each(|(a, b)| *a += b);
        }
        Some(product(&slope, &inverse))
    }

    /// The solution above (`x0 - x` has the phase `-pi`) or below the real way.
    fn exact(&self, x: &Rational, lane: &Rational, above: bool) -> Vec<Complex> {
        let of = |x: Rational, p: Rational| Float::with_val(BITS, x).pow(Float::with_val(BITS, p));
        let distance = Rational::from(x - &self.at);
        let p = self.power(lane);
        let size = of(distance.clone().abs(), p.clone());
        let phase = if distance > 0 {
            Complex::with_val(BITS, 1)
        } else {
            let angle = Float::with_val(BITS, Constant::Pi) * Float::with_val(BITS, &p);
            let (sin, cos) = angle.sin_cos(Float::new(BITS));
            Complex::with_val(BITS, (cos, if above { sin } else { -sin }))
        };
        let singular = phase * size;
        let other = |p| Complex::with_val(BITS, &singular * of(Rational::from(x + 2), p));
        let f = [
            Complex::with_val(BITS, of(Rational::from(x + 1), q(1, 3))),
            Complex::with_val(BITS, of(Rational::from(3 - x), q(-2, 5)))
                * Complex::with_val(BITS, (1, 2)),
            other(q(1, 2)),
            other(q(-3, 4)),
        ];
        let t = &Self::mixing(x)[0];
        t.iter()
            .map(|row| {
                row.iter().zip(&f).fold(Complex::new(BITS), |sum, (t, f)| {
                    sum + Complex::with_val(BITS, f * Float::with_val(BITS, t))
                })
            })
            .collect()
    }

    /// Walls: the threshold, called "threshold", at `declared`, and the two other places.
    fn walls(&self, declared: &Rational, rising: bool) -> Vec<Wall> {
        let form = Atom::var(parameter()) - Atom::num(declared.clone());
        let wall = |name: &str, form| Wall {
            name: name.into(),
            form,
        };
        vec![
            wall("threshold", if rising { form } else { -form }),
            wall("one", Atom::var(parameter()) + Atom::num(1)),
            wall("two", Atom::var(parameter()) + Atom::num(2)),
            wall("three", Atom::var(parameter()) - Atom::num(3)),
        ]
    }

    fn source(&self, walls: Vec<Wall>) -> SampleSource {
        self.faulty(walls, 0)
    }

    /// Samples that have lost bits and say so.
    fn faulty(&self, walls: Vec<Wall>, lost_bits: u32) -> SampleSource {
        let entries = (0..N as u32).flat_map(|i| (0..N as u32).map(move |j| (i, j)));
        let pattern = BlockPattern::new(N, entries.collect()).unwrap();
        let system = self.clone();
        let sample =
            move |line: &Line, lanes: &LaneSet, x: &Rational, bits, out: &mut SampleValues| {
                let from = &line.from.0[&parameter()].0;
                let step = Rational::from(&line.to.0[&parameter()].0 - from);
                let place = Rational::from(&step * x) + from;
                for (lane, value) in lanes.values.iter().enumerate() {
                    let Some(matrix) = system.matrix(&place, value) else {
                        return Ok(SampleReport {
                            pole: true,
                            ..Default::default()
                        });
                    };
                    for (entry, value) in matrix.iter().flatten().enumerate() {
                        let mut value = Float::with_val(bits, Rational::from(value * &step));
                        if lost_bits > 0 {
                            let sign =
                                (place.to_f64().to_bits() ^ (37 * entry as u64)).count_ones() % 2;
                            let error = Float::with_val(bits, f64::from(sign) * 2.0 - 1.0);
                            value *= (error >> (bits - lost_bits)) + 1u32;
                        }
                        out.set_real(entry, lane, &value)?;
                    }
                }
                Ok(SampleReport {
                    lost_bits,
                    ..Default::default()
                })
            };
        SampleSource::new(
            format!("passing {} {}", self.at, self.whole),
            pattern,
            walls,
            sample,
        )
    }

    fn start(
        &self,
        source: &SampleSource,
        lanes: &LaneSet,
        above: bool,
        digits: u32,
    ) -> LaneBoundary {
        let values = lanes
            .values
            .iter()
            .map(|lane| self.exact(&Rational::new(), lane, above));
        LaneBoundary::supplied(source, point(0), lanes.clone(), values.collect(), digits)
    }
}

fn passing(at: Rational) -> Passing {
    Passing {
        at,
        whole: 2,
        logarithm: false,
    }
}

fn crossing(lanes: &LaneSet, order: u32, above: bool) -> Crossing {
    Crossing {
        wall: "threshold".into(),
        power: lanes
            .values
            .iter()
            .map(|lane| Rational::from(lane * -2))
            .collect(),
        order,
        above,
        least_digits: None,
        other_places: true,
    }
}

fn over(
    source: &SampleSource,
    start: &LaneBoundary,
    crossing: &Crossing,
    options: &CollocationOptions,
) -> Result<Crossed> {
    cross(
        source,
        start,
        &point(1),
        crossing,
        options,
        &RunContext::default(),
    )
}

/// Largest error over the largest value, and largest true over stated error.
fn errors(system: &Passing, result: &Crossed, above: bool) -> (f64, f64) {
    let (mut worst, mut ratio) = (0.0_f64, 0.0_f64);
    for (lane, value) in result.boundary.lanes.values.iter().enumerate() {
        let exact = system.exact(&q(1, 1), value, above);
        let largest = exact
            .iter()
            .map(|x| x.clone().abs().real().to_f64())
            .fold(0.0, f64::max);
        for (c, exact) in exact.iter().enumerate() {
            let error = difference(&result.boundary.values[lane][c], exact);
            worst = worst.max(error / largest);
            ratio = ratio.max(error / result.boundary.errors[lane][c]);
        }
    }
    (worst, ratio)
}

#[test]
fn both_sides_of_the_threshold_have_their_exact_values() {
    // Nine lanes: one more than are solved together.
    for (digits, count, order) in [(16, 9, 1), (26, 2, 0), (40, 1, 2)] {
        let lanes = lanes(count);
        for (at, above) in [(q(3, 8), true), (q(3, 8), false), (q(5, 6), true)] {
            let system = passing(at);
            let source = system.source(system.walls(&system.at, true));
            let start = system.start(&source, &lanes, above, 60);
            let result = over(
                &source,
                &start,
                &crossing(&lanes, order, above),
                &options(digits),
            )
            .unwrap();
            let (worst, ratio) = errors(&system, &result, above);
            println!(
                "{digits} digits, order {order}: {worst:.1e}, true/stated {ratio:.1e}, {:?}",
                result.report
            );
            assert!(
                result.report.target_met && worst < 10_f64.powi(-(digits as i32)) && ratio <= FAIR
            );
            assert!(result.report.second > 0.01);
        }
    }
}

#[test]
fn the_side_belongs_to_the_form_and_not_to_the_way() {
    // The same solution, once with a form that falls along the way.
    let (system, lanes) = (passing(q(2, 5)), lanes(2));
    let source = system.source(system.walls(&system.at, false));
    let start = system.start(&source, &lanes, true, 60);
    let found = meetings(&source, &point(0), &point(1)).unwrap();
    assert_eq!(
        (found.len(), &found[0].at, found[0].rising),
        (1, &q(2, 5), false)
    );
    let result = over(&source, &start, &crossing(&lanes, 1, false), &options(20)).unwrap();
    assert!(errors(&system, &result, true).0 < 1e-20);
}

#[test]
fn the_other_side_gives_the_other_function_without_a_word() {
    // Nothing in the samples knows the side: this documents that the caller has to.
    let (system, lanes) = (passing(q(3, 8)), lanes(2));
    let source = system.source(system.walls(&system.at, true));
    let start = system.start(&source, &lanes, true, 60);
    let result = over(&source, &start, &crossing(&lanes, 1, false), &options(16)).unwrap();
    let (worst, ratio) = errors(&system, &result, true);
    assert!(
        result.report.target_met && worst > 1e-3 && ratio > 1e10,
        "{worst:e} {ratio:e}"
    );
}

/// The way must be given up, for the accuracy or because the conditions do not fix the parts.
fn given_up(result: Result<Crossed>) {
    match result {
        Err(Error::Accuracy(why) | Error::Numerical(why)) => println!("{why}"),
        other => panic!("{:?}", other.map(|r| r.report)),
    }
}

#[test]
fn a_wrong_exponent_is_refused() {
    let (system, lanes) = (passing(q(3, 8)), lanes(2));
    let source = system.source(system.walls(&system.at, true));
    let start = system.start(&source, &lanes, true, 60);
    for factor in [q(-4, 1), q(-1, 1), q(2, 1), q(-2001, 1000)] {
        let mut wrong = crossing(&lanes, 1, true);
        wrong.power = lanes
            .values
            .iter()
            .map(|lane| Rational::from(lane * &factor))
            .collect();
        given_up(over(&source, &start, &wrong, &options(16)));
    }
}

#[test]
fn an_order_that_is_too_low_is_refused_and_a_higher_one_is_not() {
    let system = Passing {
        whole: -1,
        ..passing(q(3, 8))
    };
    let lanes = lanes(2);
    let source = system.source(system.walls(&system.at, true));
    let start = system.start(&source, &lanes, true, 60);
    given_up(over(
        &source,
        &start,
        &crossing(&lanes, 0, true),
        &options(16),
    ));
    for order in [1, 3] {
        let result = over(
            &source,
            &start,
            &crossing(&lanes, order, true),
            &options(16),
        )
        .unwrap();
        assert!(errors(&system, &result, true).0 < 1e-15);
    }
}

#[test]
fn a_wrong_place_and_a_logarithm_are_refused() {
    let lanes = lanes(2);
    let system = passing(q(3, 8));
    let source = system.source(system.walls(&q(2, 5), true));
    let start = system.start(&source, &lanes, true, 60);
    given_up(over(
        &source,
        &start,
        &crossing(&lanes, 1, true),
        &options(16),
    ));
    let system = Passing {
        logarithm: true,
        ..system
    };
    let source = system.source(system.walls(&system.at, true));
    let start = system.start(&source, &lanes, true, 60);
    given_up(over(
        &source,
        &start,
        &crossing(&lanes, 1, true),
        &options(16),
    ));
}

#[test]
fn near_walls_divide_the_way() {
    // A pair of declared zeros at a distance of 1/20 on each side of the threshold.
    let (system, lanes) = (passing(q(1, 2)), lanes(2));
    let mut walls = system.walls(&system.at, true);
    for place in [q(1, 8), q(7, 8)] {
        let form = (Atom::var(parameter()) - Atom::num(place)).pow(2) + Atom::num(q(1, 400));
        walls.push(Wall {
            name: "beside".into(),
            form,
        });
    }
    let source = system.source(walls);
    let start = system.start(&source, &lanes, true, 60);
    let result = over(&source, &start, &crossing(&lanes, 1, true), &options(20)).unwrap();
    println!("{:?}", result.report);
    assert!(result.report.cell.0 > 0.0 && result.report.cell.1 < 1.0);
    let (worst, ratio) = errors(&system, &result, true);
    assert!(worst < 1e-20 && ratio <= FAIR, "{worst:e} {ratio:e}");
}

#[test]
fn what_is_not_done_is_refused_before_a_sample() {
    let (system, lanes) = (passing(q(3, 8)), lanes(1));
    let source = system.source(system.walls(&system.at, true));
    let start = system.start(&source, &lanes, true, 60);
    let good = crossing(&lanes, 1, true);
    let refused = |crossing: &Crossing, target: &ExactPoint| {
        let result = cross(
            &source,
            &start,
            target,
            crossing,
            &options(16),
            &RunContext::default(),
        );
        assert!(
            matches!(result, Err(Error::InvalidInput(_))),
            "{:?}",
            result.map(|r| r.report)
        );
    };
    refused(
        &Crossing {
            power: vec![q(1, 1)],
            ..good.clone()
        },
        &point(1),
    );
    refused(
        &Crossing {
            power: vec![],
            ..good.clone()
        },
        &point(1),
    );
    refused(
        &Crossing {
            wall: "another".into(),
            ..good.clone()
        },
        &point(1),
    );
    refused(
        &Crossing {
            wall: "three".into(),
            ..good.clone()
        },
        &point(1),
    );
    refused(&good, &point(q(1, 4)));
    refused(
        &good,
        &ExactPoint([(parameter(), (q(1, 1), q(1, 7)))].into()),
    );
}

#[test]
fn stated_errors_cover_the_roundings_of_the_samples() {
    // Both solutions of a way have the same samples. With a threshold in the middle a node would
    // lie on it; the first version moved it by 2^-24 only and stated errors 700 times too small.
    let lanes = lanes(2);
    let mut worst = 0.0_f64;
    for place in [q(1, 2), q(47, 100), q(3, 8), q(1, 2) + q(1, 1 << 20)] {
        for near in [false, true] {
            for (digits, guard, lost) in [
                (12, 10, 0),
                (16, 10, 30),
                (20, 10, 0),
                (20, 40, 60),
                (26, 10, 20),
            ] {
                let system = passing(place.clone());
                let mut walls = system.walls(&system.at, true);
                if near {
                    for place in [q(0, 1), q(1, 1)] {
                        let form = (Atom::var(parameter()) - Atom::num(place)).pow(2)
                            + Atom::num(q(1, 200));
                        walls.push(Wall {
                            name: "beside".into(),
                            form,
                        });
                    }
                }
                let source = system.faulty(walls, lost);
                let start = system.start(&source, &lanes, true, 60);
                let options = CollocationOptions {
                    guard_digits: guard,
                    ..options(digits)
                };
                for other_places in [true, false] {
                    let crossing = Crossing {
                        other_places,
                        ..crossing(&lanes, 1, true)
                    };
                    let result = over(&source, &start, &crossing, &options).unwrap();
                    let (error, ratio) = errors(&system, &result, true);
                    println!(
                        "WHERE {place} near {near} digits {digits} guard {guard} lost {lost} other places {other_places}: {} points, {} bits, own {:.1e}, misfit {:.1e}, true {error:.1e}, true/stated {ratio:.1e}",
                        result.report.points,
                        result.report.working_bits,
                        result.report.own,
                        result.report.misfit
                    );
                    worst = worst.max(ratio);
                    assert!(error < 10_f64.powi(-(digits as i32)) * FAIR);
                }
            }
        }
    }
    assert!(worst <= FAIR, "{worst:e}");
}

#[test]
fn fewer_digits_are_given_on_demand_only_and_with_their_errors() {
    // So few points that the target cannot be met.
    let (system, lanes) = (passing(q(3, 8)), lanes(2));
    let source = system.source(system.walls(&system.at, true));
    let start = system.start(&source, &lanes, true, 60);
    let few = CollocationOptions {
        max_points: 30,
        ..options(26)
    };
    let strict = crossing(&lanes, 1, true);
    given_up(over(&source, &start, &strict, &few));
    let result = over(
        &source,
        &start,
        &Crossing {
            least_digits: Some(6),
            ..strict.clone()
        },
        &few,
    )
    .unwrap();
    let (error, ratio) = errors(&system, &result, true);
    println!("{error:.1e} {ratio:.1e} {:?}", result.report);
    assert!(!result.report.target_met && result.report.own < 1e-6 && ratio <= FAIR);
    // A wrong exponent does not get through by it.
    let mut wrong = Crossing {
        least_digits: Some(6),
        ..strict
    };
    wrong.power = lanes
        .values
        .iter()
        .map(|lane| Rational::from(lane * -4))
        .collect();
    given_up(over(&source, &start, &wrong, &options(16)));
}

/// A source that knows the zeros of its denominators, or says that it did not find them.
struct Knowing(SampleSource, Option<Vec<(Rational, Rational)>>);
struct KnowingLine<'a>(
    Box<dyn LineConnection + 'a>,
    Option<Vec<(Rational, Rational)>>,
);

impl ConnectionSource for Knowing {
    fn identity(&self) -> &str {
        self.0.identity()
    }
    fn dimension(&self) -> usize {
        self.0.dimension()
    }
    fn walls(&self) -> &[Wall] {
        self.0.walls()
    }
    fn on_line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<Box<dyn LineConnection + 'a>> {
        // The zeros are places of the variable.
        let from = &line.from.0[&parameter()].0;
        let width = Rational::from(&line.to.0[&parameter()].0 - from);
        let zeros = self.1.as_ref().map(|zeros| {
            let on_line = |z: &(Rational, Rational)| {
                let along = Rational::from(&z.0 - from) / &width;
                (along, Rational::from(&z.1 / &width))
            };
            zeros.iter().map(on_line).collect()
        });
        Ok(Box::new(KnowingLine(self.0.on_line(line, lanes)?, zeros)))
    }
}

impl LineConnection for KnowingLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        self.0.pattern()
    }
    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        self.1.clone()
    }
    fn has_denominators(&self) -> bool {
        true
    }
    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        self.0.sample(x, bits, out)
    }
}

#[test]
fn a_target_is_met_only_if_the_singular_points_next_to_the_way_are_known() {
    let (system, lanes) = (passing(q(3, 8)), lanes(2));
    let source = || system.source(system.walls(&system.at, true));
    let start = system.start(&source(), &lanes, true, 60);
    let strict = crossing(&lanes, 1, true);
    let silent = CollocationOptions {
        nothing_nearer: None,
        ..options(16)
    };
    let over = |source: &dyn ConnectionSource, options: &CollocationOptions| {
        let context = RunContext::default();
        cross(source, &start, &point(1), &strict, options, &context)
    };
    let state = |result: Result<Crossed>| {
        let result = result.unwrap();
        let (worst, ratio) = errors(&system, &result, true);
        assert!(worst < 1e-16 && ratio <= FAIR, "{worst:e} {ratio:e}");
        println!("{:?}", result.report);
        (result.report.close_poles, result.report.target_met)
    };
    // Nothing known, a statement, and a statement that the points do not test.
    let plain = source();
    assert_eq!(state(over(&plain, &silent)), (ClosePoles::NotTested, false));
    assert_eq!(
        state(over(&plain, &options(16))),
        (ClosePoles::Stated, true)
    );
    let close = CollocationOptions {
        nothing_nearer: Some(1e-6),
        ..options(16)
    };
    assert_eq!(state(over(&plain, &close)), (ClosePoles::NotTested, false));
    // All zeros known: the threshold itself and the far ones.
    let real = |x: Rational| (x, Rational::new());
    let mut zeros = vec![real(q(3, 8)), real(q(-1, 1)), real(q(-2, 1)), real(q(3, 1))];
    let known = |zeros: &[_]| Knowing(source(), Some(zeros.to_vec()));
    assert_eq!(
        state(over(&known(&zeros), &silent)),
        (ClosePoles::Tested, true)
    );
    let lost = Knowing(source(), None);
    assert_eq!(
        state(over(&lost, &silent)),
        (ClosePoles::ZerosNotFound, false)
    );
    // A pair that is stated, but not in the matrix, far from the threshold: the way is divided,
    // and the transport of the other part looks at the pair with samples of its own.
    let pair = |x: Rational| [q(1, 1_000_000), q(-1, 1_000_000)].map(|y| (x.clone(), y));
    let apart = known(&[zeros.clone(), pair(q(4, 5)).to_vec()].concat());
    let result = over(&apart, &silent).unwrap();
    assert!(result.report.cell.1 < 0.8 && result.added.is_none());
    assert_eq!(state(Ok(result)), (ClosePoles::Tested, true));
    // Next to the threshold no transport can do that, and the points do not resolve it.
    let hidden = known(&[zeros.clone(), pair(q(3, 8) + q(1, 1000)).to_vec()].concat());
    match over(&hidden, &silent) {
        Ok(result) => {
            println!("{:?}", result.report);
            assert!(!result.report.target_met);
            assert_eq!(result.report.close_poles, ClosePoles::NotTested);
        }
        Err(Error::Accuracy(why) | Error::Numerical(why)) => println!("{why}"),
        Err(other) => panic!("{other:?}"),
    }
    // A second singular point on the way, right behind the threshold.
    zeros.push(real(q(3, 8) + q(1, 1_000_000)));
    match over(&known(&zeros), &silent) {
        Err(Error::Unsupported(why)) => println!("{why}"),
        other => panic!("{:?}", other.map(|r| r.report)),
    }
}

#[test]
fn errors_of_the_start_are_carried_and_no_target_is_met_above_them() {
    // The crossing adds less than the target, but the start values are good to 10 digits only.
    let (system, lanes) = (passing(q(3, 8)), lanes(2));
    let source = system.source(system.walls(&system.at, true));
    let good = system.start(&source, &lanes, true, 60);
    let rough = system.start(&source, &lanes, true, 10);
    let strict = crossing(&lanes, 1, true);
    let exact = over(&source, &good, &strict, &options(16)).unwrap();
    let result = over(&source, &rough, &strict, &options(16)).unwrap();
    let report = &result.report;
    println!("{report:?}");
    assert!(exact.report.target_met && !report.target_met);
    assert!(report.own < 1e-16 && report.inherited > 1e-11 && report.total >= report.inherited);
    // The values do not depend on the stated errors, and what the crossing adds neither.
    assert_eq!(exact.boundary.values, result.boundary.values);
    let (added, errors) = (result.added.as_ref().unwrap(), &result.boundary.errors);
    for (added, errors) in added.iter().flatten().zip(errors.iter().flatten()) {
        assert!(*added < 1e-3 * errors);
    }
    // Start values moved by their errors change the end by what is stated, and by no less than
    // a hundredth of it.
    let mut largest = 0.0_f64;
    for signs in 0..1 << N {
        let mut moved = rough.clone();
        for (values, errors) in moved.values.iter_mut().zip(&rough.errors) {
            for (c, (value, error)) in values.iter_mut().zip(errors).enumerate() {
                *value += if signs >> c & 1 == 1 { *error } else { -error };
            }
        }
        let other = over(&source, &moved, &strict, &options(16)).unwrap();
        for lane in 0..lanes.values.len() {
            for (c, error) in errors[lane].iter().enumerate() {
                let (a, b) = (
                    &other.boundary.values[lane][c],
                    &result.boundary.values[lane][c],
                );
                largest = largest.max(difference(a, b) / error);
            }
        }
    }
    println!("moved start values: {largest:.2} of the stated error");
    assert!((0.01..=FAIR).contains(&largest), "{largest}");
}
