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
                let result = over(&source, &start, &crossing(&lanes, 1, true), &options).unwrap();
                let (error, ratio) = errors(&system, &result, true);
                println!(
                    "WHERE {place} near {near} digits {digits} guard {guard} lost {lost}: {} points, {} bits, own {:.1e}, misfit {:.1e}, true {error:.1e}, true/stated {ratio:.1e}",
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
