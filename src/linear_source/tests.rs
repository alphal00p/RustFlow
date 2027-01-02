//! Systems whose solution is known from an exact elimination that shares nothing
//! with the module, and planted faults.
mod surfaces;

use super::*;
use crate::RunContext;
use crate::collocation::{
    ClosePoles, CollocationOptions, ConnectionSource, ErrorGrowth, ExactPoint, LaneBoundary,
    LaneSet, Line, LineConnection, SampleReport, SampleValues, Shortfall, StartErrors,
    TabulatedSource, plan, transport,
};
use crate::wide;
use rug::{Complex, Float, ops::Pow};
use std::collections::BTreeMap;
use std::sync::Arc;
use symbolica::domains::rational::Q;
use symbolica::poly::PolyVariable;
use symbolica::prelude::symbol;

/// A polynomial in two variables and the parameter: exponents and factors.
type Terms = BTreeMap<[u16; 3], Rational>;

fn constant(value: i64) -> Terms {
    Terms::from([([0; 3], value.into())])
}

/// `value + a x + b y + c eps`
fn linear(value: i64, [a, b, c]: [i64; 3]) -> Terms {
    let all = [
        ([0; 3], value),
        ([1, 0, 0], a),
        ([0, 1, 0], b),
        ([0, 0, 1], c),
    ];
    let used = all.into_iter().filter(|term| term.1 != 0);
    used.map(|(powers, factor)| (powers, factor.into()))
        .collect()
}

fn add(sum: &mut Terms, other: &Terms) {
    for (powers, factor) in other {
        *sum.entry(*powers).or_default() += factor;
    }
    sum.retain(|_, factor| *factor != 0);
}

fn times(a: &Terms, b: &Terms) -> Terms {
    let mut out = Terms::new();
    for (p, f) in a {
        for (q, g) in b {
            let powers = std::array::from_fn(|i| p[i] + q[i]);
            add(&mut out, &Terms::from([(powers, Rational::from(f * g))]));
        }
    }
    out
}

fn value(terms: &Terms, at: &[Rational; 3]) -> Rational {
    let mut sum = Rational::new();
    for (powers, factor) in terms {
        let mut term = factor.clone();
        for (base, &power) in at.iter().zip(powers) {
            for _ in 0..power {
                term *= base;
            }
        }
        sum += term;
    }
    sum
}

/// A system with polynomial coefficients.
#[derive(Clone, Default)]
struct Example {
    rows: Vec<BTreeMap<u32, Terms>>,
    order: Vec<u32>,
    free: Vec<u32>,
    denominators: Vec<Terms>,
    /// By free unknown: variable, unknown, numerator.
    derivatives: Vec<Vec<(u32, u32, Terms)>>,
}

fn names() -> ([Symbol; 2], Symbol) {
    (
        [
            symbol!("linear_source_test::x"),
            symbol!("linear_source_test::y"),
        ],
        symbol!("linear_source_test::eps"),
    )
}

impl Example {
    fn system(&self) -> LinearSystem {
        let (variables, parameter) = names();
        let all = [variables[0], variables[1], parameter];
        let all: Arc<Vec<PolyVariable>> =
            Arc::new(all.into_iter().map(PolyVariable::Symbol).collect());
        let mut coefficients = vec![];
        let mut number = |terms: &Terms| {
            let mut polynomial = SystemPolynomial::new(&Q, None, all.clone());
            for (powers, factor) in terms {
                polynomial.append_monomial(factor.clone().into(), powers);
            }
            coefficients.push(polynomial);
            coefficients.len() as u32 - 1
        };
        let mut rows = vec![];
        for row in &self.rows {
            rows.push(
                row.iter()
                    .map(|(&unknown, c)| (unknown, number(c)))
                    .collect(),
            );
        }
        let denominators = self.denominators.iter().map(&mut number).collect();
        let mut derivatives = vec![];
        for row in &self.derivatives {
            let row = row
                .iter()
                .map(|(variable, unknown, numerator)| DerivativeTerm {
                    variable: *variable,
                    unknown: *unknown,
                    numerator: number(numerator),
                });
            derivatives.push(row.collect());
        }
        LinearSystem {
            variables: variables.to_vec(),
            parameter,
            coefficients,
            rows,
            order: self.order.clone(),
            free: self.free.clone(),
            derivatives: DerivativeRows {
                denominators,
                rows: derivatives,
            },
            walls: vec![Wall {
                name: "zero mass".into(),
                form: Atom::var(variables[0]),
            }],
        }
    }

    fn record(&self) -> SystemSource {
        SystemSource::record(&self.system(), &RecordOptions::default()).unwrap()
    }

    /// `words` in terms of the free unknowns by exact elimination in the plain
    /// order of the unknowns, the free ones as the lowest.
    fn reduce(&self, at: &[Rational; 3], words: &[Vec<(u32, Rational)>]) -> Vec<Vec<Rational>> {
        let rank = |unknown: u32| {
            let position = self.order.iter().position(|&u| u == unknown).unwrap();
            position + self.order.len() * usize::from(!self.free.contains(&unknown))
        };
        type Row = BTreeMap<usize, Rational>;
        let mut pivots: BTreeMap<usize, Row> = BTreeMap::new();
        let reduce = |mut row: Row, pivots: &BTreeMap<usize, Row>| {
            let mut done = Row::new();
            while let Some((rank, factor)) = row.pop_last() {
                match pivots.get(&rank) {
                    _ if factor == 0 => {}
                    None => {
                        done.insert(rank, factor);
                    }
                    Some(pivot) => {
                        for (&rank, value) in pivot {
                            *row.entry(rank).or_default() -= Rational::from(value * &factor);
                        }
                    }
                }
            }
            done
        };
        for row in &self.rows {
            let row = row
                .iter()
                .map(|(&unknown, c)| (rank(unknown), value(c, at)));
            let mut row = reduce(row.collect(), &pivots);
            if let Some((rank, factor)) = row.pop_last() {
                row.values_mut().for_each(|value| *value /= &factor);
                pivots.insert(rank, row);
            }
        }
        let free: Vec<usize> = self.free.iter().map(|&unknown| rank(unknown)).collect();
        let word = |word: &Vec<(u32, Rational)>| {
            let mut row = Row::new();
            for (unknown, factor) in word {
                *row.entry(rank(*unknown)).or_default() += factor;
            }
            let mut row = reduce(row, &pivots);
            let out = free.iter().map(|rank| row.remove(rank).unwrap_or_default());
            let out = out.collect();
            assert!(row.is_empty(), "the example does not reduce its words");
            out
        };
        words.iter().map(word).collect()
    }

    /// The matrix at `from + x step` for one value of the parameter.
    fn matrix(&self, [from, to]: &Way, x: &Rational, lane: &Rational) -> Vec<Vec<Rational>> {
        let step: [Rational; 2] = std::array::from_fn(|v| Rational::from(&to[v] - &from[v]));
        let [a, b] = std::array::from_fn(|v| Rational::from(&step[v] * x) + &from[v]);
        let at = [a, b, lane.clone()];
        let words = self.derivatives.iter().map(|row| {
            let term = |(variable, unknown, numerator): &(u32, u32, Terms)| {
                let v = *variable as usize;
                let factor = value(numerator, &at) / value(&self.denominators[v], &at);
                (*unknown, factor * &step[v])
            };
            row.iter().map(term).collect()
        });
        self.reduce(&at, &words.collect::<Vec<_>>())
    }
}

/// Start and end of a line.
type Way = [[Rational; 2]; 2];

fn way(numbers: [(i64, i64); 4]) -> Way {
    let [a, b, c, d] = numbers.map(Rational::from);
    [[a, b], [c, d]]
}

fn some_way() -> Way {
    way([(11, 7), (5, 3), (9, 4), (23, 6)])
}

fn point([x, y]: &[Rational; 2]) -> ExactPoint {
    let ([a, b], _) = names();
    ExactPoint::real([(a, x.clone()), (b, y.clone())])
}

fn line([from, to]: &Way) -> Line {
    Line {
        from: point(from),
        to: point(to),
    }
}

/// `count` lanes `1/q, -1/q, 2/q, ..`
fn lanes(count: i64, q: i64) -> LaneSet {
    let lane = |l: i64| Rational::from(((l / 2 + 1) * (1 - 2 * (l % 2)), q));
    LaneSet {
        parameter: names().1,
        values: (0..count).map(lane).collect(),
    }
}

/// One sample: `values[entry][lane]`.
fn sample(
    source: &SystemSource,
    way: &Way,
    lanes: &LaneSet,
    x: &Rational,
    bits: u32,
) -> Result<(SampleReport, Vec<Vec<Float>>)> {
    let on_line = source.on_line(&line(way), lanes)?;
    let entries = on_line.pattern().entries().len();
    let mut out = SampleValues::new(entries, lanes.values.len(), bits + 60)?;
    let report = on_line.sample(x, bits, &mut out)?;
    let lane = |entry: usize, lane: usize| out.get(entry, lane).into_real_imag().0;
    let row = |entry: usize| (0..lanes.values.len()).map(|l| lane(entry, l)).collect();
    Ok((report, (0..entries).map(row).collect()))
}

/// Bits to which a value agrees with the exact one; all if both are zero.
fn agreement(value: &Float, exact: &Float) -> u32 {
    if value.is_zero() && exact.is_zero() {
        return u32::MAX;
    }
    lengths::agreement(value, exact)
}

/// Good bits of the worst entry of a sample; of an entry that is zero, the bits
/// after the point that are zero. Entries outside the pattern must be zero.
fn good_bits(
    example: &Example,
    source: &SystemSource,
    way: &Way,
    lanes: &LaneSet,
    x: &Rational,
    values: &[Vec<Float>],
) -> u32 {
    let exact = lanes.values.iter().map(|lane| example.matrix(way, x, lane));
    worst_agreement(source, exact.collect(), values)
}

/// The same with the exact matrices of all lanes.
fn worst_agreement(
    source: &SystemSource,
    exact: Vec<Vec<Vec<Rational>>>,
    values: &[Vec<Float>],
) -> u32 {
    let mut worst = u32::MAX;
    for (l, mut exact) in exact.into_iter().enumerate() {
        for (&(row, column), value) in source.pattern.entries().iter().zip(values) {
            let exact = std::mem::take(&mut exact[row as usize][column as usize]);
            let exact = Float::with_val(2000, exact);
            worst = worst.min(match value[l].get_exp() {
                Some(size) if exact.is_zero() => size.min(0).unsigned_abs(),
                _ => agreement(&value[l], &exact),
            });
        }
        assert!(
            exact.iter().flatten().all(|value| *value == 0),
            "an entry is missing"
        );
    }
    worst
}

/// The one-loop integrals with three propagators `(k + q_i)^2 - m_i^2`, where
/// `m_1^2 = x`, `m_2^2 = y` and all other invariants are numbers. The equations
/// are those of integration by parts, for all integrals with up to `sum`
/// propagators and dots.
fn triangle(sum: u32) -> Example {
    let masses = [linear(0, [1, 0, 0]), linear(0, [0, 1, 0]), constant(2)];
    let invariants = [[0, 1, -3], [1, 0, 5], [-3, 5, 0]];
    let gram = |i: usize, j: usize| {
        let mut sum = constant(-invariants[i][j]);
        add(&mut sum, &masses[i]);
        add(&mut sum, &masses[j]);
        sum
    };
    let mut integrals = vec![];
    for total in 1..=sum + 1 {
        for a in 0..=total {
            for b in 0..=total - a {
                integrals.push([a, b, total - a - b]);
            }
        }
    }
    let lines = |a: &[u32; 3]| a.iter().filter(|&&a| a > 0).count();
    let total = |a: &[u32; 3]| a.iter().sum::<u32>();
    integrals.sort_by_key(|a| (lines(a), total(a), *a));
    let number = |a: &[u32; 3]| integrals.iter().position(|b| a == b).map(|n| n as u32);
    let mut out = Example {
        order: (0..integrals.len() as u32).collect(),
        denominators: vec![masses[0].clone(), masses[1].clone()],
        ..Default::default()
    };
    for a in integrals.iter().filter(|a| total(a) <= sum) {
        for j in (0..3).filter(|&j| a[j] > 0) {
            // d - sum_i a_i (1 + (D_j + Y_ij) / D_i)
            let mut row = BTreeMap::<u32, Terms>::new();
            let mut put = |a: [u32; 3], terms: Terms| {
                if let Some(number) = number(&a) {
                    add(row.entry(number).or_default(), &terms);
                }
            };
            put(*a, linear(4 - i64::from(total(a)), [0, 0, -2]));
            for i in 0..3 {
                let factor = constant(-i64::from(a[i]));
                let mut raised = *a;
                raised[i] += 1;
                put(raised, times(&factor, &gram(i, j)));
                raised[j] -= 1;
                put(raised, factor);
            }
            row.retain(|_, terms| !terms.is_empty());
            out.rows.push(row);
        }
    }
    for a in integrals.iter().filter(|a| a.iter().all(|&a| a < 2)) {
        out.free.push(number(a).unwrap());
        let mut derivative = vec![];
        for v in (0..2).filter(|&v| a[v] > 0) {
            let mut raised = *a;
            raised[v] += 1;
            derivative.push((v as u32, number(&raised).unwrap(), masses[v].clone()));
        }
        out.derivatives.push(derivative);
    }
    out
}

/// Equations with random polynomial coefficients. Before they are mixed, every
/// one expresses one unknown by lower ones, so the solution exists and is unique.
fn random_system(seed: u64, unknowns: u32) -> Example {
    const FREE: u32 = 4;
    let random = Random::new(seed);
    let mut count = 0;
    let mut integer = |below: u64| {
        count += 1;
        random.integer(&[count]) % below
    };
    let mut polynomial = || {
        let mut factor = || integer(19) as i64 - 9;
        let first = linear(factor(), [factor(), 0, factor()]);
        let mut out = times(&first, &linear(factor(), [0, factor(), 0]));
        add(&mut out, &constant(factor() * 10 + 5));
        out
    };
    let mut plain = vec![];
    for unknown in FREE..unknowns {
        let mut row = BTreeMap::from([(unknown, polynomial())]);
        for k in 0..4 {
            let lower = random.integer(&[u64::from(unknown), k, 1]) % u64::from(unknown);
            row.insert(lower as u32, polynomial());
        }
        plain.push(row);
    }
    let mut rows = vec![];
    for (index, row) in plain.iter().enumerate() {
        let mut mixed = BTreeMap::<u32, Terms>::new();
        let other = &plain[random.integer(&[index as u64, 2]) as usize % plain.len()];
        for (row, factor) in [(row, constant(7)), (other, linear(1, [1, 1, 1]))] {
            for (&unknown, terms) in row {
                add(mixed.entry(unknown).or_default(), &times(terms, &factor));
            }
        }
        mixed.retain(|_, terms| !terms.is_empty());
        rows.push(mixed);
    }
    let derivatives = (0..FREE).map(|row| {
        let term = |k: u32| {
            let unknown = random.integer(&[u64::from(row), u64::from(k), 3]) % u64::from(unknowns);
            (k % 2, unknown as u32, linear(1 + i64::from(k), [1, 0, 1]))
        };
        (0..3).map(term).collect()
    });
    Example {
        derivatives: derivatives.collect(),
        rows,
        order: (0..unknowns).collect(),
        free: (0..FREE).collect(),
        denominators: vec![linear(3, [1, 0, 0]), linear(1, [1, 1, 0])],
    }
}

#[test]
fn triangle_integrals_match_an_exact_elimination() {
    let example = triangle(5);
    let source = example.record();
    assert_eq!(source.report().dependent_free, Vec::<u32>::new());
    assert_eq!(source.dimension(), 7);
    let (way, lanes) = (some_way(), lanes(11, 601));
    for (x, bits) in [
        ((1, 2), 50),
        ((3, 7), 160),
        ((1, 1), 160),
        ((5, 9), 400),
        ((2, 9), 900),
    ] {
        let x = Rational::from(x);
        let (report, values) = sample(&source, &way, &lanes, &x, bits).unwrap();
        assert_eq!(report, SampleReport::default());
        let good = good_bits(&example, &source, &way, &lanes, &x, &values);
        assert!(good >= bits, "{good} bits instead of {bits}");
    }
    // The tadpole I with the squared mass x: dI/dx = (1 - eps) / x I.
    let x = Rational::from((1, 2));
    let mass = Rational::from(&way[0][0] + &way[1][0]) / 2;
    let step = Rational::from(&way[1][0] - &way[0][0]);
    let tadpole = example
        .free
        .iter()
        .position(|&u| example.order[u as usize] == 2)
        .unwrap();
    let (_, values) = sample(&source, &way, &lanes, &x, 100).unwrap();
    let entry = (tadpole as u32, tadpole as u32);
    let entry = source
        .pattern
        .entries()
        .iter()
        .position(|&e| e == entry)
        .unwrap();
    for (value, eps) in values[entry].iter().zip(&lanes.values) {
        let exact = Rational::from(1 - eps) / &mass * &step;
        assert!(agreement(value, &Float::with_val(300, exact)) >= 100);
    }
}

#[test]
fn random_systems_give_their_solution() {
    for seed in 0..6 {
        let example = random_system(seed, 40);
        let source = SystemSource::record(
            &example.system(),
            &RecordOptions {
                seed,
                ..Default::default()
            },
        )
        .unwrap();
        let (way, lanes) = (some_way(), lanes(8, 2003));
        for (x, bits) in [((1, 3), 160), ((17, 19), 300)] {
            let x = Rational::from(x);
            let (report, values) = sample(&source, &way, &lanes, &x, bits).unwrap();
            assert_eq!(report, SampleReport::default());
            let good = good_bits(&example, &source, &way, &lanes, &x, &values);
            assert!(good >= bits, "{good} bits instead of {bits}");
        }
    }
}

/// Values of all lanes as text, to compare every bit.
fn bits_of_all(values: &[Vec<Float>]) -> Vec<String> {
    let values = values.iter().flatten();
    values
        .map(|value| value.to_string_radix(16, None))
        .collect()
}

#[test]
fn groups_threads_and_instructions_do_not_change_a_bit() {
    let source = random_system(1, 24).record();
    let (way, lanes) = (some_way(), lanes(19, 601));
    let xs: Vec<Rational> = (1..9).map(|k| Rational::from((k, 11))).collect();
    let alone: Vec<_> = xs
        .iter()
        .map(|x| bits_of_all(&sample(&source, &way, &lanes, x, 200).unwrap().1))
        .collect();
    // Four threads that share one line.
    let on_line = source.on_line(&line(&way), &lanes).unwrap();
    let entries = on_line.pattern().entries().len();
    let read = |x: &Rational| {
        let mut out = SampleValues::new(entries, 19, 260).unwrap();
        on_line.sample(x, 200, &mut out).unwrap();
        let lane = |entry: usize, lane: usize| out.get(entry, lane).into_real_imag().0;
        let row = |entry: usize| (0..19).map(|l| lane(entry, l)).collect();
        bits_of_all(&(0..entries).map(row).collect::<Vec<_>>())
    };
    std::thread::scope(|scope| {
        let threads: Vec<_> = (0..4)
            .map(|t| {
                let (xs, alone, read) = (&xs, &alone, &read);
                scope.spawn(move || {
                    for k in 0..2 * xs.len() {
                        let k = (k * (2 * t + 1) + t) % xs.len();
                        assert_eq!(read(&xs[k]), alone[k]);
                    }
                })
            })
            .collect();
        threads
            .into_iter()
            .for_each(|thread| thread.join().unwrap());
    });
    // With the instructions of every processor, for every number of limbs.
    for limbs in 3..=lengths::MOST {
        let all = wide::Way::all().into_iter().map(|vectors| {
            let mut one = source.line(&line(&way), &lanes).unwrap();
            one.plan.way = vectors;
            let values = lengths::rounded(&one.values(&xs[3]).unwrap(), limbs);
            [None, Some(100)].map(|disturbed| {
                let table = one.plan.table(limbs, disturbed, &values);
                (table.pivots, bits_of_all(&[table.values]))
            })
        });
        let all: Vec<_> = all.collect();
        for other in &all {
            assert_eq!(&all[0], other, "{limbs} limbs");
        }
        assert_ne!(all[0][0].1, all[0][1].1, "nothing was disturbed");
    }
    // Limbs and ordinary numbers name the same pivots.
    let one = source.line(&line(&way), &lanes).unwrap();
    let values = lengths::rounded(&one.values(&xs[3]).unwrap(), lengths::MOST + 1);
    let limbs = one.plan.table(lengths::MOST, None, &values);
    let floats = one.plan.table(lengths::MOST + 1, None, &values);
    assert!(floats.has_pivots_of(&limbs, 45) && limbs.has_pivots_of(&floats, 45));
}

#[test]
fn points_together_give_the_bits_of_single_points() {
    // A pivot vanishes at 1/2 on the first line, a denominator on the second.
    let source = with_a_pole().record();
    let ways = [
        way([(2, 1), (1, 1), (3, 1), (2, 1)]),
        way([(2, 1), (1, 1), (2, 1), (-1, 1)]),
    ];
    let near = |k: i32| Rational::from((1, 2)) + (Rational::from(1) >> k);
    let mut xs: Vec<Rational> = vec![Rational::from((1, 2))];
    xs.extend((1..8).map(|k| Rational::from((k, 9))));
    xs.extend([near(1), near(20), near(300), near(60)]);
    for (count, way) in [1, 1, 3, 4, 4, 3, 8, 8, 11, 13]
        .into_iter()
        .zip(ways.iter().cycle())
    {
        let lanes = lanes(count, 601);
        let line = source.line(&line(way), &lanes).unwrap();
        let together = match count {
            1 => 8,
            3 | 4 | 11 => 2,
            _ => 1,
        };
        assert_eq!(line.plan.points_together(), together);
        let entries = line.pattern().entries().len();
        let read = |out: &SampleValues| -> Vec<Complex> {
            let all = (0..entries).flat_map(|e| (0..lanes.values.len()).map(move |l| (e, l)));
            all.map(|(entry, lane)| out.get(entry, lane)).collect()
        };
        let empty = || SampleValues::new(entries, lanes.values.len(), 220).unwrap();
        let single = |x: &Rational| {
            let mut out = empty();
            let report = line.sample(x, 160, &mut out).unwrap();
            (report, read(&out))
        };
        let single: Vec<_> = xs.iter().map(single).collect();
        assert!(single[0].0.pole);
        for (size, threads) in [(1, 1), (3, 1), (3, 2), (8, 1), (8, 3), (12, 1), (12, 5)] {
            let context = RunContext::default();
            for (xs, single) in xs.chunks(size).zip(single.chunks(size)) {
                let mut out = vec![empty(); xs.len()];
                let reports = line.sample_many(xs, 160, threads, &context, &mut out);
                for ((report, out), (one, values)) in reports.unwrap().iter().zip(&out).zip(single)
                {
                    assert_eq!(report, one);
                    assert!(
                        report.pole || read(out) == *values,
                        "{count} lanes, {size} points"
                    );
                }
            }
            context.cancellation.cancel();
            let mut out = vec![empty(); xs.len()];
            assert!(
                line.sample_many(&xs, 160, threads, &context, &mut out)
                    .is_err()
            );
        }
    }
}

#[test]
fn lanes_of_several_points_in_one_vector_are_exact() {
    // One, two and four lanes do not fill a vector: two, four or eight points share it.
    // Expected: the exact matrix to all requested bits at every point.
    for (count, seed) in [(1, 3), (2, 4), (4, 5), (4, 6)] {
        let (example, way) = (random_system(seed, 40), some_way());
        let (source, lanes) = (example.record(), lanes(count, 2003));
        let on_line = source.on_line(&line(&way), &lanes).unwrap();
        let entries = on_line.pattern().entries().len();
        let xs: Vec<_> = (1..14).map(|k| Rational::from((k * k, 173))).collect();
        for bits in [60, 200] {
            let empty = SampleValues::new(entries, lanes.values.len(), bits + 60).unwrap();
            let mut out = vec![empty; xs.len()];
            let context = RunContext::default();
            let reports = on_line
                .sample_many(&xs, bits, 1, &context, &mut out)
                .unwrap();
            assert!(reports.iter().all(|report| !report.pole));
            for (x, out) in xs.iter().zip(&out) {
                let exact = lanes
                    .values
                    .iter()
                    .map(|lane| example.matrix(&way, x, lane));
                let lane = |entry: usize, lane: usize| out.get(entry, lane).into_real_imag().0;
                let row = |entry: usize| (0..lanes.values.len()).map(|l| lane(entry, l)).collect();
                let values: Vec<Vec<Float>> = (0..entries).map(row).collect();
                let good = worst_agreement(&source, exact.collect(), &values);
                assert!(good >= bits, "{count} lanes, {bits} bits: {good}");
            }
        }
    }
}

#[test]
fn a_lane_that_needs_a_larger_unit_does_not_change_the_others() {
    // The derivative is sum_k I_k with I_k = q_k I_0 / p_k, about 5 I_0. The
    // sum outgrows its unit late in every lane, and at once in the first one,
    // where one p_k is small.
    const TERMS: u32 = 2800;
    let row = |k: u32| {
        let (p, q) = if k == 40 {
            (linear(-999, [0, 0, 601_000]), constant(2000))
        } else {
            let k = i64::from(k);
            let about = linear(7 + k % 5, [1, 0, k % 3]);
            let (p, mut q) = (about.clone(), times(&about, &constant(5)));
            add(&mut q, &linear(k % 7, [0, 0, 1]));
            (p, q)
        };
        BTreeMap::from([(k, p), (0, times(&q, &constant(-1)))])
    };
    let example = Example {
        rows: (1..=TERMS).map(row).collect(),
        order: (0..=TERMS).collect(),
        free: vec![0],
        denominators: vec![constant(1), constant(1)],
        derivatives: vec![(1..=TERMS).map(|k| (0, k, constant(1))).collect()],
    };
    let source = example.record();
    let (way, all, x) = (some_way(), lanes(8, 601), Rational::from((3, 7)));
    let (_, values) = sample(&source, &way, &all, &x, 120).unwrap();
    assert!(good_bits(&example, &source, &way, &all, &x, &values) >= 120);
    // All bits of the replay: a sample is rounded.
    let replay = |lanes: &LaneSet| {
        let line = source.line(&line(&way), lanes).unwrap();
        let values = lengths::rounded(&line.values(&x).unwrap(), 4);
        line.plan.table(4, None, &values).values
    };
    let together = replay(&all);
    for lane in [0, 1, 6] {
        let mut one = all.clone();
        one.values = vec![all.values[lane].clone()];
        assert_eq!(together[lane], replay(&one)[0], "lane {lane}");
    }
}

#[test]
fn every_lane_belongs_to_its_value() {
    let example = triangle(4);
    let source = example.record();
    let (way, lanes) = (some_way(), lanes(10, 601));
    let x = Rational::from((2, 5));
    let (_, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
    assert!(good_bits(&example, &source, &way, &lanes, &x, &values) >= 160);
    let mut turned = lanes.clone();
    turned.values.reverse();
    let (_, other) = sample(&source, &way, &turned, &x, 160).unwrap();
    for (row, other) in values.iter().zip(&other) {
        for (value, other) in row.iter().zip(other.iter().rev()) {
            assert!(agreement(value, other) >= 160);
        }
    }
    // Two lanes in the wrong order are far off.
    let mut wrong = values;
    wrong.iter_mut().for_each(|row| row.swap(2, 9));
    assert!(good_bits(&example, &source, &way, &lanes, &x, &wrong) < 12);
}

#[test]
fn a_wrong_mark_is_seen() {
    let source = random_system(3, 40).record();
    let way = some_way();
    let (at, lane) = (point(&way[0]), Rational::from((1, 601)));
    source.control(&at, &lane).unwrap();
    let program = &source.stored.program;
    let moving: Vec<usize> = (0..program.pivots)
        .filter(|&row| !program.fixed[row])
        .collect();
    assert!(moving.len() > 10);
    for row in moving {
        // A fixed row needs fixed rows only.
        let mut marked = source.clone();
        let mut open = vec![row as u32];
        while let Some(row) = open.pop() {
            if !std::mem::replace(&mut marked.stored.program.fixed[row as usize], true) {
                open.extend(program.steps.get(row as usize));
            }
        }
        assert!(marked.control(&at, &lane).is_err(), "row {row}");
        assert!(marked.on_line(&line(&way), &lanes(8, 601)).is_err());
    }
}

#[test]
fn an_equation_reduces_an_unknown_below_a_free_one() {
    // u3 = (x + 2) u1 + u0 is the only equation for u1, and u3 is free.
    let mut example = Example {
        rows: vec![
            BTreeMap::from([
                (3, constant(1)),
                (1, linear(-2, [-1, 0, 0])),
                (0, constant(-1)),
            ]),
            BTreeMap::from([
                (2, constant(1)),
                (1, linear(0, [0, 1, 0])),
                (0, linear(0, [0, 0, 1])),
            ]),
        ],
        order: vec![0, 1, 2, 3],
        free: vec![0, 3],
        denominators: vec![linear(3, [1, 0, 0]), linear(1, [1, 1, 0])],
        derivatives: vec![vec![(0, 2, constant(1))], vec![(1, 1, constant(5))]],
    };
    let source = example.record();
    assert_eq!(source.report().dependent_free, Vec::<u32>::new());
    let (way, lanes, x) = (some_way(), lanes(8, 601), Rational::from((2, 5)));
    let (report, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
    assert_eq!(report, SampleReport::default());
    assert!(good_bits(&example, &source, &way, &lanes, &x, &values) >= 160);
    // With an equation for u1 the first one relates the free unknowns.
    example
        .rows
        .push(BTreeMap::from([(1, constant(1)), (0, constant(-3))]));
    assert_eq!(example.record().report().dependent_free, vec![3]);
}

#[test]
fn a_wrong_equation_shows_as_a_smaller_basis() {
    let mut example = triangle(5);
    let source = example.record();
    // There are more equations than needed: a wrong one contradicts the others.
    let row = example.rows.iter_mut().find(|row| row.len() > 5).unwrap();
    add(row.values_mut().next().unwrap(), &constant(1));
    match SystemSource::record(&example.system(), &RecordOptions::default()) {
        Ok(wrong) => {
            assert_ne!(wrong.report().dependent_free, Vec::<u32>::new());
            assert_ne!(wrong.identity(), source.identity());
        }
        Err(error) => assert!(matches!(error, Error::Reduction(_)), "{error}"),
    }
    // A step with a wrong row is seen by the control.
    let mut wrong = source.clone();
    let stored = &mut wrong.stored.program;
    let last = stored.terms.len() - 1;
    let mut steps: Vec<Vec<u32>> = (0..=last)
        .map(|row| stored.steps.get(row).to_vec())
        .collect();
    steps[last].pop();
    stored.steps = Default::default();
    steps.into_iter().for_each(|row| stored.steps.push(row));
    let at = point(&some_way()[0]);
    assert!(source.control(&at, &Rational::from((1, 9))).is_ok());
    assert!(wrong.control(&at, &Rational::from((1, 9))).is_err());
}

#[test]
fn the_identity_covers_everything_that_the_values_depend_on() {
    let system = triangle(4).system();
    let identity = |system: &LinearSystem, seed: u64| {
        let options = RecordOptions {
            seed,
            ..Default::default()
        };
        let source = SystemSource::record(system, &options).unwrap();
        source.identity().to_owned()
    };
    let first = identity(&system, 0);
    // The record is a choice of the way to the same values.
    assert_eq!(first, identity(&system, 5));
    let mut others = vec![first];
    let mut other = |change: &dyn Fn(&mut LinearSystem)| {
        let mut system = system.clone();
        change(&mut system);
        others.push(identity(&system, 0));
    };
    other(&|system| system.rows.swap(0, 1));
    other(&|system| system.free.swap(0, 1));
    other(&|system| system.order.swap(0, 1));
    other(&|system| system.derivatives.rows[3].pop().map(|_| ()).unwrap());
    other(&|system| system.walls[0].form = Atom::var(names().0[1]));
    other(&|system| {
        system.coefficients[0] = system.coefficients[0].clone() * &system.coefficients[1]
    });
    others.sort();
    others.dedup();
    assert_eq!(others.len(), 7);
}

#[test]
fn a_changed_file_is_refused() {
    let source = triangle(3).record();
    let bytes = source.to_bytes().unwrap();
    let read = SystemSource::from_bytes(&bytes).unwrap();
    assert_eq!(read.to_bytes().unwrap(), bytes);
    assert_eq!(
        (read.identity(), read.report()),
        (source.identity(), source.report())
    );
    let (way, lanes, x) = (some_way(), lanes(8, 601), Rational::from((1, 3)));
    let values = |source| bits_of_all(&sample(source, &way, &lanes, &x, 160).unwrap().1);
    assert_eq!(values(&source), values(&read));
    for index in (0..bytes.len())
        .step_by(bytes.len() / 200 + 1)
        .chain([bytes.len() - 1])
    {
        let mut changed = bytes.clone();
        changed[index] ^= 1 << (index % 8);
        let error = SystemSource::from_bytes(&changed).unwrap_err();
        assert!(matches!(error, Error::Cache(_)), "{error}");
    }
    for length in [0, 7, 39, 40, bytes.len() - 1] {
        assert!(SystemSource::from_bytes(&bytes[..length]).is_err());
    }
    // Consistent digest, but a number that refers to nothing.
    let mut wrong = source;
    wrong.stored.unknowns[0] = wrong.stored.dimension;
    assert!(SystemSource::from_bytes(&wrong.to_bytes().unwrap()).is_err());
}

/// The value of the first variable at one of the random points of the record.
fn recorded(seed: u64, which: u64) -> Rational {
    recorded_modulo(PRIME, seed, which)
}

fn recorded_modulo(prime: u64, seed: u64, which: u64) -> Rational {
    let field = Zp64::new(prime);
    let at = ModularPoint::random(&field, &Random::new(seed), 2, which, which);
    field.from_element(&at.point[0]).into()
}

/// A system of one derivative, `dI_0/dx = I_2`, with `I_2 = I_1 + f I_0`, where
/// `f` vanishes for the given values of `x`.
fn with_zeros(zeros: &[Rational]) -> Example {
    let mut hidden = constant(1);
    for zero in zeros {
        let factor = Terms::from([([1, 0, 0], 1.into()), ([0; 3], Rational::from(-zero))]);
        hidden = times(&hidden, &factor);
    }
    Example {
        rows: vec![BTreeMap::from([
            (2, constant(1)),
            (1, constant(-1)),
            (0, hidden),
        ])],
        order: vec![0, 1, 2],
        free: vec![0, 1],
        denominators: vec![constant(1), constant(1)],
        derivatives: vec![vec![(0, 2, constant(1))], vec![]],
    }
}

#[test]
fn an_entry_that_vanishes_at_the_recorded_points_only_is_seen() {
    let (way, lanes, x) = (some_way(), lanes(8, 601), Rational::from((1, 3)));
    // At one of the two points: the other one keeps the entry.
    for which in [0, 1] {
        let example = with_zeros(&[recorded(0, which)]);
        let source = example.record();
        assert_eq!(source.report().entries, 2);
        let (_, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
        assert!(good_bits(&example, &source, &way, &lanes, &x, &values) >= 160);
    }
    // At both: the control of the record at a third point sees it.
    let both = [recorded(0, 0), recorded(0, 1)];
    let record = |zeros: &[Rational], seed: u64| {
        let options = RecordOptions {
            seed,
            ..Default::default()
        };
        SystemSource::record(&with_zeros(zeros).system(), &options)
    };
    assert!(matches!(record(&both, 0), Err(Error::Numerical(_))));
    // Other random numbers do.
    assert_eq!(record(&both, 1).unwrap().report().entries, 2);
    // At the third point too, but modulo one of the two primes only.
    let [a, b] = both;
    let third = PRIMES.map(|prime| recorded_modulo(prime, 0, 2));
    for third in &third {
        let zeros = [a.clone(), b.clone(), third.clone()];
        assert!(matches!(record(&zeros, 0), Err(Error::Numerical(_))));
    }
    // Modulo both: the record passes, the control on every line sees it, also the
    // one on request.
    let [c, d] = third;
    let source = record(&[a, b, c, d], 0).unwrap();
    assert_eq!(source.report().entries, 1);
    assert!(matches!(
        source.on_line(&line(&way), &lanes),
        Err(Error::Numerical(_))
    ));
    assert!(source.control(&point(&way[0]), &lanes.values[0]).is_err());
}

/// `I_3 = I_1 / (x - 5/2)`, a pole for all lanes.
fn with_a_pole() -> Example {
    let pole = Terms::from([([1, 0, 0], 2.into()), ([0; 3], (-5).into())]);
    Example {
        rows: vec![
            BTreeMap::from([(3, pole.clone()), (1, constant(-2))]),
            BTreeMap::from([
                (2, linear(0, [1, 0, 0])),
                (3, linear(1, [0, 0, 1])),
                (0, constant(4)),
            ]),
        ],
        order: vec![0, 1, 2, 3],
        free: vec![0, 1],
        denominators: vec![constant(1), linear(0, [0, 1, 0])],
        derivatives: vec![vec![(0, 2, constant(1))], vec![(1, 3, constant(1))]],
    }
}

#[test]
fn poles_are_reported_and_points_near_them_are_accurate() {
    // x = 5/2 at the middle of the line.
    let example = with_a_pole();
    let source = example.record();
    let (way, lanes) = (way([(2, 1), (1, 1), (3, 1), (2, 1)]), lanes(8, 601));
    let at = |x: &Rational| sample(&source, &way, &lanes, x, 160).unwrap();
    assert!(at(&Rational::from((1, 2))).0.pole);
    for k in [3, 20, 60, 150, 300] {
        let distance = Rational::from((rug::Integer::from(1), rug::Integer::from(1) << k));
        let x = Rational::from((1, 2)) + distance;
        let (report, values) = at(&x);
        assert_eq!(report.lost_bits, 0, "2^-{k}");
        let good = good_bits(&example, &source, &way, &lanes, &x, &values);
        assert!(good >= 160 || report.pole && k > 200, "2^-{k}: {good} bits");
    }
    // The denominator of a derivative.
    let below = [[2, 1], [2, -1]].map(|point| point.map(Rational::from));
    assert!(
        sample(&source, &below, &lanes, &Rational::from((1, 2)), 160)
            .unwrap()
            .0
            .pole
    );
}

#[test]
fn rows_with_numbers_of_very_different_size_stay_accurate() {
    // Factors up to 2^(4 step) at random, or by unknown: then every pivot of
    // some unknowns is far smaller than the rest of its row, at every point.
    let random = Random::new(77);
    let at_random = |row: u64, unknown: u32| random.integer(&[row, u64::from(unknown)]) % 5;
    let by_unknown = |_: u64, unknown: u32| 4 - u64::from(unknown % 5);
    let sizes = [&at_random as &dyn Fn(u64, u32) -> u64, &by_unknown];
    // With the largest step the replay needs ordinary numbers.
    for (step, size) in [(14, 0), (14, 1), (31, 1), (180, 1)] {
        let mut example = random_system(5, 18);
        for (index, row) in example.rows.iter_mut().enumerate() {
            for (&unknown, terms) in row.iter_mut() {
                let factor =
                    Rational::from(1) << (step * sizes[size](index as u64, unknown) as i32);
                terms.values_mut().for_each(|value| *value *= &factor);
            }
        }
        let source = example.record();
        let (way, lanes) = (some_way(), lanes(8, 601));
        for (x, bits) in [((3, 8), 160), ((6, 7), 60)] {
            let x = Rational::from(x);
            let (report, values) = sample(&source, &way, &lanes, &x, bits).unwrap();
            assert!(!report.pole && report.lost_bits <= 8, "{report:?}");
            let good = good_bits(&example, &source, &way, &lanes, &x, &values);
            assert!(
                good.saturating_add(report.lost_bits) >= bits,
                "{good} bits instead of {bits}, step {step}"
            );
        }
    }
}

#[test]
fn words_are_reduced_at_one_point() {
    let example = triangle(5);
    let (way, lanes) = (some_way(), lanes(9, 601));
    let wanted: Vec<u32> = vec![20, 33, 34];
    let options = RecordOptions {
        words: wanted.clone(),
        ..Default::default()
    };
    let source = SystemSource::record(&example.system(), &options).unwrap();
    let each: Vec<Rational> = (0..9).map(|l| Rational::from((l - 4, 7))).collect();
    let free = example.free[2];
    // The last word is a free unknown only.
    let words = [
        Word(vec![
            (wanted[0], vec![Rational::from((2, 3))]),
            (free, vec![(-5).into()]),
        ]),
        Word(vec![(wanted[1], each.clone()), (wanted[2], vec![1.into()])]),
        Word(vec![(free, vec![3.into()])]),
    ];
    let rows = source
        .reduce_words(&point(&way[0]), &lanes, &words, 200)
        .unwrap();
    let rows: Vec<LaneRow> = rows.into_iter().map(|row| row.unwrap()).collect();
    for (l, lane) in lanes.values.iter().enumerate() {
        let at = [way[0][0].clone(), way[0][1].clone(), lane.clone()];
        let exact = words.iter().map(|word| {
            let factor = |v: &Vec<Rational>| v[l.min(v.len() - 1)].clone();
            word.0
                .iter()
                .map(|(unknown, v)| (*unknown, factor(v)))
                .collect()
        });
        let exact = example.reduce(&at, &exact.collect::<Vec<_>>());
        for (row, exact) in rows.iter().zip(exact) {
            for (value, exact) in row.values.iter().zip(exact) {
                assert!(agreement(&value[l], &Float::with_val(400, exact)) >= 200);
            }
        }
    }
    // A word that cancels: an integral minus its reduction.
    let one = LaneSet {
        values: vec![lanes.values[0].clone()],
        ..lanes.clone()
    };
    let at = [way[0][0].clone(), way[0][1].clone(), one.values[0].clone()];
    let row = example
        .reduce(&at, &[vec![(wanted[0], 1.into())]])
        .remove(0);
    let mut word = vec![(wanted[0], vec![Rational::from(1)])];
    word.extend(
        example
            .free
            .iter()
            .zip(row)
            .map(|(&free, value)| (free, vec![-value])),
    );
    let zero = source
        .reduce_words(&point(&way[0]), &one, &[Word(word)], 100)
        .unwrap();
    let zero = zero[0].as_ref().unwrap();
    assert!(zero.values.iter().flatten().all(|value| value.is_zero()));
}

/// The unknowns 2, 3 and 4 contain 5, 6 and 7, which no equation removes.
/// 5 and 6 are related, 8 is in no equation.
fn open_unknowns() -> Example {
    let equation = |terms: Vec<(u32, Terms)>| BTreeMap::from_iter(terms);
    Example {
        rows: vec![
            equation(vec![
                (2, linear(2, [0, 1, 0])),
                (5, linear(3, [1, 0, 0])),
                (0, linear(0, [1, 0, 1])),
            ]),
            equation(vec![
                (3, constant(1)),
                (6, linear(1, [0, 1, 1])),
                (1, linear(0, [1, 1, 0])),
            ]),
            equation(vec![
                (5, linear(1, [0, 0, 1])),
                (6, linear(0, [1, 0, 0])),
                (1, constant(-7)),
            ]),
            equation(vec![
                (4, linear(1, [1, 0, 0])),
                (7, linear(0, [0, 1, 0])),
                (0, constant(3)),
            ]),
        ],
        order: vec![0, 1, 8, 7, 6, 5, 4, 3, 2],
        free: vec![0, 1],
        denominators: vec![linear(3, [1, 0, 0]), linear(1, [1, 1, 0])],
        derivatives: vec![vec![(0, 1, constant(1))], vec![(1, 0, constant(5))]],
    }
}

#[test]
fn a_word_may_reduce_only_as_a_whole() {
    let example = open_unknowns();
    let options = RecordOptions {
        words: vec![2, 3, 4, 8],
        ..Default::default()
    };
    let source = SystemSource::record(&example.system(), &options).unwrap();
    // One of 5 and 6 is reduced to the other.
    let open = &source.report().open;
    assert!(*open == [5, 7, 8] || *open == [6, 7, 8], "{open:?}");
    let (way, lanes) = (some_way(), lanes(9, 601));
    let [x, y] = way[0].clone();
    let at = |lane: &Rational| [x.clone(), y.clone(), lane.clone()];
    // I_2 = -(x + 3) / (y + 2) I_5 + .. = x (x + 3) / ((y + 2) (eps + 1)) I_6 + ..
    // and I_3 = -(1 + y + eps) I_6 + ..
    let factor = |lane: &Rational| {
        let above = value(
            &times(&linear(0, [1, 0, 0]), &linear(3, [1, 0, 0])),
            &at(lane),
        );
        let below = times(&linear(2, [0, 1, 0]), &linear(1, [0, 0, 1]));
        above / value(&times(&below, &linear(1, [0, 1, 1])), &at(lane))
    };
    let whole = |change: &dyn Fn(usize, &mut Rational)| {
        let mut factors: Vec<Rational> = lanes.values.iter().map(factor).collect();
        for (lane, factor) in factors.iter_mut().enumerate() {
            change(lane, factor);
        }
        Word(vec![(2, vec![1.into()]), (3, factors), (0, vec![4.into()])])
    };
    let good = whole(&|_, _| {});
    let tiny = Rational::from((1, rug::Integer::from(10).pow(60)));
    let words = [
        good.clone(),
        // One factor is wrong by a tiny number, then in one lane only.
        whole(&|_, factor| *factor += &tiny),
        whole(&|lane, factor| {
            if lane == 8 {
                *factor += &tiny;
            }
        }),
        whole(&|lane, factor| {
            if lane == 0 {
                *factor += &tiny;
            }
        }),
        // Unknowns that the equations leave, that no equation contains, that the
        // record was not told, and that do not exist.
        Word(vec![(4, vec![1.into()])]),
        Word(vec![(1, vec![1.into()]), (8, vec![1.into()])]),
        Word(vec![(9, vec![1.into()])]),
        // A wrong number of factors.
        Word(vec![(2, vec![1.into(); 2])]),
        // Unknowns that cancel by themselves.
        Word(vec![
            (4, vec![1.into()]),
            (0, vec![2.into()]),
            (4, vec![(-1).into()]),
        ]),
        good,
    ];
    let rows = source
        .reduce_words(&point(&way[0]), &lanes, &words, 200)
        .unwrap();
    let refused = |row: &Result<LaneRow>| match row {
        Ok(_) => "given",
        Err(Error::Reduction(_)) => "does not reduce",
        Err(Error::InvalidInput(_)) => "not known",
        Err(_) => "other",
    };
    let expected = [
        "given",
        "does not reduce",
        "does not reduce",
        "does not reduce",
        "does not reduce",
        "does not reduce",
        "not known",
        "not known",
        "given",
        "given",
    ];
    assert_eq!(rows.iter().map(refused).collect::<Vec<_>>(), expected);
    let given: Vec<(usize, &LaneRow)> = rows
        .iter()
        .enumerate()
        .filter_map(|(word, row)| Some((word, row.as_ref().ok()?)))
        .collect();
    for (l, lane) in lanes.values.iter().enumerate() {
        for (word, row) in &given {
            let word = words[*word].0.iter();
            let word = word.map(|(unknown, v)| (*unknown, v[l.min(v.len() - 1)].clone()));
            // This elimination stops if anything else than free unknowns is left.
            let exact = example.reduce(&at(lane), &[word.collect()]).remove(0);
            for (value, exact) in row.values.iter().zip(exact) {
                assert!(agreement(&value[l], &Float::with_val(400, exact)) >= 200);
            }
        }
    }
    // The samples of the matrix do not see the open unknowns.
    let x = Rational::from((2, 5));
    let (_, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
    assert!(good_bits(&example, &source, &way, &lanes, &x, &values) >= 160);
    let read = SystemSource::from_bytes(&source.to_bytes().unwrap()).unwrap();
    assert_eq!(read.stored, source.stored);
}

#[test]
fn unknowns_that_only_the_derivatives_need_are_refused_in_words() {
    // 4 cancels in the derivative, and the record forgets it.
    let (a, b) = (linear(1, [1, 0, 1]), linear(2, [0, 1, 0]));
    let example = Example {
        rows: vec![
            BTreeMap::from([(2, constant(1)), (4, a.clone()), (0, constant(3))]),
            BTreeMap::from([(3, constant(1)), (4, b.clone()), (1, linear(0, [1, 0, 0]))]),
        ],
        order: vec![0, 1, 4, 3, 2],
        free: vec![0, 1],
        denominators: vec![linear(3, [1, 0, 0]), linear(1, [1, 1, 0])],
        derivatives: vec![
            vec![(0, 2, b.clone()), (0, 3, times(&a, &constant(-1)))],
            vec![(1, 0, constant(5))],
        ],
    };
    let (way, lanes) = (some_way(), lanes(1, 601));
    let at = [
        way[0][0].clone(),
        way[0][1].clone(),
        lanes.values[0].clone(),
    ];
    let pair = [(2, value(&b, &at)), (3, -value(&a, &at))];
    let words = [vec![(2, 1.into())], vec![(3, 1.into())], pair.to_vec()];
    let words = words.map(|word: Vec<(u32, Rational)>| {
        Word(
            word.into_iter()
                .map(|(u, factor)| (u, vec![factor]))
                .collect(),
        )
    });
    let reduce = |words_of_the_record: Vec<u32>| {
        let options = RecordOptions {
            words: words_of_the_record,
            ..Default::default()
        };
        let source = SystemSource::record(&example.system(), &options).unwrap();
        source
            .reduce_words(&point(&way[0]), &lanes, &words, 200)
            .unwrap()
    };
    for row in reduce(vec![]) {
        assert!(matches!(row, Err(Error::InvalidInput(_))));
    }
    let rows = reduce(vec![2, 3]);
    assert!(matches!(rows[0], Err(Error::Reduction(_))));
    assert!(matches!(rows[1], Err(Error::Reduction(_))));
    let exact = example.reduce(&at, &[pair.to_vec()]).remove(0);
    for (value, exact) in rows[2].as_ref().unwrap().values.iter().zip(exact) {
        assert!(agreement(&value[0], &Float::with_val(400, exact)) >= 200);
    }
}

#[test]
fn an_unknown_that_a_word_needs_and_that_was_left_out_is_seen() {
    let example = open_unknowns();
    let options = RecordOptions {
        words: vec![2, 3],
        ..Default::default()
    };
    let source = SystemSource::record(&example.system(), &options).unwrap();
    let word = Word(vec![(2, vec![1.into()])]);
    let reduce = |source: &SystemSource| {
        source.reduce_words(
            &point(&some_way()[0]),
            &lanes(8, 601),
            std::slice::from_ref(&word),
            100,
        )
    };
    assert!(reduce(&source).unwrap()[0].is_err());
    // The same record without the entries of the open unknown.
    let mut wrong = source.clone();
    let program = &mut wrong.stored.program;
    let open = (program.pivots + program.free) as u32;
    let entries: Vec<Vec<u32>> = (0..program.entries.len())
        .map(|row| program.entries.get(row).to_vec())
        .collect();
    program.entries = Default::default();
    for row in entries {
        let kept = row.into_iter().filter(|&column| column < open);
        program.entries.push(kept);
    }
    assert!(matches!(reduce(&wrong), Err(Error::Numerical(_))));
}

#[test]
fn unusable_systems_and_points_are_refused() {
    let example = triangle(4);
    let system = example.system();
    let refused = |change: &dyn Fn(&mut LinearSystem)| {
        let mut system = system.clone();
        change(&mut system);
        SystemSource::record(&system, &RecordOptions::default()).unwrap_err()
    };
    let invalid: [&dyn Fn(&mut LinearSystem); 7] = [
        &|system| system.order[1] = 0,
        &|system| system.rows[0][0].1 = 1_000_000,
        &|system| system.rows[0][0].0 = 1_000_000,
        &|system| system.free.push(0),
        &|system| system.parameter = system.variables[0],
        &|system| system.variables.truncate(1),
        &|system| system.derivatives.denominators.truncate(1),
    ];
    for change in invalid {
        let error = refused(change);
        assert!(matches!(error, Error::InvalidInput(_)), "{error}");
    }
    // Too few equations.
    let error = refused(&|system| system.rows.truncate(3));
    assert!(matches!(error, Error::Reduction(_)), "{error}");
    let source = example.record();
    let (way, lanes) = (some_way(), lanes(8, 601));
    let mut complex = line(&way);
    complex
        .to
        .0
        .values_mut()
        .for_each(|value| value.1 = 1.into());
    let error = source.reduce_words(&complex.to, &lanes, &[], 50);
    let error = error.err().unwrap();
    assert!(matches!(error, Error::Unsupported(_)), "{error}");
    let mut other = lanes;
    other.parameter = names().0[0];
    assert!(source.on_line(&line(&way), &other).is_err());
}

#[test]
fn a_fault_of_the_arithmetic_is_seen_by_the_second_one() {
    let source = triangle(4).record();
    let (way, lanes) = (some_way(), lanes(8, 601));
    let x = Rational::from((1, 3));
    let on_line = source.line(&line(&way), &lanes).unwrap();
    let mut out = SampleValues::new(on_line.pattern().entries().len(), 8, 200).unwrap();
    on_line.sample(&x, 100, &mut out).unwrap();
    // Rows that were formed once for the line hold other numbers than they
    // should: all lengths of the limbs agree on wrong values.
    let mut faulty = source.line(&line(&way), &lanes).unwrap();
    let values = lengths::rounded(&faulty.values(&x).unwrap(), lengths::MOST);
    for limbs in 3..=lengths::MOST {
        for disturbed in [None, Some(100)] {
            assert!(faulty.plan.table(limbs, disturbed, &values).usable());
        }
        let entries = faulty.pattern().entries().len();
        let mut all = SampleValues::new(entries, 8, 700).unwrap();
        faulty.plan.carried(limbs, &values, &faulty.zero, &mut all);
    }
    for (_, values) in &mut faulty.plan.fixed {
        values
            .iter_mut()
            .for_each(|value| *value *= Rational::from((1001, 1000)));
    }
    let error = faulty.sample(&x, 100, &mut out).unwrap_err();
    assert!(matches!(error, Error::Accuracy(_)), "{error}");
}

/// `dI_0/dx = sum_i I_i + (4 n + x - 3) I_1` with `n` unknowns `I_i = -4 I_1`, so that the
/// entry is `x - 3`. Modulo `2^50 - k` all products in its sum have a low part next to
/// `2^52`. With `pole` the first `I_i` is `-4 I_1 / (x - 3)`.
fn with_a_long_row(n: u32, pole: bool) -> Example {
    let near = Terms::from([([1, 0, 0], 1.into()), ([0; 3], (-3).into())]);
    let row = |unknown: u32| {
        let own = if pole && unknown == 2 {
            near.clone()
        } else {
            constant(1)
        };
        BTreeMap::from([(unknown, own), (1, constant(4))])
    };
    let mut sum: Vec<_> = (2..n + 2).map(|i| (0, i, constant(1))).collect();
    let mut last = near.clone();
    add(&mut last, &constant(4 * i64::from(n)));
    sum.push((0, 1, last));
    Example {
        rows: (2..n + 2).map(row).collect(),
        order: (0..n + 2).collect(),
        free: vec![0, 1],
        denominators: vec![constant(1); 2],
        derivatives: vec![sum, vec![(1, 0, constant(1))]],
    }
}

#[test]
fn long_rows_are_exact() {
    // x = 3 at 1/2.
    let (way, lanes) = (way([(2, 1), (1, 1), (4, 1), (2, 1)]), lanes(8, 601));
    for n in [50, 4000, 5000, 16_000] {
        let source = with_a_long_row(n, false).record();
        let on_line = source.line(&line(&way), &lanes).unwrap();
        let entries = on_line.pattern().entries().len();
        for x in [Rational::from((1, 2)), Rational::from((1, 3))] {
            let values = on_line.values(&x).unwrap();
            let fast = on_line.plan.exact_lanes(&values);
            for (lane, fast) in fast.into_iter().enumerate() {
                let slow = on_line.plan.exact(lane, &values, None).unwrap();
                let fast = fast.unwrap();
                assert!(slow.zero_pivot.is_none() && fast.zero_pivot.is_none());
                assert_eq!(fast.zero, slow.zero, "{n} {x} {lane}");
                assert_eq!(
                    fast.zero.iter().filter(|zero| **zero).count(),
                    usize::from(x == Rational::from((1, 2)))
                );
            }
            let mut out = SampleValues::new(entries, 8, 200).unwrap();
            on_line.sample(&x, 130, &mut out).unwrap();
            let place = on_line
                .pattern()
                .entries()
                .iter()
                .position(|entry| *entry == (0, 1));
            for lane in 0..8 {
                // The way goes from 2 to 4.
                let exact = Float::with_val(300, &x * Rational::from(2) - 1_u32) * 2_u32;
                let value = out.get(place.unwrap(), lane).into_real_imag().0;
                assert!(
                    agreement(&value, &exact) >= 130,
                    "{n} {x}: {value} for {exact}"
                );
            }
        }
        let values = on_line.values(&Rational::from((1, 3))).unwrap();
        let values = lengths::rounded(&values, lengths::MOST);
        let mut out = SampleValues::new(entries, 8, 200).unwrap();
        let carried = on_line.plan.carried(4, &values, &on_line.zero, &mut out);
        assert!(carried.is_some(), "{n}: left to the other way");
    }
}

#[test]
fn every_processor_has_the_same_samples() {
    // The whole sample: the entries that vanish, the values and what they lost.
    let (some, lanes) = (some_way(), lanes(11, 601));
    let long = way([(2, 1), (1, 1), (4, 1), (2, 1)]);
    for (source, way) in [
        (triangle(4).record(), &some),
        (with_a_long_row(5000, false).record(), &long),
    ] {
        let samples = wide::Way::all().into_iter().map(|vectors| {
            let mut one = source.line(&line(way), &lanes).unwrap();
            one.plan.way = vectors;
            let entries = one.pattern().entries().len();
            let mut results = vec![];
            for x in [(1, 2), (1, 3), (5, 7)].map(Rational::from) {
                let exact = one.plan.exact_lanes(&one.values(&x).unwrap());
                let zero: Vec<_> = exact
                    .into_iter()
                    .map(|exact| exact.map(|exact| (exact.zero_pivot.is_some(), exact.zero)))
                    .collect();
                for bits in [60, 130, 190, 300] {
                    let mut out = SampleValues::new(entries, 11, bits + 60).unwrap();
                    let report = one.sample(&x, bits, &mut out).unwrap();
                    let values: Vec<_> = (0..entries * 11)
                        .map(|k| out.get(k / 11, k % 11).to_string_radix(16, None))
                        .collect();
                    results.push((zero.clone(), report, values));
                }
            }
            results
        });
        let samples: Vec<_> = samples.collect();
        for other in &samples {
            assert!(&samples[0] == other);
        }
    }
}

#[test]
fn bits_that_cost_little_are_offered() {
    let source = triangle(4).record();
    let (way, lanes) = (some_way(), lanes(8, 601));
    let on_line = source.line(&line(&way), &lanes).unwrap();
    for (least, most) in [(112, 128), (132, 192), (190, 192), (192, 192), (212, 256)] {
        let bits = on_line.suited_bits(least, most);
        assert!(
            2 * bits >= least + most && bits <= most,
            "{least} {most}: {bits}"
        );
        // No more limbs than for all bits, and the same everywhere.
        let limbs = |bits: u32, x: &Rational| {
            let values = on_line.values(x).unwrap();
            let mut out = SampleValues::new(on_line.pattern().entries().len(), 8, 256).unwrap();
            let settled = on_line
                .plan
                .settle_at_once(&values, &on_line.zero, bits, 60, &mut out);
            settled.map(|x| x.0)
        };
        for k in 1..6 {
            let x = Rational::from((k, 7));
            assert!(limbs(bits, &x) <= limbs(most, &x), "{least} {most} {x}");
        }
    }
}

#[test]
fn a_pivot_that_vanishes_before_a_long_row_is_seen() {
    let (way, lanes) = (way([(2, 1), (1, 1), (4, 1), (2, 1)]), lanes(8, 601));
    let source = with_a_long_row(5000, true).record();
    let on_line = source.line(&line(&way), &lanes).unwrap();
    for (x, pole) in [
        (Rational::from((1, 2)), true),
        (Rational::from((1, 3)), false),
    ] {
        let exact = on_line.plan.exact_lanes(&on_line.values(&x).unwrap());
        let vanishes = |exact: Option<lengths::Exact>| exact.unwrap().zero_pivot.is_some();
        assert!(
            exact.into_iter().all(|exact| vanishes(exact) == pole),
            "{x}"
        );
        assert_eq!(sample(&source, &way, &lanes, &x, 130).unwrap().0.pole, pole);
    }
}

#[test]
fn small_entries_are_as_good_as_others() {
    // dI_0/dx = I_1 + (x - 3) I_0 with x = 3 at the middle of the line. Expected: all
    // requested bits at any distance 2^-k from the zero. (When the lengths followed from
    // three points only, this test asked for less, as
    // `small_entries_state_what_they_lost`: good bits plus `lost_bits` at least the
    // requested ones, no loss at k = 4 and 30, and one that grows from 80 to 150.)
    let example = with_zeros(&[3.into()]);
    let source = example.record();
    let way = way([(2, 1), (1, 1), (4, 1), (2, 1)]);
    let mut lanes = lanes(8, 601);
    for k in [4, 30, 80, 150, 1000] {
        let distance = Rational::from((rug::Integer::from(1), rug::Integer::from(7) << k));
        let x = Rational::from((1, 2)) + distance;
        let (report, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
        let good = good_bits(&example, &source, &way, &lanes, &x, &values);
        assert_eq!(report, SampleReport::default(), "2^-{k}");
        assert!(good >= 160, "2^-{k}: {good} bits");
    }
    // Exactly at the zero there is nothing to lose.
    let zeros = |values: &[Vec<Float>], lane: usize| {
        values.iter().filter(|row| row[lane].is_zero()).count()
    };
    let x = Rational::from((1, 2));
    let (report, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
    assert_eq!(report, SampleReport::default());
    assert!((0..8).all(|lane| zeros(&values, lane) == 1));
    // An entry that vanishes at every point in one lane: I_1 + (601 eps - 1) I_0
    // after the cancellation of x I_0.
    let mut example = with_zeros(&[]);
    example.rows = vec![
        BTreeMap::from([
            (2, linear(3, [0, 1, 0])),
            (1, linear(-3, [0, -1, 0])),
            (0, linear(-1, [1, 0, 601])),
            (3, constant(1)),
        ]),
        BTreeMap::from([
            (3, linear(7, [0, 1, 0])),
            (0, times(&linear(7, [0, 1, 0]), &linear(0, [1, 0, 0]))),
        ]),
    ];
    example.order = vec![0, 1, 2, 3];
    let source = example.record();
    for count in [8, 1] {
        lanes.values.truncate(count);
        let (report, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
        assert_eq!(report, SampleReport::default());
        assert!(good_bits(&example, &source, &way, &lanes, &x, &values) >= 160);
    }
}

#[test]
fn no_error_is_above_the_stated_one_at_very_small_and_large_points() {
    // Between 10^-15 and 10^19 many pivots lose more bits than a limb has, one after
    // the other. Expected: samples with all requested bits, and replays that agree
    // with the exact matrix to the bits that they state by themselves.
    let systems = [triangle(4), random_system(0, 40), random_system(2, 60)];
    let lanes = lanes(8, 2003);
    let mut largest = 0;
    for example in systems {
        let source = example.record();
        for power in [-15, -4, 9, 19] {
            let size = Rational::from(10).pow(power);
            for direction in [[(3, 5), (4, 7)], [(-5, 13), (-12, 11)]] {
                let from = direction.map(|number| Rational::from(number) * &size);
                let to = [Rational::from(&from[0] + 1), Rational::from(&from[1] + 2)];
                let (way, x) = ([from, to], Rational::new());
                let exact = |lane| example.matrix(&way, &x, lane);
                let exact: Vec<_> = lanes.values.iter().map(exact).collect();
                let on_line = source.line(&line(&way), &lanes).unwrap();
                let at = on_line.values(&x).unwrap();
                let unknown = vec![false; on_line.plan.entries() * lanes.values.len()];
                for bits in [40, 160, 330] {
                    let place = format!("10^{power} {direction:?}, {bits} bits");
                    let (report, values) = sample(&source, &way, &lanes, &x, bits).unwrap();
                    assert_eq!(report, SampleReport::default(), "{place}");
                    let good = worst_agreement(&source, exact.clone(), &values);
                    assert!(good >= bits, "{place}: {good} bits");
                    let short = loss::Lengths::new(bits, 0);
                    let replay = on_line.plan.settle(&at, &unknown, bits, short, None);
                    let replay = replay.unwrap();
                    let values: Vec<_> = replay.values.chunks(8).map(<[Float]>::to_vec).collect();
                    let good = worst_agreement(&source, exact.clone(), &values);
                    assert!(good >= replay.good, "{place}: {good}, not {}", replay.good);
                    largest = largest.max(replay.loss.0);
                }
            }
        }
    }
    assert!(largest > 2 * limbs::LIMB_BITS, "the examples lose little");
}

#[test]
fn replays_that_agree_by_accident_are_repeated() {
    // The changes of a disturbed replay can cancel, and then it is equal to the value,
    // whatever an entry has lost. Expected: no loss of zero, but longer and other numbers.
    // Tables that are given keep testing this rule whatever the random numbers are.
    for (bits, loss) in (0..400).flat_map(|bits| (0..400).map(move |loss| (bits, loss))) {
        let lengths = loss::Lengths::new(bits, loss);
        assert!(lengths.value > lengths.disturbed, "{bits} bits, {loss}");
    }
    let source = triangle(4).record();
    let lanes = lanes(8, 601);
    let on_line = source.line(&line(&some_way()), &lanes).unwrap();
    let at = on_line.values(&Rational::from((1, 3))).unwrap();
    let unknown = vec![false; on_line.plan.entries() * lanes.values.len()];
    let short = loss::Lengths::new(40, 0);
    let values = lengths::rounded(&at, short.value);
    let value = on_line.plan.table(short.value, None, &values);
    let disturbed = on_line.plan.table(short.disturbed, Some(40), &values);
    let settle = |disturbed| {
        let first = Some((value.clone(), disturbed));
        let settled = on_line.plan.settle(&at, &unknown, 40, short, first);
        settled.unwrap()
    };
    assert_eq!(settle(disturbed.clone()).limbs, short.value);
    let all = lengths::Table {
        values: value.values.clone(),
        ..disturbed.clone()
    };
    assert!(settle(all).limbs > short.value);
    // One entry in one lane is enough. The last bits that count as agreement by right are 32
    // beyond the disturbed replay, and the loss follows from a difference that is given.
    let bits = lengths::bits_of(short.disturbed);
    for (index, exact) in value.values.iter().enumerate() {
        let Some(size) = exact.get_exp() else {
            continue;
        };
        let with = |agree: u32| {
            let mut table = disturbed.clone();
            let change = Float::with_val(64, 1.5) << (size - agree as i32 - 1);
            table.values[index] = Float::with_val(exact.prec(), exact + &change);
            assert_eq!(lengths::agreement(&table.values[index], exact), agree);
            settle(table)
        };
        assert!(with(bits + 33).limbs > short.value, "entry {index}");
        assert_eq!(with(bits + 32).limbs, short.value, "entry {index}");
        let loss = with(33).loss.0;
        assert_eq!(loss, bits - replay::DISTURBANCE - 33, "entry {index}");
    }
}

#[test]
fn random_changes_are_others_for_every_point_and_number_of_bits() {
    // An accident of the changes must not come again when a sample is repeated with more
    // bits, at another point, or with longer numbers. Expected: other last bits, and the
    // same ones when the same is asked again. A replay for the value has no such changes.
    let source = triangle(4).record();
    let (way, lanes) = (some_way(), lanes(8, 601));
    let on_line = source.line(&line(&way), &lanes).unwrap();
    let at = |x: (i32, i32)| {
        let values = on_line.values(&Rational::from(x)).unwrap();
        lengths::rounded(&values, lengths::MOST + 2)
    };
    let here = at((1, 3));
    // How far the entries lie from those without changes.
    let changes = |plan: &lengths::Plan, limbs: usize, bits: u32, at: &lengths::Rounded| {
        let [exact, disturbed] = [None, Some(bits)].map(|bits| plan.table(limbs, bits, at).values);
        let pairs = exact.iter().zip(&disturbed);
        pairs
            .map(|(exact, disturbed)| Float::with_val(64, disturbed - exact))
            .collect::<Vec<_>>()
    };
    for limbs in [3, 4, lengths::MOST + 1] {
        let first = changes(&on_line.plan, limbs, 100, &here);
        assert_eq!(first, changes(&on_line.plan, limbs, 100, &here));
        for other in [
            changes(&on_line.plan, limbs, 164, &here),
            changes(&on_line.plan, limbs, 100, &at((1, 5))),
        ] {
            let same = first
                .iter()
                .zip(&other)
                .filter(|(a, b)| a == b && !a.is_zero());
            assert_eq!(same.count(), 0, "{limbs} limbs");
        }
    }
    // Rows that are formed once: by their values, and by the bits of a plan for one point.
    let mut plans = [(); 3].map(|()| source.line(&line(&way), &lanes).unwrap().plan);
    plans[1].bits = 100;
    let seeds = plans.map(|plan| {
        let seeds = (0..8).map(|lane| plan.seed(3, lane, None));
        seeds.collect::<Vec<_>>()
    });
    assert_eq!(seeds[0], seeds[2]);
    assert_ne!(seeds[0], seeds[1]);
    let mut all = seeds[..2].concat();
    all.sort_unstable();
    all.dedup();
    assert_eq!(all.len(), 16);
}

/// Every unknown of a random system as a word of its own at the point
/// `10^power (a, b)`: how many entries have fewer bits than asked, for every number of `bits`.
fn wrong_words(
    (seed, unknowns): (u64, u32),
    power: i32,
    at: [(i32, i32); 2],
    bits: &[u32],
) -> Vec<usize> {
    let example = random_system(seed, unknowns);
    let wanted: Vec<u32> = (0..unknowns)
        .filter(|unknown| !example.free.contains(unknown))
        .collect();
    let options = RecordOptions {
        words: wanted.clone(),
        ..Default::default()
    };
    let source = SystemSource::record(&example.system(), &options).unwrap();
    let size = Rational::from(10).pow(power);
    let at = at.map(|number| Rational::from(number) * &size);
    let one = lanes(1, 2003);
    let [x, y] = at.clone();
    let words = wanted.iter().map(|&unknown| vec![(unknown, 1.into())]);
    let words: Vec<_> = words.collect();
    let exact = example.reduce(&[x, y, one.values[0].clone()], &words);
    let wrong = |&bits: &u32| {
        let mut wrong = 0;
        for (&unknown, exact) in wanted.iter().zip(&exact) {
            let word = Word(vec![(unknown, vec![1.into()])]);
            let rows = source.reduce_words(&point(&at), &one, &[word], bits);
            let values = rows.unwrap().remove(0).unwrap().values;
            for (value, exact) in values.iter().zip(exact) {
                let good = agreement(&value[0], &Float::with_val(bits + 60, exact));
                wrong += usize::from(good < bits);
            }
        }
        wrong
    };
    bits.iter().map(wrong).collect()
}

#[test]
fn a_pivot_that_is_only_noise_is_seen() {
    // At this point a replay of six limbs loses all its bits, and a pivot is noise. The
    // entries then come close to a limit that does not depend on the noise, so two
    // replays agree, in a wrong number. Every unknown is a word of its own here: no
    // other entry gives a warning. Expected: longer numbers, and all requested bits.
    // Without the comparison of the pivots 48 of 224 entries are wrong in both cases.
    let wrong = wrong_words((3, 60), 16, [(-1, 1), (5, 3)], &[10, 30]);
    assert_eq!(wrong, [0, 0]);
}

/// The functions `1 / x` and `1 + eps / x`: the second is `(x + eps)` times the
/// first. The equation for its derivative holds for both, but only because of
/// this relation: a violation `d` of it obeys `d' = -3 d / (x - 2)`.
fn related(with_relation: bool) -> Example {
    let x = linear(0, [1, 0, 0]);
    let minus_eps = linear(0, [0, 0, -1]);
    // x (x - 2) I_2 = -eps (x - 2) I_0 - 3 x (I_1 - (x + eps) I_0)
    let mut of_first = times(&minus_eps, &linear(-2, [1, 0, 0]));
    let relation = times(&x, &linear(0, [1, 0, 1]));
    add(&mut of_first, &times(&relation, &constant(3)));
    let negative = times(&of_first, &constant(-1));
    let mut rows = vec![BTreeMap::from([
        (2, times(&x, &linear(-2, [1, 0, 0]))),
        (0, negative),
        (1, times(&x, &constant(3))),
    ])];
    if with_relation {
        rows.push(BTreeMap::from([
            (1, constant(1)),
            (0, linear(0, [-1, 0, -1])),
        ]));
    }
    Example {
        rows,
        order: vec![0, 1, 2],
        free: vec![0, 1],
        denominators: vec![x.clone(), constant(1)],
        derivatives: vec![vec![(0, 0, constant(-1))], vec![(0, 2, x)]],
    }
}

/// Values of the functions of [`related`], with a relative error of one of them
/// in the last lane.
fn related_values(x: &Rational, lanes: &LaneSet, wrong: usize, error: f64) -> Vec<Vec<Complex>> {
    let last = lanes.values.len() - 1;
    let lane = |(lane, eps): (usize, &Rational)| {
        let first = Rational::from(1 / x);
        let second = Rational::from(eps / x) + 1;
        let value = |(function, value): (usize, Rational)| {
            let mut value = Complex::with_val(300, value);
            if lane == last && function == wrong {
                value *= Float::with_val(300, 1.0 + Float::with_val(300, error));
            }
            value
        };
        [first, second].into_iter().enumerate().map(value).collect()
    };
    lanes.values.iter().enumerate().map(lane).collect()
}

#[test]
fn start_values_are_tested_by_their_relations() {
    let source = related(true).record();
    assert_eq!(source.report().dependent_free, vec![1]);
    assert_eq!(source.report().relations, vec![1]);
    assert_eq!((source.functions(), source.dimension()), (&[0][..], 1));
    let (lanes, x) = (lanes(9, 601), Rational::from((7, 5)));
    let at = point(&[x.clone(), 1.into()]);
    let (start, report) = source
        .start(&at, &lanes, &related_values(&x, &lanes, 0, 0.0), 32)
        .unwrap();
    assert!(!report.stated_too_much() && report.measured.unwrap() > 38.0);
    assert_eq!((report.stated, report.digits), (32, 32.0));
    assert_eq!(start.values.len(), 9);
    // The error of the one function or of the other.
    for wrong in 0..2 {
        let values = related_values(&x, &lanes, wrong, 1e-20);
        let (start, report) = source.start(&at, &lanes, &values, 32).unwrap();
        assert!(report.stated_too_much(), "{report:?}");
        assert!((20.0..20.4).contains(&report.digits), "{report:?}");
        // 12 digits are missing: refused if fewer are allowed to be.
        let error = report.refuse_contradiction(5.0).unwrap_err().to_string();
        assert!(error.contains("stated to 32 digits"), "{error}");
        report.refuse_contradiction(13.0).unwrap();
        let relative = start.errors[0][0] * x.to_f64();
        assert!((3e-21..1e-20).contains(&relative), "{relative}");
        let (_, report) = source.start(&at, &lanes, &values, 15).unwrap();
        assert!(!report.stated_too_much() && report.digits == 15.0);
    }
    // All functions from the independent one.
    let all = source.all_values(&start).unwrap();
    let exact = related_values(&x, &lanes, 0, 0.0);
    for (lane, exact) in exact.iter().enumerate() {
        for (f, exact) in exact.iter().enumerate() {
            let difference = Complex::with_val(300, &all.values[lane][f] - exact);
            assert!(Float::with_val(53, difference.abs_ref()) < 1e-85);
            let relative = all.errors[lane][f] / exact.real().to_f64();
            assert!((0.99e-32..1.01e-32).contains(&relative), "{relative}");
        }
    }
    let short = source.start(&at, &lanes, &vec![vec![]; 9], 32).unwrap_err();
    assert!(matches!(short, Error::InvalidInput(_)));
    let mut other = start;
    other.identity.push('x');
    assert!(source.all_values(&other).is_err());
    let read = SystemSource::from_bytes(&source.to_bytes().unwrap()).unwrap();
    assert_eq!(read.stored, source.stored);
}

#[test]
fn a_function_too_many_does_not_change_the_matrix() {
    let example = triangle(5);
    let relations = extra_functions(&example);
    // Against the order of the blocks: the last function of a relation is not the
    // one of its last block any more.
    let mut reversed = example;
    reversed.free.reverse();
    reversed.derivatives.reverse();
    let against = extra_functions(&reversed);
    assert_eq!(relations.iter().sum::<u32>(), 2);
    assert_eq!(against.iter().sum::<u32>(), 2);
}

/// Add two functions that depend on the others and compare the matrix with the one
/// without them. The number of relations by block.
fn extra_functions(example: &Example) -> Vec<u32> {
    let mut more = example.clone();
    // Their derivatives are not used, so they may be missing.
    more.free.insert(2, 33);
    more.derivatives.insert(2, vec![]);
    more.free.push(22);
    more.derivatives.push(vec![]);
    let source = more.record();
    let mut dependent = source.report().dependent_free.clone();
    dependent.sort_unstable();
    assert_eq!(dependent, vec![22, 33]);
    assert_eq!(source.functions(), example.free);
    // They have the lines of the functions 18 and 20.
    let blocks = source.pattern.blocks().iter();
    let with = |block: &[u32], u: u32| block.iter().any(|&f| source.functions()[f as usize] == u);
    let expected = blocks.map(|block| u32::from(with(block, 18)) + u32::from(with(block, 20)));
    assert_eq!(source.report().relations, expected.collect::<Vec<_>>());
    let (way, lanes, x) = (some_way(), lanes(8, 601), Rational::from((2, 5)));
    let (_, values) = sample(&source, &way, &lanes, &x, 160).unwrap();
    assert!(good_bits(example, &source, &way, &lanes, &x, &values) >= 160);
    source.report().relations.clone()
}

#[test]
fn a_relation_removes_a_false_pole_from_the_way() {
    // From x = 1 to 3; the false pole lies at 2. The second function misses the
    // relation by 1e-20 while 32 digits are stated.
    let lanes = lanes(8, 601);
    let [from, to] = [Rational::from(1), Rational::from(3)];
    let values = related_values(&from, &lanes, 1, 1e-20);
    let target = point(&[to.clone(), 1.into()]);
    let go_with = |source: &SystemSource, start: &LaneBoundary, start_errors| {
        let options = CollocationOptions {
            digits: 24,
            start_errors,
            ..Default::default()
        };
        let plan = plan(source, start, &target, &options)?;
        transport(source, start, &plan, &RunContext::default())
    };
    let go = |source: &_, start: &_| go_with(source, start, StartErrors::Estimated);
    // Without the relation both are functions of the connection.
    let source = related(false).record();
    assert_eq!(source.dimension(), 2);
    let at = point(&[from.clone(), 1.into()]);
    let (_, report) = source.start(&at, &lanes, &values, 32).unwrap();
    let error = report.refuse_contradiction(5.0).unwrap_err().to_string();
    assert!(error.contains("nothing tested"), "{error}");
    let start = LaneBoundary::supplied(&source, at.clone(), lanes.clone(), values.clone(), 32);
    let error = go(&source, &start).expect_err("a transport over a pole");
    assert!(error.to_string().contains("no convergence"), "{error}");
    let source = related(true).record();
    let (start, report) = source.start(&at, &lanes, &values, 32).unwrap();
    assert!(report.stated_too_much());
    let exact = related_values(&to, &lanes, 0, 0.0);
    for errors in [StartErrors::Estimated, StartErrors::SumOfModuli] {
        let result = go_with(&source, &start, errors).unwrap();
        // Only the errors of the start values are left.
        assert!(result.report.defect.iter().all(|&error| error < 1e-24));
        assert!(result.report.inherited.iter().all(|&error| error > 1e-21));
        assert_eq!(result.report.shortfall, Some(Shortfall::StartValues));
        // Nothing protects against a singular point that is not among the walls.
        assert_eq!(result.report.denominator_zeros, None);
        assert_eq!(result.report.close_poles, ClosePoles::NotTested);
        let all = source.all_values(&result.boundary).unwrap();
        for (lane, exact) in exact.iter().enumerate() {
            for (f, exact) in exact.iter().enumerate() {
                let difference = Complex::with_val(300, &all.values[lane][f] - exact);
                let difference = Float::with_val(53, difference.abs_ref()).to_f64();
                assert!(difference <= all.errors[lane][f], "{difference:e}");
                assert!(all.errors[lane][f] < 1e-18);
            }
        }
    }
}

#[test]
fn a_relation_that_fails_at_one_point_is_used_around_it() {
    // The relation times x - 2: at x = 2 its elimination divides by zero, the functions are regular.
    let mut example = related(true);
    for entry in example.rows[1].values_mut() {
        *entry = times(entry, &linear(-2, [1, 0, 0]));
    }
    let source = example.record();
    let lanes = lanes(8, 601);
    let [from, to, x] = [1, 3, 2].map(Rational::from);
    let at = point(&[from.clone(), 1.into()]);
    let values = related_values(&from, &lanes, 0, 0.0);
    let (start, _) = source.start(&at, &lanes, &values, 32).unwrap();
    let options = CollocationOptions {
        digits: 24,
        ..Default::default()
    };
    let plan = plan(&source, &start, &point(&[to, 1.into()]), &options).unwrap();
    let result = transport(&source, &start, &plan, &RunContext::default()).unwrap();
    let middle = Rational::from((1, 2));
    let error = source.all_values(&result.solution.at(&middle).unwrap());
    assert!(error.unwrap_err().to_string().contains("divides by"));
    let all = source.all_values_at(&result.solution, &middle, 20).unwrap();
    for (lane, exact) in related_values(&x, &lanes, 0, 0.0).iter().enumerate() {
        for (f, exact) in exact.iter().enumerate() {
            let difference = Complex::with_val(300, &all.values[lane][f] - exact);
            let difference = Float::with_val(53, difference.abs_ref()).to_f64();
            assert!(difference <= all.errors[lane][f], "{difference:e}");
            assert!(all.errors[lane][f] < 1e-20, "{:e}", all.errors[lane][f]);
        }
    }
    // Where the relation can be used, nothing else is done.
    let near = Rational::from((1, 3));
    let direct = source
        .all_values(&result.solution.at(&near).unwrap())
        .unwrap();
    let same = source.all_values_at(&result.solution, &near, 20).unwrap();
    assert_eq!((direct.values, direct.errors), (same.values, same.errors));
}

#[test]
fn a_function_with_a_pole_has_no_value_from_its_neighbours() {
    // 1 / x and 1 / (x (x - 2)): (x - 2) I_1 = I_0 and x (x - 2)^2 I_2 = -(2 x - 2) I_0.
    let (x, other) = (linear(0, [1, 0, 0]), linear(-2, [1, 0, 0]));
    let example = Example {
        rows: vec![
            BTreeMap::from([
                (2, times(&x, &times(&other, &other))),
                (0, linear(-2, [2, 0, 0])),
            ]),
            BTreeMap::from([(1, other), (0, constant(-1))]),
        ],
        ..related(true)
    };
    let source = example.record();
    assert_eq!(source.report().dependent_free, vec![1]);
    let lanes = lanes(8, 601);
    let values = |x: &Rational| -> Vec<Vec<Complex>> {
        let all = [Rational::from(1), Rational::from(x - 2u32).recip()];
        let all = all.map(|value| Complex::with_val(300, value / x));
        vec![all.to_vec(); 8]
    };
    let [from, to] = [1, 3].map(Rational::from);
    let at = point(&[from.clone(), 1.into()]);
    let (start, _) = source.start(&at, &lanes, &values(&from), 32).unwrap();
    let options = CollocationOptions {
        digits: 24,
        ..Default::default()
    };
    let plan = plan(&source, &start, &point(&[to, 1.into()]), &options).unwrap();
    let result = transport(&source, &start, &plan, &RunContext::default()).unwrap();
    let middle = Rational::from((1, 2));
    let error = source
        .all_values_at(&result.solution, &middle, 6)
        .unwrap_err();
    assert!(error.to_string().contains(NOT_ONE_VALUE), "{error}");
}

#[test]
fn false_poles_are_avoided_on_the_way_and_refused_at_its_ends() {
    // The matrix of both functions of `related` has a pole at x = 2.
    let source = related(false).record();
    let lanes = lanes(8, 601);
    let options = CollocationOptions {
        digits: 20,
        ..Default::default()
    };
    let start = |x: i64| {
        let values = related_values(&x.into(), &lanes, 0, 0.0);
        LaneBoundary::supplied(
            &source,
            point(&[x.into(), 1.into()]),
            lanes.clone(),
            values,
            60,
        )
    };
    let context = RunContext::default();
    let go = |from: i64, to: i64| {
        let start = start(from);
        let plan = plan(&source, &start, &point(&[to.into(), 1.into()]), &options)?;
        transport(&source, &start, &plan, &context)
    };
    for (from, to, place) in [(2, 3, "start of the way"), (1, 2, "end of the way")] {
        let error = go(from, to).unwrap_err();
        assert!(matches!(error, Error::Unsupported(_)), "{error}");
        assert!(error.to_string().contains(place), "{error}");
    }
    let exact = related_values(&3.into(), &lanes, 0, 0.0);
    let check = |end: &LaneBoundary| {
        let lane = |lane: usize| end.values[lane].iter().zip(&end.errors[lane]);
        for (l, exact) in exact.iter().enumerate() {
            for ((value, &error), exact) in lane(l).zip(exact) {
                let difference = Complex::with_val(300, value - exact);
                assert!(error < 1e-19 && Float::with_val(53, difference.abs_ref()) <= error);
            }
        }
    };
    check(&go(1, 3).unwrap().boundary);
    // The same from stored samples, one of them at the pole and alone in its
    // neighbourhood, so that it is asked for.
    let start = start(1);
    let to = point(&[3.into(), 1.into()]);
    let line = Line {
        from: start.point.clone(),
        to: to.clone(),
    };
    let table = |points: std::ops::RangeInclusive<u32>| {
        let kept = points.filter(|i| *i == 60 || i.abs_diff(60) > 6);
        let points = kept.map(|i| Rational::from((i, 120))).collect();
        let table = TabulatedSource::record(&source, &line, &lanes, points, 200).unwrap();
        let plan = plan(&table, &start, &to, &options)?;
        transport(&table, &start, &plan, &context)
    };
    let result = table(1..=120).unwrap();
    assert_eq!(result.report.left_out, [Rational::from((1, 2))]);
    check(&result.boundary);
    let error = table(1..=119).unwrap_err();
    assert!(matches!(error, Error::InvalidInput(_)), "{error}");
}

/// Start values for the integrals of [`triangle`]: any solution will do.
fn start(source: &SystemSource, at: &[Rational; 2], lanes: &LaneSet) -> LaneBoundary {
    let value = |lane: usize, function: usize| {
        Complex::with_val(
            300,
            (function as f64 - 2.5, 1.0 / (lane + function + 1) as f64),
        )
    };
    let lane = |lane: usize| (0..source.dimension()).map(|f| value(lane, f)).collect();
    let values = (0..lanes.values.len()).map(lane).collect();
    LaneBoundary::supplied(source, point(at), lanes.clone(), values, 60)
}

#[test]
fn transports_on_two_ways_agree() {
    // The derivatives of one set of functions in two variables: only the right
    // matrix gives the same values on two different ways.
    let source = triangle(4).record();
    let lanes = lanes(3, 101);
    let [from, to] = way([(11, 7), (5, 3), (9, 4), (23, 6)]);
    let corner = [to[0].clone(), from[1].clone()];
    let options = CollocationOptions {
        digits: 25,
        nothing_nearer: Some(0.2),
        ..Default::default()
    };
    let go = |start: &LaneBoundary, to: &[Rational; 2]| {
        let plan = plan(&source, start, &point(to), &options).unwrap();
        let result = transport(&source, start, &plan, &RunContext::default()).unwrap();
        assert!(result.report.target_met);
        result.boundary
    };
    let start = start(&source, &from, &lanes);
    let direct = go(&start, &to);
    let around = go(&go(&start, &corner), &to);
    for (a, b) in direct
        .values
        .iter()
        .flatten()
        .zip(around.values.iter().flatten())
    {
        let difference = Float::with_val(53, Complex::with_val(300, a - b).abs_ref());
        assert!(difference < 1e-22, "{difference}");
    }
    // The tadpole with the squared mass x is x^(1 - eps) up to a factor.
    let tadpole = source.stored.unknowns[source.stored.program.pivots..].iter();
    let tadpole = tadpole.take(7).position(|&unknown| unknown == 2).unwrap();
    for (l, eps) in lanes.values.iter().enumerate() {
        let ratio = Float::with_val(300, Rational::from(&to[0] / &from[0]));
        let factor = ratio.pow(Float::with_val(300, Rational::from(1 - eps)));
        let exact = Complex::with_val(300, &start.values[l][tadpole] * &factor);
        let difference = Complex::with_val(300, &direct.values[l][tadpole] - &exact);
        assert!(Float::with_val(53, difference.abs_ref()) < 1e-23);
    }
}

/// The functions of `triangle` at the end of a way through complex points.
fn through(
    source: &SystemSource,
    points: &[[(Rational, Rational); 2]],
    lanes: &LaneSet,
) -> LaneBoundary {
    let ([a, b], _) = names();
    let real = [points[0][0].0.clone(), points[0][1].0.clone()];
    let options = CollocationOptions {
        digits: 25,
        ..Default::default()
    };
    points[1..]
        .iter()
        .fold(start(source, &real, lanes), |start, [x, y]| {
            let to = ExactPoint([(a, x.clone()), (b, y.clone())].into_iter().collect());
            let plan = plan(source, &start, &to, &options).unwrap();
            let result = transport(source, &start, &plan, &RunContext::default()).unwrap();
            result.boundary
        })
}

/// A source with a line through complex points and five lanes.
pub(super) fn complex_example() -> (SystemSource, Line, LaneSet) {
    let ([a, b], _) = names();
    let at = |x: [(i64, i64); 4]| {
        let [x, u, y, v] = x.map(Rational::from);
        ExactPoint(
            [(a.clone(), (x, u)), (b.clone(), (y, v))]
                .into_iter()
                .collect(),
        )
    };
    let (from, to) = (
        at([(2, 1), (1, 5), (3, 1), (-1, 7)]),
        at([(5, 2), (0, 1), (7, 3), (1, 1)]),
    );
    (triangle(4).record(), Line { from, to }, lanes(5, 101))
}

/// Largest difference of two values.
fn distance(a: &LaneBoundary, b: &LaneBoundary) -> f64 {
    let pairs = a.values.iter().flatten().zip(b.values.iter().flatten());
    let size = |(a, b)| Float::with_val(53, Complex::with_val(300, a - b).abs_ref()).to_f64();
    pairs.map(size).fold(0.0, f64::max)
}

#[test]
fn a_complex_corner_gives_the_values_of_the_real_way() {
    let source = triangle(4).record();
    let lanes = lanes(3, 101);
    let [from, to] = some_way();
    let real = |at: &[Rational; 2]| at.clone().map(|x| (x, Rational::new()));
    let corner = [
        (Rational::from(2), (1, 5).into()),
        (Rational::from(3), (-1, 7).into()),
    ];
    let straight = through(&source, &[real(&from), real(&to)], &lanes);
    let around = through(&source, &[real(&from), corner, real(&to)], &lanes);
    assert!(distance(&straight, &around) < 1e-22);
}

#[test]
fn a_complex_leg_is_never_called_tested() {
    // With and without the singular surfaces.
    let source = triangle(4).record();
    let found = source.singular_surfaces(&SurfaceOptions::default(), &RunContext::default());
    let known = source.clone().with_surfaces(found.unwrap()).unwrap();
    let ([a, b], _) = names();
    let lanes = lanes(3, 101);
    let [from, _] = some_way();
    let corner = [
        (a, (2.into(), (1, 5).into())),
        (b, (3.into(), (-1, 7).into())),
    ];
    let corner = ExactPoint(corner.into_iter().collect());
    let options = CollocationOptions {
        digits: 20,
        ..Default::default()
    };
    for source in [&source, &known] {
        let start = start(source, &from, &lanes);
        let line = Line {
            from: start.point.clone(),
            to: corner.clone(),
        };
        let way = source.on_the_way(&line).unwrap();
        assert!(matches!(way, OnTheWay::NotTested(_)) && !way.may_pass());
        let plan = plan(source, &start, &corner, &options).unwrap();
        let report = transport(source, &start, &plan, &RunContext::default());
        let report = report.unwrap().report;
        assert_eq!(report.close_poles, ClosePoles::NotTested);
        assert_eq!(report.error_growth, ErrorGrowth::NotTested);
        assert!(!report.target_met);
    }
}

#[test]
fn the_side_of_a_singular_point_decides() {
    // The tadpole x^(1 - eps) from x = 1 to -4/7 above and below x = 0.
    let source = triangle(4).record();
    let lanes = lanes(3, 101);
    let y = || (Rational::from((5, 3)), Rational::new());
    let at = |re: (i64, i64), im: i64| [(Rational::from(re), Rational::from((im, 2))), y()];
    let go = |side: i64| {
        through(
            &source,
            &[at((1, 1), 0), at((0, 1), side), at((-4, 7), 0)],
            &lanes,
        )
    };
    let [above, below] = [1, -1].map(go);
    let tadpole = source
        .functions()
        .iter()
        .position(|&unknown| unknown == 2)
        .unwrap();
    let begin = start(&source, &[1.into(), (5, 3).into()], &lanes);
    for (l, eps) in lanes.values.iter().enumerate() {
        for (end, side) in [(&above, 1), (&below, -1)] {
            let power = Float::with_val(300, Rational::from(1 - eps));
            let angle: Float = Float::with_val(300, rug::float::Constant::Pi) * side * &power;
            let size: Float = Float::with_val(300, Rational::from((4, 7))).ln() * &power;
            let size = size.exp();
            let turn = Complex::with_val(300, (angle.clone().cos(), angle.sin())) * size;
            let exact = Complex::with_val(300, &begin.values[l][tadpole] * &turn);
            let difference = Complex::with_val(300, &end.values[l][tadpole] - &exact);
            assert!(Float::with_val(53, difference.abs_ref()) < 1e-22);
        }
    }
    assert!(distance(&above, &below) > 1e-3);
}

#[test]
fn complex_samples_match_an_exact_elimination() {
    // A real line written with complex numbers has to give the numbers of the exact elimination.
    let example = triangle(4);
    let source = example.record();
    let (way, lanes) = (some_way(), lanes(3, 101));
    let real = line(&way);
    let complex = complex::ComplexLine::new(&source, &real, &lanes).unwrap();
    let x = Rational::from((3, 7));
    for bits in [60, 200] {
        let entries = source.pattern.entries().len();
        let mut out = SampleValues::new(entries, 3, bits + 60).unwrap();
        let report = complex.sample(&x, bits, &mut out).unwrap();
        assert_eq!(report, SampleReport::default());
        let part = |entry: usize, lane: usize| out.get(entry, lane).into_real_imag();
        assert!((0..entries * 3).all(|i| part(i / 3, i % 3).1.is_zero()));
        let lane = |entry: usize| (0..3).map(|l| part(entry, l).0).collect();
        let values: Vec<Vec<Float>> = (0..entries).map(lane).collect();
        assert!(good_bits(&example, &source, &way, &lanes, &x, &values) >= bits);
    }
}
