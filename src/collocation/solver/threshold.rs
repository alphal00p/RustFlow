//! A cell with a true threshold inside, solved with samples at real points alone.
//!
//! Next to the threshold `x0` a solution is `y = A + (x - x0)^p B` with `A` and `B` regular
//! there. Going around `x0` changes the second part only, so each part solves the equations
//! by itself: `A' = M A` and `B' = (M - p / (x - x0)) B`. Of the solutions of these two
//! systems at the start, only some are regular at `x0`. In a polynomial through the nodes
//! the others leave a defect between the nodes, which is how the regular ones are found:
//! in every block the start of `A` is what makes the defects of both parts vanish at a few
//! points that are no nodes, with `y(start) = A + (x - x0)^p B`.
//!
//! The side of the threshold enters as the phase of `(x - x0)^p` behind it and nowhere else.
use super::super::batch::{self, Batch, Derivative, Eight, Equations, LANES};
use super::*;
use rug::Float;

/// One point at which the equations are tested and that is no node.
pub(in crate::collocation) struct Test<'a> {
    pub(in crate::collocation) sample: &'a SampleValues,
    /// `l_j` and `dl_j/dx` there.
    pub(in crate::collocation) values: Words,
    pub(in crate::collocation) derivatives: Words,
}

/// The equations of the cell in all lanes.
pub(in crate::collocation) struct Threshold<'a> {
    pub(in crate::collocation) grid: &'a Grid,
    /// The blocks for `A` and for `B`, which differ in the entries of the diagonal.
    pub(in crate::collocation) layouts: [&'a Layout; 2],
    /// At the nodes after the start, the first of which is the end.
    pub(in crate::collocation) samples: &'a [&'a SampleValues],
    pub(in crate::collocation) tests: &'a [Test<'a>],
    pub(in crate::collocation) bits: u32,
    /// By lane: the values at the start and their errors.
    pub(in crate::collocation) start: &'a [Vec<Complex>],
    pub(in crate::collocation) errors: &'a [Vec<f64>],
    /// By lane: `|x - x0|^p` at the start and at the end, and the phase between them.
    pub(in crate::collocation) powers: &'a [(Float, Float, Complex)],
    pub(in crate::collocation) context: &'a RunContext,
}

/// The solution at the end of the cell, by lane and component.
pub(in crate::collocation) struct Passed {
    pub(in crate::collocation) values: Vec<Vec<Complex>>,
    /// Errors from those of the start.
    pub(in crate::collocation) inherited: Vec<Vec<f64>>,
    /// Largest modulus of the value at the start and of both parts at the end.
    pub(in crate::collocation) scale: Vec<Vec<f64>>,
    /// Largest part of a start that the tests contradict.
    pub(in crate::collocation) misfit: f64,
    /// Smallest pivot of the conditions on a start, over their largest entry.
    pub(in crate::collocation) pivot: f64,
    /// Largest modulus of the second part at the end over the scale.
    pub(in crate::collocation) second: f64,
    /// Blocks that were factorised in long numbers.
    pub(in crate::collocation) long_blocks: usize,
}

/// Solutions of one block in every lane, `[(node - 1) * functions + function]`.
type Solutions = Vec<Vector>;

/// The equations of one part of a block, factorised.
enum Factored {
    Together(Option<batch::Factors>),
    Apart(Vec<Factorisation>),
}

struct Sides<'a, const K: usize, const W: usize> {
    c: &'a Threshold<'a>,
    /// The lanes solved together; unused ones repeat the last.
    lane: [usize; LANES],
    used: usize,
    /// By part and lane: `[component * places + place]`, the places being the start, the
    /// other nodes and the tests.
    values: [Vec<Vector>; 2],
    /// By part: `[(component * places + place) * PROBES + probe]`.
    probes: [Vec<Eight>; 2],
    places: usize,
}

/// Solve the cell. `K` words, `W = K + 2`.
pub(in crate::collocation) fn pass<const K: usize, const W: usize>(
    c: &Threshold<'_>,
) -> Result<Passed> {
    let Some(batch) = Batch::detect() else {
        return Err(Error::Unsupported(
            "the way over a threshold needs a processor with AVX-512 IFMA".into(),
        ));
    };
    let lanes = c.start.len();
    let mut out = Passed {
        values: vec![],
        inherited: vec![],
        scale: vec![],
        misfit: 0.0,
        pivot: f64::INFINITY,
        second: 0.0,
        long_blocks: 0,
    };
    let derivative = batch.derivative(c.grid, c.bits);
    for first in (0..lanes).step_by(LANES) {
        let used = LANES.min(lanes - first);
        let places = c.grid.len() + c.tests.len();
        let length = c.start[first].len() * places;
        let mut sides = Sides::<K, W> {
            c,
            lane: std::array::from_fn(|lane| first + lane.min(used - 1)),
            used,
            values: std::array::from_fn(|_| vec![Vector::new(K, length); used]),
            probes: std::array::from_fn(|_| vec![Eight::default(); length * PROBES]),
            places,
        };
        for block in 0..c.layouts[0].blocks.len() {
            c.context.cancellation.check()?;
            sides.block(block, batch, derivative.as_ref(), &mut out)?;
        }
        sides.end(&mut out);
    }
    Ok(out)
}

impl<const K: usize, const W: usize> Sides<'_, K, W> {
    fn sample(&self, place: usize) -> &SampleValues {
        let n = self.c.grid.len();
        match place.checked_sub(n) {
            Some(test) => self.c.tests[test].sample,
            None => self.c.samples[place - 1],
        }
    }

    fn block(
        &mut self,
        number: usize,
        batch: Batch,
        derivative: Option<&Derivative>,
        out: &mut Passed,
    ) -> Result<()> {
        let n = self.c.grid.len();
        let blocks = self.c.layouts.map(|layout| &layout.blocks[number]);
        let m = blocks[0].components.len();
        let size = (n - 1) * m;
        let tests = self.c.tests.len();
        let mut solved = vec![];
        for (part, block) in blocks.into_iter().enumerate() {
            // What the blocks before drive, and every start of one function alone.
            let driven = self.driven(block, part);
            let mut rights = vec![];
            if let Some(driven) = driven {
                rights.push(driven);
            }
            let apart = rights.len();
            for pair in 0..m.div_ceil(2) {
                let mut right = Vector::new(K, size);
                for i in 1..n {
                    let entry = -self.c.grid.derivative.float(i * n);
                    right.real.set((i - 1) * m + 2 * pair, &entry);
                    if 2 * pair + 1 < m {
                        right.imaginary.set((i - 1) * m + 2 * pair + 1, &entry);
                    }
                }
                rights.push(vec![right; LANES]);
            }
            let (factors, mut solutions) = self.solve(block, batch, derivative, &rights)?;
            out.long_blocks += usize::from(matches!(factors, Factored::Apart(_)));
            let starts = solutions.split_off(apart);
            let driven = solutions.pop();
            let defects = self.defects(block, part, driven.as_ref(), &starts);
            let (probes, missing) = self.probes(block, part, batch, &factors)?;
            solved.push((driven, starts, defects, probes, missing));
        }
        // The start of `A`, and from it that of `B`.
        let bits = self.c.bits + 64;
        let columns = 2 + PROBES;
        for lane in 0..self.used {
            let all = self.lane[lane];
            let t0 = &self.c.powers[all].0;
            let given = blocks[0]
                .components
                .iter()
                .map(|&component| {
                    let y = &self.c.start[all][component];
                    let error = self.c.errors[all][component];
                    let parts = [y.real(), y.imag()].map(|y| Float::with_val(bits, y));
                    let probes = (0..PROBES).map(|probe| {
                        let weight = weight(Origin::Boundary, 0, component, 0, probe);
                        Float::with_val(bits, error * weight)
                    });
                    parts.into_iter().chain(probes).collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let mut rows = Vec::with_capacity(2 * tests * m);
            for (part, (_, _, defects, _, missing)) in solved.iter().enumerate() {
                for row in 0..tests * m {
                    // `sum_k defect_k start_k = -defect` of what is driven.
                    let mut line = (0..m)
                        .map(|k| defects[lane][row * (m + 2) + k].clone())
                        .collect::<Vec<_>>();
                    let rest = (0..columns).map(|k| {
                        if k < 2 {
                            -defects[lane][row * (m + 2) + m + k].clone()
                        } else {
                            Float::with_val(bits, -missing[row * PROBES + k - 2].0[lane])
                        }
                    });
                    line.extend(rest);
                    if part == 1 {
                        for entry in &mut line[..m] {
                            *entry /= t0;
                        }
                        for k in 0..columns {
                            let mut sum = -line[m + k].clone();
                            for (entry, given) in line[..m].iter().zip(&given) {
                                sum += Float::with_val(bits, entry * &given[k]);
                            }
                            line[m + k] = sum;
                        }
                    }
                    rows.push(line);
                }
            }
            let largest = given
                .iter()
                .flat_map(|given| &given[..2])
                .map(|y| y.to_f64().abs())
                .fold(f64::MIN_POSITIVE, f64::max);
            let found = eliminate(&mut rows, m, bits).ok_or_else(|| {
                Error::Numerical(format!(
                    "the conditions at the threshold do not fix the functions {:?}",
                    blocks[0].components
                ))
            })?;
            out.pivot = out.pivot.min(found.pivot);
            out.misfit = out.misfit.max(found.misfit / largest);
            let starts = found.values;
            let others = (0..m)
                .map(|c| {
                    (0..columns)
                        .map(|k| Float::with_val(bits, &given[c][k] - &starts[c][k]) / t0)
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            for (part, starts) in [starts, others].iter().enumerate() {
                let (driven, solutions, _, probes, _) = &solved[part];
                let driven = driven.as_ref().map(|d| &d[lane]);
                self.take(blocks[part], part, lane, starts, driven, solutions, probes);
            }
        }
        Ok(())
    }

    /// Right-hand side from the blocks before, `None` if there are none.
    fn driven(&self, block: &Block, part: usize) -> Option<Solutions> {
        if block.outside.is_empty() {
            return None;
        }
        let (n, m) = (self.c.grid.len(), block.components.len());
        let mut all = vec![Vector::new(K, (n - 1) * m); self.used];
        for (lane, result) in all.iter_mut().enumerate() {
            for i in 1..n {
                let sum = self.outside(block, part, lane, i);
                for (c, [real, imaginary]) in sum.into_iter().enumerate() {
                    let row = (i - 1) * m + c;
                    long_sum::<K, W>(&real, &mut result.real, row);
                    long_sum::<K, W>(&imaginary, &mut result.imaginary, row);
                }
            }
        }
        all.resize_with(LANES, || Vector::new(K, 0));
        let last = self.used - 1;
        for lane in self.used..LANES {
            all[lane] = all[last].clone();
        }
        Some(all)
    }

    /// The terms of the blocks before at a place, by function: real and imaginary parts.
    fn outside(
        &self,
        block: &Block,
        part: usize,
        lane: usize,
        place: usize,
    ) -> Vec<[Vec<Product<'_>>; 2]> {
        let mut sums: Vec<[Vec<Product<'_>>; 2]> = vec![];
        sums.resize_with(block.components.len(), Default::default);
        let sample = self.sample(place);
        let y = &self.values[part][lane];
        for &(c, column, entry) in &block.outside {
            let [real, imaginary] = &mut sums[c];
            let index = entry * sample.lanes + self.lane[lane];
            entry_products(
                sample,
                index,
                y,
                column * self.places + place,
                false,
                real,
                imaginary,
            );
        }
        sums
    }

    /// Solutions for several right-hand sides, by lane.
    fn solve(
        &self,
        block: &Block,
        batch: Batch,
        derivative: Option<&Derivative>,
        rights: &[Solutions],
    ) -> Result<(Factored, Vec<Solutions>)> {
        let samples = self.c.samples;
        let equations = Equations {
            block,
            grid: self.c.grid,
            samples,
            lane: self.lane,
            lanes: samples[0].lanes,
            bits: self.c.bits,
        };
        let together = |double: bool| {
            let derivative = derivative?;
            let mut factors = batch.factors(&equations, derivative, double)?;
            let mut all = vec![];
            for right in rights {
                let solved = batch.solve_with(&equations, derivative, right, factors)?;
                factors = solved.factors;
                all.push(solved.values);
            }
            Some((Factored::Together(Some(factors)), all))
        };
        // If the corrections do not converge, then with factors of more digits.
        if let Some(found) = [false, true].into_iter().find_map(together) {
            return Ok(found);
        }
        let mut factors = vec![];
        for lane in 0..self.used {
            self.c.context.cancellation.check()?;
            let lanes = samples[0].lanes;
            let of = Factorisation::new(block, self.c.grid, samples, self.lane[lane], lanes, true);
            factors.push(of.ok_or_else(|| {
                Error::Numerical("the equations over the threshold are singular".into())
            })?);
        }
        let solve = |right: &Solutions| {
            let lanes = factors.iter().zip(right).map(|(factors, right)| {
                let Factors::Long(matrix) = &factors.factors else {
                    unreachable!("long factors were asked for")
                };
                let scaled = factors.order.iter().map(|&row| {
                    Complex::with_val(matrix[0].prec(), right.get(row)) >> factors.scales[row]
                });
                let mut x = scaled.collect::<Vec<_>>();
                substitute_long(matrix, &mut x);
                let mut solution = Vector::new(K, x.len());
                for (row, x) in x.iter().enumerate() {
                    solution.set(row, x);
                }
                solution
            });
            lanes.collect::<Vec<_>>()
        };
        let all = rights.iter().map(solve).collect();
        Ok((Factored::Apart(factors), all))
    }

    /// By lane: the defects at the tests, `[(test * functions + function) * (functions + 2)
    /// + k]`, of every start of one function and of the two parts of what is driven.
    fn defects(
        &self,
        block: &Block,
        part: usize,
        driven: Option<&Solutions>,
        starts: &[Solutions],
    ) -> Vec<Vec<Float>> {
        let (n, m) = (self.c.grid.len(), block.components.len());
        let mut one = Words::new(K, 1);
        one.set_binary64(0, 1.0, 0);
        let mut result = Words::new(K, 1);
        let lane = |lane: usize| {
            let mut all = vec![Float::new(64 * K as u32); self.c.tests.len() * m * (m + 2)];
            for (t, test) in self.c.tests.iter().enumerate() {
                let sample = test.sample;
                let outside = match driven {
                    Some(_) => self.outside(block, part, lane, n + t),
                    None => vec![],
                };
                for k in 0..m + 2 {
                    let values = if k < m {
                        let pair = &starts[k / 2][lane];
                        if k % 2 == 0 {
                            &pair.real
                        } else {
                            &pair.imaginary
                        }
                    } else if let Some(driven) = driven {
                        if k == m {
                            &driven[lane].real
                        } else {
                            &driven[lane].imaginary
                        }
                    } else {
                        continue;
                    };
                    let products = |c: usize, row: &'_ Words| {
                        let mut sum = Words::new(K, 1);
                        let mut products = Vec::with_capacity(n);
                        for j in 1..n {
                            products.push((j, (j - 1) * m + c));
                        }
                        let mut terms = products
                            .iter()
                            .map(|&(i, j)| Product {
                                a: row,
                                i,
                                b: values,
                                j,
                                negate: false,
                            })
                            .collect::<Vec<_>>();
                        if k == c {
                            terms.push(Product {
                                a: row,
                                i: 0,
                                b: &one,
                                j: 0,
                                negate: false,
                            });
                        }
                        long_sum::<K, W>(&terms, &mut sum, 0);
                        sum
                    };
                    let here = (0..m)
                        .map(|c| products(c, &test.values))
                        .collect::<Vec<_>>();
                    let slopes = (0..m).map(|c| products(c, &test.derivatives));
                    let slopes = slopes.collect::<Vec<_>>();
                    let mut inside = block.inside.iter().peekable();
                    for c in 0..m {
                        let mut terms = vec![Product {
                            a: &slopes[c],
                            i: 0,
                            b: &one,
                            j: 0,
                            negate: false,
                        }];
                        while let Some(&&(_, column, entry)) = inside.peek().filter(|e| e.0 == c) {
                            inside.next();
                            let index = entry * sample.lanes + self.lane[lane];
                            terms.push(Product {
                                a: &sample.real,
                                i: index,
                                b: &here[column],
                                j: 0,
                                negate: true,
                            });
                        }
                        if k >= m {
                            let more = outside[c][k - m].iter();
                            terms.extend(more.map(|p| Product {
                                negate: !p.negate,
                                ..*p
                            }));
                        }
                        long_sum::<K, W>(&terms, &mut result, 0);
                        all[(t * m + c) * (m + 2) + k] = result.float(0);
                    }
                }
            }
            all
        };
        let mut lane = lane;
        (0..self.used).map(&mut lane).collect()
    }

    /// The probes that the blocks before drive, `[((node - 1) * functions + function) *
    /// PROBES + probe]`, and their defects at the tests.
    fn probes(
        &self,
        block: &Block,
        part: usize,
        batch: Batch,
        factors: &Factored,
    ) -> Result<(Vec<Eight>, Vec<Eight>)> {
        let (n, m) = (self.c.grid.len(), block.components.len());
        let size = (n - 1) * m;
        let mut x = vec![Eight::default(); size * PROBES];
        let mut missing = vec![Eight::default(); self.c.tests.len() * m * PROBES];
        if block.outside.is_empty() {
            return Ok((x, missing));
        }
        let entry_of = |sample: &SampleValues, entry: usize| {
            let lane = |lane: usize| {
                sample
                    .real
                    .binary64(entry * sample.lanes + self.lane[lane], 0)
            };
            Eight(std::array::from_fn(lane))
        };
        let add = |to: &mut [Eight], factor: &Eight, from: &[Eight]| {
            for (to, from) in to.iter_mut().zip(from) {
                for lane in 0..LANES {
                    to.0[lane] += factor.0[lane] * from.0[lane];
                }
            }
        };
        let y = &self.probes[part];
        let of = |place: usize| &y[place * PROBES..(place + 1) * PROBES];
        for i in 1..n {
            for &(c, column, entry) in &block.outside {
                let to = &mut x[((i - 1) * m + c) * PROBES..][..PROBES];
                add(
                    to,
                    &entry_of(self.sample(i), entry),
                    of(column * self.places + i),
                );
            }
        }
        match factors {
            Factored::Together(factors) => {
                let factors = factors.as_ref().expect("factors after a solution");
                for (row, x) in x.chunks_exact_mut(PROBES).enumerate() {
                    let scale = scaled(1.0, -factors.scales[row]);
                    x.iter_mut()
                        .flat_map(|x| &mut x.0)
                        .for_each(|x| *x *= scale);
                }
                batch.substitute(factors, &mut x, PROBES);
            }
            Factored::Apart(all) => {
                for lane in 0..LANES {
                    let factors = &all[lane.min(self.used - 1)];
                    let scale = |row: usize| scaled(1.0, -factors.scales[row / PROBES]);
                    let mut real = x
                        .iter()
                        .enumerate()
                        .map(|(k, x)| x.0[lane] * scale(k))
                        .collect::<Vec<_>>();
                    let mut imaginary = vec![0.0; real.len()];
                    factors.solve(&mut real, &mut imaginary, PROBES);
                    x.iter_mut().zip(real).for_each(|(to, x)| to.0[lane] = x);
                }
            }
        }
        for (t, test) in self.c.tests.iter().enumerate() {
            let mut here = vec![Eight::default(); m * PROBES];
            let to = &mut missing[t * m * PROBES..][..m * PROBES];
            for (row, x) in x.chunks_exact(PROBES).enumerate() {
                let (j, c) = (row / m + 1, row % m);
                let value = Eight([test.values.binary64(j, 0); LANES]);
                add(&mut here[c * PROBES..][..PROBES], &value, x);
                let slope = Eight([test.derivatives.binary64(j, 0); LANES]);
                add(&mut to[c * PROBES..][..PROBES], &slope, x);
            }
            let less = |x: Eight| Eight(x.0.map(|x| -x));
            for &(c, column, entry) in &block.inside {
                let factor = less(entry_of(test.sample, entry));
                add(
                    &mut to[c * PROBES..][..PROBES],
                    &factor,
                    &here[column * PROBES..][..PROBES],
                );
            }
            for &(c, column, entry) in &block.outside {
                let factor = less(entry_of(test.sample, entry));
                add(
                    &mut to[c * PROBES..][..PROBES],
                    &factor,
                    of(column * self.places + n + t),
                );
            }
        }
        Ok((x, missing))
    }

    /// Put the solution of a block together from its start.
    #[allow(clippy::too_many_arguments)]
    fn take(
        &mut self,
        block: &Block,
        part: usize,
        lane: usize,
        starts: &[Vec<Float>],
        driven: Option<&Vector>,
        solutions: &[Solutions],
        probes: &[Eight],
    ) {
        let (n, m) = (self.c.grid.len(), block.components.len());
        let mut factors = Vector::new(K, m + 1);
        factors.real.set_binary64(m, 1.0, 0);
        for (k, start) in starts.iter().enumerate() {
            factors.real.set(k, &start[0]);
            factors.imaginary.set(k, &start[1]);
        }
        let column = |k: usize| {
            let pair: &Vector = &solutions[k / 2][lane];
            if k % 2 == 0 {
                &pair.real
            } else {
                &pair.imaginary
            }
        };
        for (c, &component) in block.components.iter().enumerate() {
            let place = component * self.places;
            let values = &mut self.values[part][lane];
            values.real.copy(place, &factors.real, c);
            values.imaginary.copy(place, &factors.imaginary, c);
            for probe in 0..PROBES {
                self.probes[part][place * PROBES + probe].0[lane] = starts[c][2 + probe].to_f64();
            }
            for i in 1..n {
                let row = (i - 1) * m + c;
                for (out, scale, own) in [
                    (&mut values.real, &factors.real, driven.map(|d| &d.real)),
                    (
                        &mut values.imaginary,
                        &factors.imaginary,
                        driven.map(|d| &d.imaginary),
                    ),
                ] {
                    let mut terms = (0..m)
                        .map(|k| Product {
                            a: scale,
                            i: k,
                            b: column(k),
                            j: row,
                            negate: false,
                        })
                        .collect::<Vec<_>>();
                    if let Some(own) = own {
                        terms.push(Product {
                            a: &factors.real,
                            i: m,
                            b: own,
                            j: row,
                            negate: false,
                        });
                    }
                    long_sum::<K, W>(&terms, out, place + i);
                }
                for probe in 0..PROBES {
                    let mut sum = probes[row * PROBES + probe].0[lane];
                    for (k, start) in starts.iter().enumerate() {
                        sum += start[2 + probe].to_f64() * column(k).binary64(row, 0);
                    }
                    self.probes[part][(place + i) * PROBES + probe].0[lane] = sum;
                }
            }
            // The tests, for the blocks that follow.
            for (t, test) in self.c.tests.iter().enumerate() {
                let mut sums = [Words::new(K, 1), Words::new(K, 1)];
                for (sum, y) in sums.iter_mut().zip([&values.real, &values.imaginary]) {
                    let terms = (0..n)
                        .map(|j| Product {
                            a: &test.values,
                            i: j,
                            b: y,
                            j: place + j,
                            negate: false,
                        })
                        .collect::<Vec<_>>();
                    long_sum::<K, W>(&terms, sum, 0);
                }
                values.real.copy(place + n + t, &sums[0], 0);
                values.imaginary.copy(place + n + t, &sums[1], 0);
                for probe in 0..PROBES {
                    let all = &mut self.probes[part];
                    let sum = (0..n).map(|j| {
                        test.values.binary64(j, 0) * all[(place + j) * PROBES + probe].0[lane]
                    });
                    let sum = sum.sum::<f64>();
                    all[(place + n + t) * PROBES + probe].0[lane] = sum;
                }
            }
        }
        if lane + 1 == self.used {
            for &component in &block.components {
                let places =
                    component * self.places * PROBES..(component + 1) * self.places * PROBES;
                for x in &mut self.probes[part][places] {
                    for other in self.used..LANES {
                        x.0[other] = x.0[lane];
                    }
                }
            }
        }
    }

    /// The values at the first node after the start, which is the end.
    fn end(&self, out: &mut Passed) {
        let bits = self.c.bits + 64;
        let dimension = self.c.start[0].len();
        for lane in 0..self.used {
            let all = self.lane[lane];
            let (_, t1, phase) = &self.c.powers[all];
            let factor = Complex::with_val(bits, phase * t1);
            let short = (factor.real().to_f64(), factor.imag().to_f64());
            let (mut values, mut errors, mut scales) = (vec![], vec![], vec![]);
            for component in 0..dimension {
                let place = component * self.places + 1;
                let first = self.values[0][lane].get(place);
                let second = Complex::with_val(bits, self.values[1][lane].get(place) * &factor);
                let value = Complex::with_val(bits, &first + &second);
                let size = |z: &Complex| Float::with_val(64, z.abs_ref()).to_f64();
                let scale = size(&first)
                    .max(size(&second))
                    .max(size(&self.c.start[all][component]));
                if scale > 0.0 {
                    out.second = out.second.max(size(&second) / scale);
                }
                let error = (0..PROBES).map(|probe| {
                    let of = |part: usize| self.probes[part][place * PROBES + probe].0[lane];
                    (of(0) + short.0 * of(1)).hypot(short.1 * of(1))
                });
                errors.push(PROBE_FACTOR * error.fold(0.0, worse));
                values.push(value);
                scales.push(scale);
            }
            out.values.push(values);
            out.inherited.push(errors);
            out.scale.push(scales);
        }
    }
}

struct Found {
    /// By unknown and right-hand side.
    values: Vec<Vec<Float>>,
    misfit: f64,
    pivot: f64,
}

/// Solve more equations than unknowns, `rows` with `m` factors and the right-hand sides, with
/// the largest pivots. What the rows that are left miss belongs to the first two right-hand
/// sides and is given in units of an unknown.
fn eliminate(rows: &mut Vec<Vec<Float>>, m: usize, bits: u32) -> Option<Found> {
    let size = |x: &Float| x.get_exp().unwrap_or(i32::MIN);
    let largest = rows.iter().flat_map(|row| &row[..m]).map(size).max()?;
    let mut columns = (0..m).collect::<Vec<_>>();
    let mut used: Vec<Vec<Float>> = vec![];
    let mut least = i32::MAX;
    for k in 0..m {
        let places = (0..rows.len()).flat_map(|row| (k..m).map(move |c| (row, c)));
        let (row, c) = places.max_by(|a, b| {
            let of = |p: &(usize, usize)| &rows[p.0][columns[p.1]];
            of(a).cmp_abs(of(b)).unwrap_or(std::cmp::Ordering::Equal)
        })?;
        columns.swap(k, c);
        let pivot = rows.swap_remove(row);
        let column = columns[k];
        if pivot[column].is_zero() {
            return None;
        }
        least = least.min(size(&pivot[column]));
        for row in rows.iter_mut().chain(&mut used) {
            let factor = Float::with_val(bits, &row[column] / &pivot[column]);
            for (x, p) in row.iter_mut().zip(&pivot) {
                *x -= Float::with_val(bits, &factor * p);
            }
        }
        used.push(pivot);
    }
    let count = used[0].len() - m;
    let mut values = vec![vec![]; m];
    for (pivot, &column) in used.iter().zip(&columns) {
        let of = |k: usize| Float::with_val(bits, &pivot[m + k] / &pivot[column]);
        values[column] = (0..count).map(of).collect();
    }
    let left = rows.iter().flat_map(|row| &row[m..m + 2]);
    let left = left.fold(Float::new(64), |a, b| {
        let b = Float::with_val(64, b.abs_ref());
        a.max(&b)
    });
    Some(Found {
        values,
        misfit: (left >> least).to_f64(),
        pivot: scaled(1.0, least - largest),
    })
}
