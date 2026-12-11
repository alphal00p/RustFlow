//! Coefficients of a graph snapshot parsed once for every fiber, and the
//! layouts of target sets shared by concurrent replays.
//!
//! Every sample of a fit replays the same snapshot on its own regulator
//! value. Turning a stored coefficient expression into a reduced fraction of
//! integer polynomials in the regulator and the one remaining variable is
//! the same on every fiber, so it is done once per coefficient and kept with
//! the snapshot; a replay then only substitutes its regulator value
//! ([`specialize`]). Laying out a target set is the same on every fiber too,
//! so replays of one set that run at the same time share one layout
//! ([`ReplayCache::shape`]); a layout is dropped with its last replay. The
//! cache holds no fiber-dependent data and no result of a replay, and it is
//! dropped with its snapshot.
use super::compact::Shape;
use super::univariate::{Fraction, Poly, normalized};
use crate::family::Integral;
use crate::native::EpsilonFiber;
use crate::native::parallel::Workers;
use crate::native::raw_graph::RawGraph;
use crate::{Result, RunContext};
use rug::Integer as Int;
use std::sync::{Arc, Mutex, OnceLock, PoisonError, Weak};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::poly::PolyVariable;
use symbolica::prelude::*;

/// Graph coefficients parsed per shared work item.
const CHUNK: usize = 256;

/// Marks a term coefficient kept in [`Chunk::large`].
const LARGE: i64 = i64::MIN;
/// Marks a coefficient the generic specialization handles.
const OTHER: u8 = u8::MAX;

/// The parsed coefficients of one chunk of graph identifiers, each a
/// reduced fraction in the regulator and at most one other variable, as
/// flat term lists: `c * eps^r * x^v` with `c` a word unless it is
/// [`LARGE`].
#[derive(Default)]
struct Chunk {
    /// Terms of coefficient `k`: numerator `start[k]..split[k]`,
    /// denominator `split[k]..start[k + 1]`.
    start: Vec<u32>,
    split: Vec<u32>,
    /// One plus the index of the coefficient's variable in `symbols`, zero
    /// for none, or [`OTHER`].
    variable: Vec<u8>,
    /// The regulator degree of numerator and denominator together.
    degree: Vec<u16>,
    coefficient: Vec<i64>,
    /// Regulator and variable exponents.
    exponents: Vec<[u8; 2]>,
    /// Term coefficients that are not words, by term index.
    large: Vec<(u32, Integer)>,
    symbols: Vec<Symbol>,
}

/// The parsed coefficients of one snapshot, filled as replays need them,
/// and the layouts its running replays hold.
#[derive(Default)]
pub(crate) struct ReplayCache {
    /// The regulator the coefficients are parsed for.
    regulator: OnceLock<Symbol>,
    chunks: OnceLock<Box<[OnceLock<Chunk>]>>,
    /// The layout of each target set while a replay holds it.
    shapes: Mutex<ahash::HashMap<Vec<Integral>, Arc<Mutex<Weak<Shape>>>>>,
}

/// The reduced fraction of `a` in the regulator and its one other variable,
/// if it has that form.
fn parse(
    a: &Atom,
    regulator: Symbol,
) -> Option<(Option<Symbol>, RationalPolynomial<IntegerRing, u16>)> {
    let mut symbols = std::collections::BTreeSet::new();
    crate::family::scalar_symbols(a.as_view(), &mut symbols).ok()?;
    let mut others = symbols.iter().filter_map(|s| match s.as_view() {
        AtomView::Var(v) if v.get_symbol() != regulator => Some(Some(v.get_symbol())),
        AtomView::Var(_) => None,
        _ => Some(None),
    });
    let variable = match others.next() {
        None => None,
        Some(Some(v)) => Some(v),
        Some(None) => return None,
    };
    if others.next().is_some() {
        return None;
    }
    let variables = Arc::new(
        std::iter::once(regulator)
            .chain(variable)
            .map(PolyVariable::Symbol)
            .collect::<Vec<_>>(),
    );
    let f = a.try_to_rational_polynomial(&Q, &Z, Some(variables)).ok()?;
    Some((variable, f))
}

impl Chunk {
    fn push(&mut self, a: &Atom, regulator: Symbol) {
        self.start.push(self.coefficient.len() as u32);
        let parsed = parse(a, regulator).and_then(|(variable, f)| {
            let mark = self.coefficient.len();
            let mut degree = 0u16;
            let ok = self.push_terms(&f.numerator, &mut degree).is_some();
            let split = self.coefficient.len() as u32;
            if !(ok && self.push_terms(&f.denominator, &mut degree).is_some()) {
                // Undo the partial terms.
                self.coefficient.truncate(mark);
                self.exponents.truncate(mark);
                while self.large.last().is_some_and(|(t, _)| *t as usize >= mark) {
                    self.large.pop();
                }
                return None;
            }
            let index = match variable {
                None => 0,
                Some(v) => match self.symbols.iter().position(|s| *s == v) {
                    Some(i) => i + 1,
                    None => {
                        self.symbols.push(v);
                        self.symbols.len()
                    }
                },
            };
            Some((
                split,
                u8::try_from(index).ok().filter(|i| *i != OTHER)?,
                degree,
            ))
        });
        match parsed {
            Some((split, variable, degree)) => {
                self.split.push(split);
                self.variable.push(variable);
                self.degree.push(degree);
            }
            None => {
                self.split.push(self.coefficient.len() as u32);
                self.variable.push(OTHER);
                self.degree.push(0);
            }
        }
    }

    fn push_terms(
        &mut self,
        p: &symbolica::poly::polynomial::MultivariatePolynomial<IntegerRing, u16>,
        degree: &mut u16,
    ) -> Option<()> {
        for (c, e) in p.coefficients.iter().zip(p.exponents_iter()) {
            let r = u8::try_from(e[0]).ok()?;
            let v = u8::try_from(e.get(1).copied().unwrap_or(0)).ok()?;
            *degree = (*degree).max(e[0]);
            match c {
                Integer::Single(w) if *w != LARGE => self.coefficient.push(*w),
                _ => {
                    self.large.push((self.coefficient.len() as u32, c.clone()));
                    self.coefficient.push(LARGE);
                }
            }
            self.exponents.push([r, v]);
        }
        Some(())
    }

    fn finish(mut self) -> Self {
        self.start.push(self.coefficient.len() as u32);
        self.start.shrink_to_fit();
        self.split.shrink_to_fit();
        self.variable.shrink_to_fit();
        self.degree.shrink_to_fit();
        self.coefficient.shrink_to_fit();
        self.exponents.shrink_to_fit();
        self.large.shrink_to_fit();
        self
    }

    fn term(&self, t: usize) -> Int {
        match self.coefficient[t] {
            LARGE => {
                let k = self
                    .large
                    .binary_search_by_key(&(t as u32), |(i, _)| *i)
                    .expect("a large term is kept");
                to_rug(&self.large[k].1)
            }
            w => Int::from(w),
        }
    }
}

fn to_rug(c: &Integer) -> Int {
    match c {
        Integer::Single(v) => Int::from(*v),
        Integer::Double(v) => Int::from(v.get()),
        Integer::Large(v) => v.as_raw().clone(),
    }
}

/// `p^k q^(d - k)` for `k` in `0..=d`, by regulator degree `d`.
struct Scales {
    p: Int,
    q: Int,
    by_degree: Vec<Option<Vec<Int>>>,
}

impl Scales {
    fn of(&mut self, degree: u16) -> &[Int] {
        let d = degree as usize;
        if self.by_degree.len() <= d {
            self.by_degree.resize(d + 1, None);
        }
        if self.by_degree[d].is_none() {
            let mut p_powers = vec![Int::from(1)];
            let mut q_powers = vec![Int::from(1)];
            for _ in 0..d {
                p_powers.push(Int::from(p_powers.last().expect("one") * &self.p));
                q_powers.push(Int::from(q_powers.last().expect("one") * &self.q));
            }
            self.by_degree[d] = Some(
                (0..=d)
                    .map(|k| Int::from(&p_powers[k] * &q_powers[d - k]))
                    .collect(),
            );
        }
        self.by_degree[d].as_deref().expect("set")
    }

    /// `sum_t c_t eps0^r_t x^v_t` over the terms `range` of `chunk`,
    /// homogenized to degree `d` in the regulator as
    /// [`crate::native::specialize_fraction`] does.
    fn specialize(&mut self, chunk: &Chunk, range: std::ops::Range<usize>, degree: u16) -> Poly {
        let scales = self.of(degree);
        let length = chunk.exponents[range.clone()]
            .iter()
            .map(|[_, v]| *v as usize + 1)
            .max()
            .unwrap_or(0);
        let mut out = vec![Int::new(); length];
        for t in range {
            let [r, v] = chunk.exponents[t];
            let scale = &scales[r as usize];
            match chunk.coefficient[t] {
                LARGE => out[v as usize] += chunk.term(t) * scale,
                w => out[v as usize] += scale * w,
            }
        }
        let mut out = Poly(out);
        out.trim();
        out
    }
}

impl ReplayCache {
    /// The layout of `targets` on `graph`: the one another replay of the
    /// same targets holds, or a new one, laid out once for replays that ask
    /// at the same time. Laying out depends on the graph and the targets
    /// alone ([`Shape::new`]), so a shared layout is the one this replay
    /// would lay out itself.
    pub(super) fn shape(
        &self,
        graph: &RawGraph,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Arc<Shape>> {
        let slot = {
            let mut shapes = self.shapes.lock().unwrap_or_else(PoisonError::into_inner);
            // Forget sets no replay holds or is laying out.
            shapes.retain(|_, slot| {
                Arc::strong_count(slot) > 1
                    || slot.try_lock().map_or(true, |held| held.strong_count() > 0)
            });
            shapes.entry(targets.to_vec()).or_default().clone()
        };
        let mut held = slot.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(shape) = held.upgrade() {
            return Ok(shape);
        }
        let shape = Arc::new(Shape::new(graph, targets, context)?);
        *held = Arc::downgrade(&shape);
        Ok(shape)
    }

    fn chunk(&self, graph: &RawGraph, regulator: Symbol, k: usize) -> &Chunk {
        let chunks = self.chunks.get_or_init(|| {
            (0..graph.distinct_coefficients().div_ceil(CHUNK))
                .map(|_| OnceLock::new())
                .collect()
        });
        chunks[k].get_or_init(|| {
            parse_chunk(
                graph,
                regulator,
                k * CHUNK..((k + 1) * CHUNK).min(graph.distinct_coefficients()),
            )
        })
    }
}

fn parse_chunk(graph: &RawGraph, regulator: Symbol, ids: std::ops::Range<usize>) -> Chunk {
    let mut chunk = Chunk::default();
    for c in ids {
        chunk.push(graph.coefficient(c as u32), regulator);
    }
    chunk.finish()
}

/// The local coefficients of `shape` specialized on `fiber`, parsed once
/// per snapshot in `cache`, each an unreduced fraction in the one variable
/// that occurs, with that variable's symbol; `None` if the generic
/// specialization must run:
/// more than one variable, an expression that is not a rational function of
/// scalar symbols, a fiber of another regulator than the cache's, or a
/// denominator that vanishes on the fiber (which the generic specialization
/// reports).
///
/// Each coefficient is `N / D` reduced in `Q(eps, x)`, and its
/// specialization is `(q^d N(p/q, x), q^d D(p/q, x))` with `d` its regulator
/// degree, exactly as the generic specialization of the same reduced
/// fraction; any two reduced forms differ by a nonzero rational factor of
/// numerator and denominator alike, which the canonical form of
/// [`super::univariate`] removes.
#[cfg(test)]
pub(super) fn specialize(
    cache: &ReplayCache,
    graph: &RawGraph,
    shape: &Shape,
    fiber: &EpsilonFiber,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Option<(Option<Symbol>, Vec<Fraction>)>> {
    let chunks = specialized(
        cache,
        graph,
        shape,
        fiber,
        workers,
        context,
        |specializer, c| {
            let fraction = specializer.fraction(c);
            (!fraction.den.0.is_empty()).then_some(fraction)
        },
    )?;
    Ok(chunks.map(|(symbol, chunks)| (symbol, chunks.into_iter().flatten().collect())))
}

/// The primitive denominators of the local coefficients of `shape` on
/// `fiber`, as [`normalized`] makes them from the fractions of
/// [`specialize`] (and `None` when it is), by chunk of local coefficients:
/// each distinct one of the chunk once, and its index for each
/// coefficient.
#[allow(clippy::type_complexity)]
pub(super) fn denominators(
    cache: &ReplayCache,
    graph: &RawGraph,
    shape: &Shape,
    fiber: &EpsilonFiber,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Option<(Option<Symbol>, Vec<(Vec<Poly>, Vec<u32>)>)>> {
    let chunks = specialized(
        cache,
        graph,
        shape,
        fiber,
        workers,
        context,
        |specializer, c| {
            let den = specializer.denominator(c);
            (!den.0.is_empty()).then(|| {
                normalized(Fraction {
                    num: Poly::default(),
                    den,
                })
                .2
            })
        },
    )?;
    Ok(chunks.map(|(symbol, chunks)| {
        let chunks = chunks
            .into_iter()
            .map(|primitives| {
                let mut index = ahash::HashMap::<Poly, u32>::default();
                let mut distinct = Vec::new();
                let local = primitives
                    .into_iter()
                    .map(|p| {
                        *index.entry(p).or_insert_with_key(|p| {
                            distinct.push(p.clone());
                            distinct.len() as u32 - 1
                        })
                    })
                    .collect();
                (distinct, local)
            })
            .collect();
        (symbol, chunks)
    }))
}

/// `item` of each local coefficient of `shape` on `fiber`, by chunk, if
/// every coefficient has the univariate form and `item` accepts it.
#[allow(clippy::type_complexity)]
fn specialized<T: Send>(
    cache: &ReplayCache,
    graph: &RawGraph,
    shape: &Shape,
    fiber: &EpsilonFiber,
    workers: Workers<'_>,
    context: &RunContext,
    item: impl Fn(&mut Specializer<'_>, u32) -> Option<T> + Sync,
) -> Result<Option<(Option<Symbol>, Vec<Vec<T>>)>> {
    let regulator = fiber.symbol;
    if *cache.regulator.get_or_init(|| regulator) != regulator {
        return Ok(None);
    }
    let chunks = shape.used.chunks(CHUNK).collect::<Vec<_>>();
    let specialized = workers.map(
        &chunks,
        |chunk| -> Result<Option<(Option<Symbol>, Vec<T>)>> {
            context.cancellation.check()?;
            let mut specializer = Specializer::new(cache, graph, fiber);
            let mut symbol = None;
            let mut out = Vec::with_capacity(chunk.len());
            for &c in *chunk {
                let (parsed, k) = specializer.parsed(c);
                if parsed.variable[k] == OTHER {
                    return Ok(None);
                }
                if parsed.variable[k] > 0 {
                    let v = parsed.symbols[parsed.variable[k] as usize - 1];
                    if *symbol.get_or_insert(v) != v {
                        return Ok(None);
                    }
                }
                let Some(item) = item(&mut specializer, c) else {
                    return Ok(None);
                };
                out.push(item);
            }
            Ok(Some((symbol, out)))
        },
    );
    let mut symbol = None;
    let mut out = Vec::with_capacity(specialized.len());
    for chunk in specialized {
        let Some((s, items)) = chunk? else {
            return Ok(None);
        };
        if let Some(s) = s
            && *symbol.get_or_insert(s) != s
        {
            return Ok(None);
        }
        out.push(items);
    }
    Ok(Some((symbol, out)))
}

/// Specializes single graph coefficients of a snapshot on one fiber, from
/// the snapshot's parsed coefficients, as [`specialize`] does: the same
/// computation on the same parsed terms, so the same fractions.
pub(super) struct Specializer<'a> {
    cache: &'a ReplayCache,
    graph: &'a RawGraph,
    regulator: Symbol,
    scales: Scales,
}

impl<'a> Specializer<'a> {
    /// A specializer of `cache`'s coefficients on `fiber`, whose regulator
    /// must be the cache's.
    pub(super) fn new(cache: &'a ReplayCache, graph: &'a RawGraph, fiber: &EpsilonFiber) -> Self {
        Self {
            cache,
            graph,
            regulator: fiber.symbol,
            scales: Scales {
                p: to_rug(&fiber.value.numerator()),
                q: to_rug(&fiber.value.denominator()),
                by_degree: Vec::new(),
            },
        }
    }

    /// Another specializer on the same fiber, with buffers of its own.
    pub(super) fn another(&self) -> Self {
        Self {
            cache: self.cache,
            graph: self.graph,
            regulator: self.regulator,
            scales: Scales {
                p: self.scales.p.clone(),
                q: self.scales.q.clone(),
                by_degree: Vec::new(),
            },
        }
    }

    fn parsed(&self, c: u32) -> (&'a Chunk, usize) {
        let c = c as usize;
        (
            self.cache.chunk(self.graph, self.regulator, c / CHUNK),
            c % CHUNK,
        )
    }

    fn denominator(&mut self, c: u32) -> Poly {
        let (parsed, k) = self.parsed(c);
        let (split, end) = (parsed.split[k] as usize, parsed.start[k + 1] as usize);
        self.scales.specialize(parsed, split..end, parsed.degree[k])
    }

    /// The fraction of graph coefficient `c`, which [`specialize`] accepted
    /// on this fiber.
    pub(super) fn fraction(&mut self, c: u32) -> Fraction {
        let (parsed, k) = self.parsed(c);
        let (start, split) = (parsed.start[k] as usize, parsed.split[k] as usize);
        Fraction {
            num: self
                .scales
                .specialize(parsed, start..split, parsed.degree[k]),
            den: self.denominator(c),
        }
    }
}
