//! Expected divergent-mode inventory, built from exact specification data
//! *before* any numerical value is looked at (`must_fix #1`).
//!
//! RustFlow `frobenius.rs` 932-935 skipped a column whose numerical constant
//! was zero *before* checking its exponent, prefix length or forming keys, and
//! also skipped every epsilon-dependent exponent (829-839). Here the
//! inventory is derived from the validated exact basis, target weights,
//! sample, chart, branch, normalization and expansion ranges only:
//!
//! * every column is traversed, whatever its numerical constant;
//! * every series power, column log degree, weight term, series epsilon order
//!   and constant epsilon order is traversed;
//! * a regulator-dependent exponent `lambda0 + lambda1 eps` with `lambda1 != 0`
//!   is kept explicitly in [`ExpectedInventory::regulator_dependent`] and
//!   blocks release (withhold); it is never dropped;
//! * an exponent known only from a single numerical sample is refused (a single
//!   rational sample cannot establish regulator independence);
//! * a short series prefix, a short epsilon range after weight poles, or an
//!   epsilon pole below the requested target range is an error.
//!
//! The result carries a content identity (`id`) and a per-key digest of the
//! exact summand list, so evidence computed from a different or incomplete
//! inventory is rejected by comparison.

use crate::endpoint_cert::arith::ArithError;
use crate::endpoint_cert::canonical::{ModeKey, shifted_exponent};
use crate::endpoint_cert::digest::Encoder;
use crate::endpoint_cert::rational::{BigRat, GaussRat};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

/// Practical limits on the traversal size.
pub const MAX_SUMMANDS: u64 = 2_000_000;
pub const MAX_SERIES_ORDER: u32 = 4096;
pub const MAX_LOG: u32 = 64;
pub const MAX_EPS_SPAN: i64 = 64;

/// Exact column exponent `constant + eps_coeff * eps`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RegulatedExponent {
    pub constant: BigRat,
    pub eps_coeff: BigRat,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ColumnExponent {
    /// Exact symbolic exponent, linear in the regulator.
    Exact(RegulatedExponent),
    /// Exact complex exponent `re + i im`, `im != 0`: unsupported.
    Complex { re: BigRat, im: BigRat },
    /// Value at one numerical epsilon sample only: refused.
    SampledOnly(BigRat),
    /// Any other parameter dependence: unsupported.
    Symbolic(String),
}

/// One endpoint column of the exact Frobenius basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ColumnSpec {
    pub id: String,
    pub exponent: ColumnExponent,
    /// Largest log degree of the column's series coefficients.
    pub max_log: u32,
    /// Available series prefix: powers `0..=series_order`.
    pub series_order: u32,
    /// Epsilon orders of the exact series coefficients `X`, inclusive.
    pub series_eps: (i64, i64),
    /// Epsilon orders of the integration constant `c`, inclusive.
    pub constant_eps: (i64, i64),
}

/// One term `coeff * eta^power * log(eta)^log * eps^eps_order` of a target weight.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WeightTerm {
    pub power: i64,
    pub log: u32,
    pub eps_order: i64,
    pub coeff: GaussRat,
}

/// Validated exact specification of one endpoint projection.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExpansionSpec {
    pub basis_id: String,
    pub target_id: String,
    pub sample_id: String,
    pub chart: String,
    pub branch: String,
    pub normalization: String,
    pub columns: Vec<ColumnSpec>,
    pub weights: Vec<WeightTerm>,
    /// Requested epsilon orders of the target, inclusive.
    pub target_eps: (i64, i64),
}

/// A divergent or finite mode at one target epsilon order.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct InventoryKey {
    pub mode: ModeKey,
    pub eps: i64,
}
impl InventoryKey {
    pub fn new(exponent: BigRat, log: u32, eps: i64) -> Self {
        Self {
            mode: ModeKey::new(exponent, log),
            eps,
        }
    }
}
impl fmt::Display for InventoryKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} eps^{}", self.mode, self.eps)
    }
}

/// Index of one exact series coefficient `X[column][k][log][eps]`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CoeffIndex {
    pub column: usize,
    pub k: u32,
    pub log: u32,
    pub eps: i64,
}

/// One summand `weight.coeff * X[coeff] * c[unknown]`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Summand {
    pub weight: usize,
    pub coeff: CoeffIndex,
    pub unknown: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum InventoryError {
    EmptyBasis,
    EmptyTarget,
    EmptyLabel(&'static str),
    DuplicateColumn(String),
    BadRange {
        what: &'static str,
        column: Option<String>,
        lo: i64,
        hi: i64,
    },
    TooLarge {
        what: &'static str,
        value: u64,
        limit: u64,
    },
    UnsupportedExponent {
        column: String,
        why: String,
    },
    /// The series prefix does not reach every power with `lambda + v + k <= 0`.
    ShortPrefix {
        column: String,
        weight: usize,
        needed: String,
        available: u32,
    },
    /// An epsilon range does not reach the requested last target order.
    ShortEpsRange {
        column: String,
        weight: usize,
        what: &'static str,
        needed: i64,
        available: i64,
    },
    /// A contribution below the requested first target order (an unrequested pole).
    UnrequestedEpsPole {
        column: String,
        weight: usize,
        eps: i64,
        target_lo: i64,
    },
    Arith(ArithError),
}
impl fmt::Display for InventoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}
impl From<ArithError> for InventoryError {
    fn from(e: ArithError) -> Self {
        Self::Arith(e)
    }
}

/// The complete expected inventory and its coverage record.
#[derive(Clone, Debug)]
pub struct ExpectedInventory {
    id: String,
    spec: ExpansionSpec,
    unknowns: Vec<(String, i64)>,
    divergent: BTreeMap<InventoryKey, Vec<Summand>>,
    finite: BTreeMap<i64, Vec<Summand>>,
    regulator_dependent: Vec<Summand>,
    vanishing: u64,
    traversed: u64,
}

fn check_range(
    what: &'static str,
    column: Option<&str>,
    r: (i64, i64),
) -> Result<(), InventoryError> {
    let span = i128::from(r.1) - i128::from(r.0);
    if span < 0 || span >= i128::from(MAX_EPS_SPAN) {
        return Err(InventoryError::BadRange {
            what,
            column: column.map(str::to_string),
            lo: r.0,
            hi: r.1,
        });
    }
    Ok(())
}

fn add_eps(a: i64, b: i64, c: i64) -> Result<i64, InventoryError> {
    let s = i128::from(a) + i128::from(b) + i128::from(c);
    i64::try_from(s).map_err(|_| InventoryError::Arith(ArithError::Overflow("epsilon order")))
}

impl ExpansionSpec {
    fn validate(&self) -> Result<(), InventoryError> {
        for (what, s) in [
            ("basis_id", &self.basis_id),
            ("target_id", &self.target_id),
            ("sample_id", &self.sample_id),
            ("chart", &self.chart),
            ("branch", &self.branch),
            ("normalization", &self.normalization),
        ] {
            if s.trim().is_empty() {
                return Err(InventoryError::EmptyLabel(what));
            }
        }
        if self.columns.is_empty() {
            return Err(InventoryError::EmptyBasis);
        }
        if self.weights.is_empty() {
            return Err(InventoryError::EmptyTarget);
        }
        check_range("target_eps", None, self.target_eps)?;
        for w in &self.weights {
            if w.log > MAX_LOG {
                return Err(InventoryError::TooLarge {
                    what: "weight log degree",
                    value: u64::from(w.log),
                    limit: u64::from(MAX_LOG),
                });
            }
        }
        let mut ids = BTreeSet::new();
        for c in &self.columns {
            if c.id.trim().is_empty() {
                return Err(InventoryError::EmptyLabel("column id"));
            }
            if !ids.insert(c.id.clone()) {
                return Err(InventoryError::DuplicateColumn(c.id.clone()));
            }
            if c.series_order > MAX_SERIES_ORDER {
                return Err(InventoryError::TooLarge {
                    what: "series order",
                    value: u64::from(c.series_order),
                    limit: u64::from(MAX_SERIES_ORDER),
                });
            }
            if c.max_log > MAX_LOG {
                return Err(InventoryError::TooLarge {
                    what: "log degree",
                    value: u64::from(c.max_log),
                    limit: u64::from(MAX_LOG),
                });
            }
            check_range("series_eps", Some(&c.id), c.series_eps)?;
            check_range("constant_eps", Some(&c.id), c.constant_eps)?;
        }
        Ok(())
    }

    /// Injective canonical text of every field.
    fn encode(&self, e: &mut Encoder) {
        e.field(&self.basis_id)
            .field(&self.target_id)
            .field(&self.sample_id)
            .field(&self.chart)
            .field(&self.branch)
            .field(&self.normalization)
            .num(self.target_eps.0)
            .num(self.target_eps.1)
            .num(self.columns.len());
        for c in &self.columns {
            e.field(&c.id);
            match &c.exponent {
                ColumnExponent::Exact(x) => e.field("exact").num(&x.constant).num(&x.eps_coeff),
                ColumnExponent::Complex { re, im } => e.field("complex").num(re).num(im),
                ColumnExponent::SampledOnly(v) => e.field("sampled").num(v),
                ColumnExponent::Symbolic(s) => e.field("symbolic").field(s),
            };
            e.num(c.max_log)
                .num(c.series_order)
                .num(c.series_eps.0)
                .num(c.series_eps.1);
            e.num(c.constant_eps.0).num(c.constant_eps.1);
        }
        e.num(self.weights.len());
        for w in &self.weights {
            e.num(w.power)
                .num(w.log)
                .num(w.eps_order)
                .num(&w.coeff.re)
                .num(&w.coeff.im);
        }
    }
}

impl ExpectedInventory {
    /// Build the complete expected inventory from exact data alone.
    pub fn build(spec: &ExpansionSpec) -> Result<Self, InventoryError> {
        spec.validate()?;
        let mut unknowns = Vec::new();
        let mut offsets = Vec::new();
        for c in &spec.columns {
            offsets.push(unknowns.len());
            for e in c.constant_eps.0..=c.constant_eps.1 {
                unknowns.push((c.id.clone(), e));
            }
        }
        // Size bound before allocation.
        let mut total: u128 = 0;
        for c in &spec.columns {
            let per = (u128::from(c.series_order) + 1)
                * (u128::from(c.max_log) + 1)
                * ((c.series_eps.1 - c.series_eps.0 + 1) as u128)
                * ((c.constant_eps.1 - c.constant_eps.0 + 1) as u128);
            total += per * spec.weights.len() as u128;
        }
        if total > u128::from(MAX_SUMMANDS) {
            return Err(InventoryError::TooLarge {
                what: "summands",
                value: u64::try_from(total).unwrap_or(u64::MAX),
                limit: MAX_SUMMANDS,
            });
        }
        let (tl, th) = spec.target_eps;
        let mut divergent: BTreeMap<InventoryKey, Vec<Summand>> = BTreeMap::new();
        let mut finite: BTreeMap<i64, Vec<Summand>> = (tl..=th).map(|e| (e, Vec::new())).collect();
        let mut regulator_dependent = Vec::new();
        let (mut vanishing, mut traversed) = (0u64, 0u64);
        for (j, c) in spec.columns.iter().enumerate() {
            let lambda = match &c.exponent {
                ColumnExponent::Exact(x) => x,
                ColumnExponent::Complex { im, .. } if !im.is_zero() => {
                    return Err(InventoryError::UnsupportedExponent {
                        column: c.id.clone(),
                        why: "complex exponent".into(),
                    });
                }
                ColumnExponent::Complex { .. } => {
                    return Err(InventoryError::UnsupportedExponent {
                        column: c.id.clone(),
                        why: "complex form with zero imaginary part: supply it as Exact".into(),
                    });
                }
                ColumnExponent::SampledOnly(_) => {
                    return Err(InventoryError::UnsupportedExponent {
                        column: c.id.clone(),
                        why: "exponent known at one sample only cannot establish regulator independence".into(),
                    });
                }
                ColumnExponent::Symbolic(s) => {
                    return Err(InventoryError::UnsupportedExponent {
                        column: c.id.clone(),
                        why: format!("symbolic exponent {s}"),
                    });
                }
            };
            let regulated = !lambda.eps_coeff.is_zero();
            let (xl, xh) = c.series_eps;
            let (cl, ch) = c.constant_eps;
            for (wi, w) in spec.weights.iter().enumerate() {
                // Epsilon coverage after weight poles.
                let lowest = add_eps(w.eps_order, xl, cl)?;
                if lowest < tl {
                    return Err(InventoryError::UnrequestedEpsPole {
                        column: c.id.clone(),
                        weight: wi,
                        eps: lowest,
                        target_lo: tl,
                    });
                }
                let need_x = i128::from(th) - i128::from(w.eps_order) - i128::from(cl);
                let need_c = i128::from(th) - i128::from(w.eps_order) - i128::from(xl);
                if need_x >= i128::from(xl) && i128::from(xh) < need_x {
                    return Err(InventoryError::ShortEpsRange {
                        column: c.id.clone(),
                        weight: wi,
                        what: "series epsilon orders",
                        needed: i64::try_from(need_x).unwrap_or(i64::MAX),
                        available: xh,
                    });
                }
                if need_c >= i128::from(cl) && i128::from(ch) < need_c {
                    return Err(InventoryError::ShortEpsRange {
                        column: c.id.clone(),
                        weight: wi,
                        what: "constant epsilon orders",
                        needed: i64::try_from(need_c).unwrap_or(i64::MAX),
                        available: ch,
                    });
                }
                // Series prefix: every k with lambda0 + v + k <= 0 must be present.
                if !regulated {
                    let base = shifted_exponent(&lambda.constant, w.power, 0);
                    if base.signum() <= 0 {
                        let needed = (-&base).floor();
                        if BigRat::from_int(needed.clone())
                            > BigRat::from_i64(i64::from(c.series_order))
                        {
                            return Err(InventoryError::ShortPrefix {
                                column: c.id.clone(),
                                weight: wi,
                                needed: needed.to_string(),
                                available: c.series_order,
                            });
                        }
                    }
                }
                for k in 0..=c.series_order {
                    let exponent = shifted_exponent(&lambda.constant, w.power, i64::from(k));
                    for l in 0..=c.max_log {
                        // Both terms are <= MAX_LOG after validation; checked anyway so a
                        // wrap can never move a divergent log mode into the finite part.
                        let log = l
                            .checked_add(w.log)
                            .ok_or(InventoryError::Arith(ArithError::Overflow("log degree")))?;
                        for x in xl..=xh {
                            for ce in cl..=ch {
                                traversed += 1;
                                let eps = add_eps(w.eps_order, x, ce)?;
                                let s = Summand {
                                    weight: wi,
                                    coeff: CoeffIndex {
                                        column: j,
                                        k,
                                        log: l,
                                        eps: x,
                                    },
                                    unknown: offsets[j] + (ce - cl) as usize,
                                };
                                if eps > th {
                                    continue; // beyond the requested orders: exactly not part of the target
                                }
                                if regulated {
                                    regulator_dependent.push(s);
                                    continue;
                                }
                                let key = InventoryKey::new(exponent.clone(), log, eps);
                                if key.mode.vanishes() {
                                    vanishing += 1;
                                } else if key.mode.is_finite_part() {
                                    finite.get_mut(&eps).expect("target order").push(s);
                                } else {
                                    divergent.entry(key).or_default().push(s);
                                }
                            }
                        }
                    }
                }
            }
        }
        let mut inv = Self {
            id: String::new(),
            spec: spec.clone(),
            unknowns,
            divergent,
            finite,
            regulator_dependent,
            vanishing,
            traversed,
        };
        inv.id = inv.compute_id();
        Ok(inv)
    }

    fn compute_id(&self) -> String {
        let mut e = Encoder::new("endpoint-inventory/v2");
        self.spec.encode(&mut e);
        e.num(self.divergent.len());
        for (k, v) in &self.divergent {
            e.field(&k.to_string()).field(&Self::summands_digest(v));
        }
        for (k, v) in &self.finite {
            e.num(k).field(&Self::summands_digest(v));
        }
        e.field(&Self::summands_digest(&self.regulator_dependent));
        e.finish()
    }

    fn summands_digest(v: &[Summand]) -> String {
        let mut e = Encoder::new("summands");
        e.num(v.len());
        for s in v {
            e.num(s.weight)
                .num(s.coeff.column)
                .num(s.coeff.k)
                .num(s.coeff.log)
                .num(s.coeff.eps)
                .num(s.unknown);
        }
        e.finish()
    }

    pub fn id(&self) -> &str {
        &self.id
    }
    pub fn spec(&self) -> &ExpansionSpec {
        &self.spec
    }
    /// Labels `(column id, constant epsilon order)` of the integration constants.
    pub fn unknowns(&self) -> &[(String, i64)] {
        &self.unknowns
    }
    pub fn divergent(&self) -> &BTreeMap<InventoryKey, Vec<Summand>> {
        &self.divergent
    }
    pub fn finite(&self) -> &BTreeMap<i64, Vec<Summand>> {
        &self.finite
    }
    pub fn regulator_dependent(&self) -> &[Summand] {
        &self.regulator_dependent
    }
    pub fn vanishing_count(&self) -> u64 {
        self.vanishing
    }
    pub fn traversed_count(&self) -> u64 {
        self.traversed
    }
    /// Digest binding evidence to the exact summand list of a divergent key.
    pub fn key_digest(&self, key: &InventoryKey) -> Option<String> {
        self.divergent.get(key).map(|v| {
            Encoder::new("key")
                .field(&self.id)
                .field(&key.to_string())
                .field(&Self::summands_digest(v))
                .finish()
        })
    }
    /// Digest binding evidence to the exact summand list of a finite part.
    pub fn finite_digest(&self, eps: i64) -> Option<String> {
        self.finite.get(&eps).map(|v| {
            Encoder::new("finite")
                .field(&self.id)
                .num(eps)
                .field(&Self::summands_digest(v))
                .finish()
        })
    }
}
