//! Flow bases streamed to the consumers that read them.
//!
//! A flow's physical endpoint basis and the regenerated basis of a nearer
//! infinity match are read only at a few points, through a source-defect
//! check there, and (for the projection) through their lowest orders. Their
//! consumers state these up front and the basis streams past them
//! ([`crate::frobenius::stream`]) instead of being held whole. An exponent
//! that does not lift or a transformation that fails to evaluate keeps the
//! full basis. A real coordinate in `(0, 1]`, where the full evaluation takes
//! its real Horner form, streams as every other point: its values are the
//! digest's sums, within their bound of the Horner values' exact sum.
use super::endpoint_match::{EndpointBasis, truncated_powers};
use super::infinity_match::MatchingPoints;
use crate::frobenius::defect::DefectRows;
use crate::frobenius::stream::{DefectRequest, Digest, PointRequest, RetainedBasis, Retention};
use crate::frobenius::{FrobeniusBasis, FrobeniusColumn, PreparedFrobenius};
use crate::{ComplexFloat as C, Error, Precision, Result, RunContext};
use std::cell::RefCell;
use symbolica::domains::float::Float;
use symbolica::prelude::*;

/// The columns' exponents as a basis without coefficients, for the checks
/// that read only exponents (lifting, genericity, projection orders).
pub(super) fn skeleton(exponents: Vec<Atom>, precision: Precision) -> FrobeniusBasis {
    FrobeniusBasis {
        columns: exponents
            .into_iter()
            .map(|exponent| FrobeniusColumn {
                exponent,
                coefficients: Vec::new(),
            })
            .collect(),
        precision,
    }
}

/// The coefficient values a basis holds: every column's every order and
/// logarithm power.
pub(super) fn held_values(basis: &FrobeniusBasis) -> u128 {
    basis
        .columns
        .iter()
        .flat_map(|column| column.coefficients.iter().flatten())
        .map(|components| components.len() as u128)
        .sum()
}

/// The coefficient values a basis with the orders and logarithm powers of
/// `basis` holds through `orders` orders: every column's first `orders`
/// orders, and those past the ones `basis` has with the values of its last
/// (one logarithm power of every component, for a column without orders).
/// A refined endpoint basis is admitted for those of the endpoint basis.
pub(super) fn values_through(basis: &FrobeniusBasis, orders: usize) -> u128 {
    let order_values = |rows: &Vec<Vec<C>>| rows.iter().map(|row| row.len() as u128).sum::<u128>();
    basis
        .columns
        .iter()
        .map(|column| {
            let kept = column.coefficients.iter().take(orders).map(order_values).sum::<u128>();
            let past = orders.saturating_sub(column.coefficients.len()) as u128;
            let last = column
                .coefficients
                .last()
                .map_or(basis.columns.len() as u128, order_values);
            kept + past * last
        })
        .sum()
}

/// The coefficient values a digest of `columns` columns of as many
/// components keeps (one logarithm power each, as
/// [`crate::governor::estimate::basis`] counts them): its `prefix` orders,
/// and per column the state of each of its `points` point requests and of
/// its `defects` defect requests with `top` retained orders
/// ([`Digest::held_values`]).
fn digest_values(columns: usize, prefix: usize, points: usize, defects: usize, top: usize) -> u128 {
    let n = columns as u128;
    let prefix = n * n * prefix as u128;
    let points = points as u128 * n * (2 * n + 1);
    let defects = defects as u128 * n * (4 * n + 6 + top as u128 * n);
    prefix + points + defects
}

/// Admit a stream of `columns` columns over `orders` orders whose digest
/// keeps [`digest_values`] in the fit's governor
/// ([`crate::governor::Phase::FrobeniusStream`]), at the peak of its
/// transient storage and its digest
/// ([`crate::governor::estimate::digest_stream`]).
fn admit_stream(
    context: &RunContext,
    stream: &crate::frobenius::stream::BasisStream<'_>,
    columns: usize,
    orders: usize,
    values: u128,
    precision: Precision,
) -> Result<Option<crate::governor::Reservation>> {
    let widest = stream.widest_eigenspace();
    crate::governor::admit_in(context, crate::governor::Phase::FrobeniusStream, || {
        crate::governor::estimate::digest_stream(values, columns, orders, widest, precision)
    })
}

/// The admission of a finished stream kept as a charge of what its digest
/// holds, for as long as the digest is read.
fn charge_digest(
    admitted: Option<crate::governor::Reservation>,
    digest: &Digest,
    precision: Precision,
) -> Option<crate::governor::Reservation> {
    admitted.map(|mut reservation| {
        reservation.resize(crate::governor::estimate::retained(digest.held_values(), precision));
        reservation.into_charge()
    })
}

/// The admission of an evaluated basis held whole (a full endpoint basis, a
/// refined one) kept as a charge of what the basis holds, for as long as it
/// is read. A charge no longer makes the thread's later admissions nested:
/// the transports of an endpoint retreat and the refined bases a projection
/// asks for queue for the budget, ahead of the threads that hold no charge,
/// as a streamed endpoint's do. Held as a running admission, a full
/// endpoint basis had its two refinements admitted at once beside it, never
/// checked against the budget (Review E9 M-1).
pub(super) fn charge_full_endpoint(
    admitted: Option<crate::governor::Reservation>,
    basis: &FrobeniusBasis,
) -> Option<crate::governor::Reservation> {
    admitted.map(|mut reservation| {
        reservation.resize(crate::governor::estimate::retained(held_values(basis), basis.precision));
        reservation.into_charge()
    })
}

/// Admit the evaluation of a refined endpoint basis that holds `values`
/// coefficient values ([`values_through`] of the endpoint basis) of
/// `components` components at `fine`
/// ([`crate::governor::estimate::evaluated_basis`]).
pub(super) fn admit_refined(
    context: &RunContext,
    values: u128,
    components: usize,
    fine: Precision,
) -> Result<Option<crate::governor::Reservation>> {
    crate::governor::admit_in(context, crate::governor::Phase::FrobeniusBasis, || {
        crate::governor::estimate::evaluated_basis(values, components, fine)
    })
}

/// The physical endpoint basis streamed at each matching point of a checked
/// match: the values there split at the match's cut, the per-column parts of
/// its source defect, and (from the first pass) the orders the projection
/// reads. A retreat to a nearer point streams the basis again, with the same
/// recurrence and so the same coefficients.
///
/// Each pass is admitted in the fit's governor as the infinity stream is
/// ([`crate::governor::Phase::FrobeniusStream`]: its running column, resonant
/// eliminations and digest), and what the endpoint keeps between passes (the
/// prefix and the latest digest) stays charged until it is dropped. D0471's
/// sixteen 142-master endpoint streams ran ungoverned, each holding up to a
/// 217 MiB resonant cache and a 71 MB prefix and digest outside every
/// admission (Review E6 H1).
pub(super) struct StreamedEndpoint<'a> {
    preparation: &'a PreparedFrobenius,
    precision: Precision,
    parameters: &'a ahash::HashMap<Atom, C>,
    order: usize,
    context: &'a RunContext,
    exponents: Vec<Atom>,
    orders: usize,
    top: usize,
    /// The point, cut and digest of the latest pass.
    latest: RefCell<(C, usize, Digest)>,
    /// The orders a projection reads, from the first pass.
    pub(super) prefix: FrobeniusBasis,
    /// The values `prefix` holds.
    prefix_values: u128,
    /// The charge of the prefix and the latest digest.
    charge: RefCell<Option<crate::governor::Reservation>>,
}

impl<'a> StreamedEndpoint<'a> {
    /// Stream the basis [`PreparedFrobenius::evaluate`] would return at
    /// `point`. `lift` lifts and checks the exponents (of a basis without
    /// coefficients); `projection` gives, for the lifted exponents, the
    /// deepest order a projection reads. `top` is
    /// [`DefectRows::top_orders`] of the defect rows. `Ok(None)` when the
    /// full basis must be evaluated instead.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn new(
        preparation: &'a PreparedFrobenius,
        precision: Precision,
        parameters: &'a ahash::HashMap<Atom, C>,
        order: usize,
        context: &'a RunContext,
        top: usize,
        point: &C,
        lift: impl FnOnce(&mut FrobeniusBasis) -> Result<()>,
        projection: impl FnOnce(&FrobeniusBasis) -> usize,
    ) -> Result<Option<Self>> {
        let Some(stream) = preparation.stream(precision, parameters, order, context)? else {
            return Ok(None);
        };
        let mut lifted = skeleton(stream.exponents(), precision);
        // An exponent that does not lift is raised after the recurrence's
        // own errors, as the full evaluation raises it.
        if lift(&mut lifted).is_err() {
            return Ok(None);
        }
        let orders = stream.len();
        let span = orders - (order + 1);
        let prefix = projection(&lifted)
            .saturating_add(1 + span)
            .min(orders);
        let exponents = lifted
            .columns
            .into_iter()
            .map(|c| c.exponent)
            .collect::<Vec<_>>();
        let cut = truncated_powers(orders);
        let columns = exponents.len();
        let admitted = admit_stream(
            context,
            &stream,
            columns,
            orders,
            digest_values(columns, prefix, 1, 1, top),
            precision,
        )?;
        let Some(digest) = Self::pass(&exponents, precision, parameters, top, point, cut, prefix, stream)? else {
            return Ok(None);
        };
        // The prefix and the digest are held while the match and the
        // projection read them: charge what they hold (prefix included).
        let admitted_bytes = admitted.as_ref().map(crate::governor::Reservation::bytes);
        let charge = charge_digest(admitted, &digest, precision);
        crate::ode::transport_trace::record("endpoint_digest", || {
            serde_json::json!({
                "columns": columns,
                "bits": precision.bits,
                "orders": orders,
                "prefix_orders": prefix,
                "top": top,
                "held_values": digest.held_values().to_string(),
                "admitted_bytes": admitted_bytes,
                "charged_bytes": charge.as_ref().map(crate::governor::Reservation::bytes),
            })
        });
        let mut endpoint = Self {
            preparation,
            precision,
            parameters,
            order,
            context,
            exponents,
            orders,
            top,
            latest: RefCell::new((point.clone(), cut, digest)),
            prefix: skeleton(Vec::new(), precision),
            prefix_values: 0,
            charge: RefCell::new(charge),
        };
        endpoint.prefix = endpoint.latest.get_mut().2.prefix(precision);
        endpoint.prefix_values = held_values(&endpoint.prefix);
        Ok(Some(endpoint))
    }

    #[allow(clippy::too_many_arguments)]
    fn pass(
        exponents: &[Atom],
        precision: Precision,
        parameters: &ahash::HashMap<Atom, C>,
        top: usize,
        point: &C,
        cut: usize,
        prefix: usize,
        stream: crate::frobenius::stream::BasisStream<'_>,
    ) -> Result<Option<Digest>> {
        let request = PointRequest {
            precision,
            parameters: parameters.clone(),
            z: point.clone(),
            cut: Some(cut),
        };
        let mut digest = Digest::new(
            exponents.to_vec(),
            prefix,
            vec![request],
            vec![DefectRequest {
                precision,
                parameters: parameters.clone(),
                z: point.clone(),
                top,
            }],
        );
        stream.run(&mut digest)?;
        Ok(Some(digest))
    }

    /// The digest at `point` and `cut`, streaming the basis there if the
    /// latest pass was elsewhere.
    fn at(&self, point: &C, cut: usize) -> Result<std::cell::Ref<'_, Digest>> {
        let current = {
            let latest = self.latest.borrow();
            latest.0 == *point && latest.1 == cut
        };
        if !current {
            let stream = self
                .preparation
                .stream(self.precision, self.parameters, self.order, self.context)?
                .ok_or_else(|| {
                    Error::Numerical("the endpoint transformation no longer evaluates".into())
                })?;
            if stream.exponents().len() != self.exponents.len() || stream.len() != self.orders {
                return Err(Error::Numerical("the endpoint basis changed between passes".into()));
            }
            let columns = self.exponents.len();
            // Admitted next to the charge of the latest pass, which it
            // replaces once it has finished.
            let admitted = admit_stream(
                self.context,
                &stream,
                columns,
                self.orders,
                digest_values(columns, 0, 1, 1, self.top),
                self.precision,
            )?;
            let digest = Self::pass(
                &self.exponents,
                self.precision,
                self.parameters,
                self.top,
                point,
                cut,
                0,
                stream,
            )?
            .ok_or_else(|| {
                Error::Numerical("a real endpoint coordinate needs the full basis".into())
            })?;
            let held = self.prefix_values.saturating_add(digest.held_values());
            *self.latest.borrow_mut() = (point.clone(), cut, digest);
            if let Some(charge) = self.charge.borrow_mut().as_mut() {
                charge.resize(crate::governor::estimate::retained(held, self.precision));
            }
            drop(admitted);
        }
        Ok(std::cell::Ref::map(self.latest.borrow(), |(_, _, digest)| digest))
    }
}

impl EndpointBasis for StreamedEndpoint<'_> {
    fn precision(&self) -> Precision {
        self.precision
    }

    fn orders(&self) -> Result<usize> {
        Ok(self.orders)
    }

    fn split(
        &self,
        point: &C,
        _parameters: &ahash::HashMap<Atom, C>,
        cut: usize,
    ) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)> {
        self.at(point, cut)?.split(0)
    }

    fn deficit(
        &self,
        rows: &DefectRows,
        _parameters: &ahash::HashMap<Atom, C>,
        constants: &[C],
        point: &C,
        tolerance: &Float,
    ) -> Result<f64> {
        let latest = self.latest.borrow();
        if latest.0 != *point {
            return Err(Error::InvalidInput(
                "a streamed endpoint defect is read at its matching point".into(),
            ));
        }
        latest.2.defect(0, rows, constants, tolerance)?.deficit()
    }
}

/// A regenerated basis as a nearer infinity match reads it: its exponents
/// and its values at the candidate points, or the full basis.
pub(super) enum CheckBasis {
    /// The full basis, and the charge of what it holds while it is held
    /// past the admission that evaluated it ([`Self::full`]).
    Full {
        basis: FrobeniusBasis,
        _charge: Option<crate::governor::Reservation>,
    },
    Points {
        exponents: Vec<Atom>,
        digest: Digest,
        /// The charge of the digest (see [`admit_stream`]).
        _charge: Option<crate::governor::Reservation>,
    },
}

impl CheckBasis {
    /// A full regenerated basis held by the nearer match past the
    /// admission that evaluated it, its coefficients charged in the fit's
    /// governor ([`crate::governor::Phase::FrobeniusBasis`]) for as long as
    /// it is held, as a streamed one's digest is (Review E7 L6).
    pub(super) fn full(basis: FrobeniusBasis, context: &RunContext) -> Self {
        let _charge = context.symbolic_dags().map(|dags| {
            dags.governor().charge(
                crate::governor::Phase::FrobeniusBasis,
                crate::governor::estimate::retained(held_values(&basis), basis.precision),
            )
        });
        Self::Full { basis, _charge }
    }

    pub(super) fn exponents(&self) -> Vec<&Atom> {
        match self {
            Self::Full { basis, .. } => basis.columns.iter().map(|c| &c.exponent).collect(),
            Self::Points { exponents, .. } => exponents.iter().collect(),
        }
    }

    /// The values at point `index` of the requested points: at `z` with
    /// `parameters`, for a full basis at its own precision.
    pub(super) fn matrix(
        &self,
        index: usize,
        z: &C,
        parameters: &ahash::HashMap<Atom, C>,
    ) -> Result<Vec<Vec<C>>> {
        match self {
            Self::Full { basis, .. } => basis.evaluate(z, parameters),
            Self::Points { digest, .. } => digest.matrix(index),
        }
    }
}

/// Stream the basis [`PreparedFrobenius::evaluate`] gives at `precision`
/// and `order` to the points `z` (evaluated at `w` with `w_parameters`).
/// `lift` lifts and checks the exponents of a basis without coefficients.
/// `Ok(None)` when the full basis must be evaluated instead. The stream is
/// admitted in the fit's governor and its digest charged while it is held.
#[allow(clippy::too_many_arguments)]
pub(super) fn stream_points(
    preparation: &PreparedFrobenius,
    precision: Precision,
    parameters: &ahash::HashMap<Atom, C>,
    order: usize,
    context: &RunContext,
    points: &[C],
    w: Precision,
    w_parameters: &ahash::HashMap<Atom, C>,
    lift: impl FnOnce(&mut FrobeniusBasis) -> Result<()>,
) -> Result<Option<CheckBasis>> {
    let requests = points
        .iter()
        .map(|z| PointRequest {
            precision: w,
            parameters: w_parameters.clone(),
            z: z.clone(),
            cut: None,
        })
        .collect::<Vec<_>>();
    let Some(stream) = preparation.stream(precision, parameters, order, context)? else {
        return Ok(None);
    };
    let mut lifted = skeleton(stream.exponents(), precision);
    if lift(&mut lifted).is_err() {
        return Ok(None);
    }
    let exponents = lifted
        .columns
        .into_iter()
        .map(|c| c.exponent)
        .collect::<Vec<_>>();
    let columns = exponents.len();
    // The points' states are held at `w`.
    let widest = Precision {
        bits: precision.bits.max(w.bits),
    };
    let admitted = admit_stream(
        context,
        &stream,
        columns,
        stream.len(),
        digest_values(columns, 0, requests.len(), 0, 0),
        widest,
    )?;
    let mut digest = Digest::new(exponents.clone(), 0, requests, Vec::new());
    stream.run(&mut digest)?;
    let _charge = charge_digest(admitted, &digest, widest);
    Ok(Some(CheckBasis::Points {
        exponents,
        digest,
        _charge,
    }))
}

/// The complete infinity basis streamed past a boundary match: its lifted
/// exponents and its digest at the points of [`InfinityPoints`].
pub(super) struct StreamedInfinity {
    pub(super) precision: Precision,
    pub(super) exponents: Vec<Atom>,
    pub(super) digest: Digest,
    /// The nearer-match candidates the digest holds, by index into the
    /// flow's candidates.
    pub(super) candidates: std::ops::Range<usize>,
    /// Whether requests 0 are the outer start's; the candidates' follow.
    start: bool,
    /// The charge of the digest of a further candidates' stream
    /// ([`stream_candidates`]); the flow charges the first stream's itself.
    _charge: Option<crate::governor::Reservation>,
}

impl StreamedInfinity {
    /// The point request at candidate `index`'s start (or, with
    /// `reference`, its reference); `None` for a candidate not held.
    pub(super) fn candidate_point(&self, index: usize, reference: bool) -> Option<usize> {
        self.candidates.contains(&index).then(|| {
            usize::from(self.start) + 2 * (index - self.candidates.start) + usize::from(reference)
        })
    }

    /// The defect request at candidate `index`'s start; `None` for a
    /// candidate not held.
    pub(super) fn candidate_defect(&self, index: usize) -> Option<usize> {
        self.candidates
            .contains(&index)
            .then(|| usize::from(self.start) + index - self.candidates.start)
    }
}

/// Where a flow reads its complete infinity basis besides the boundary
/// match: at the outer `start` (point and defect request 0, at the basis
/// precision with `parameters`, as `evaluate` and the outer-start check read
/// it) and, with `check`, at the nearer-match candidates `streamed` (their
/// indices into `candidates`; per candidate, point requests at its start and
/// reference and a defect request at its start, in candidate order after the
/// outer start's, at the check precision with its parameters). Without a
/// `start` only the candidates are streamed.
pub(super) struct InfinityPoints<'a> {
    pub(super) start: Option<&'a C>,
    pub(super) parameters: &'a ahash::HashMap<Atom, C>,
    pub(super) candidates: &'a [MatchingPoints],
    pub(super) streamed: std::ops::Range<usize>,
    pub(super) check: Option<(Precision, ahash::HashMap<Atom, C>)>,
    pub(super) top: usize,
}

/// Stream the basis [`PreparedFrobenius::evaluate`] gives at `precision`
/// and `order`, keeping what `retention` states and the values at `points`.
/// `lift` lifts and checks the exponents of a basis without coefficients;
/// they must be those the retention was planned for. `Ok(None)` when the
/// full basis must be evaluated instead: an exponent that does not lift or
/// differs, a transformation that fails to evaluate, or coefficients the
/// full basis would reject.
#[allow(clippy::too_many_arguments)]
pub(super) fn stream_infinity(
    preparation: &PreparedFrobenius,
    precision: Precision,
    parameters: &ahash::HashMap<Atom, C>,
    order: usize,
    context: &RunContext,
    retention: &Retention,
    points: &InfinityPoints<'_>,
    lift: impl FnOnce(&mut FrobeniusBasis) -> Result<()>,
) -> Result<Option<(RetainedBasis, StreamedInfinity)>> {
    let streamed = stream_outer(
        preparation,
        precision,
        parameters,
        order,
        context,
        &retention.exponents,
        Some(retention),
        points,
        lift,
        false,
    )?;
    Ok(streamed.and_then(|(kept, outer)| Some((kept?, outer))))
}

/// The values of the basis [`stream_infinity`] streamed at further
/// candidates `points.streamed` (without an outer start), streamed again
/// with the same recurrence and so the same coefficients. `exponents` are
/// the lifted exponents of the first stream. `Ok(None)` when the full basis
/// must be evaluated instead. The stream is admitted in the fit's governor
/// and its digest charged while it is held (the first stream is admitted by
/// its caller, with the coefficients it retains).
#[allow(clippy::too_many_arguments)]
pub(super) fn stream_candidates(
    preparation: &PreparedFrobenius,
    precision: Precision,
    parameters: &ahash::HashMap<Atom, C>,
    order: usize,
    context: &RunContext,
    exponents: &[Atom],
    points: &InfinityPoints<'_>,
    lift: impl FnOnce(&mut FrobeniusBasis) -> Result<()>,
) -> Result<Option<StreamedInfinity>> {
    let streamed = stream_outer(
        preparation,
        precision,
        parameters,
        order,
        context,
        exponents,
        None,
        points,
        lift,
        true,
    )?;
    Ok(streamed.map(|(_, outer)| outer))
}

#[allow(clippy::too_many_arguments)]
fn stream_outer(
    preparation: &PreparedFrobenius,
    precision: Precision,
    parameters: &ahash::HashMap<Atom, C>,
    order: usize,
    context: &RunContext,
    expected: &[Atom],
    retention: Option<&Retention>,
    points: &InfinityPoints<'_>,
    lift: impl FnOnce(&mut FrobeniusBasis) -> Result<()>,
    govern: bool,
) -> Result<Option<(Option<RetainedBasis>, StreamedInfinity)>> {
    let at = |p: Precision, point: &C| p.div(&p.i(1), point);
    let mut requests = Vec::new();
    let mut defects = Vec::new();
    if let Some(start) = points.start {
        let z = at(precision, start);
        requests.push(PointRequest {
            precision,
            parameters: points.parameters.clone(),
            z: z.clone(),
            cut: None,
        });
        defects.push(DefectRequest {
            precision,
            parameters: points.parameters.clone(),
            z,
            top: points.top,
        });
    }
    let candidates = match &points.check {
        Some((w, w_parameters)) => {
            for candidate in &points.candidates[points.streamed.clone()] {
                for point in [&candidate.start, &candidate.reference] {
                    requests.push(PointRequest {
                        precision: *w,
                        parameters: w_parameters.clone(),
                        z: at(*w, point),
                        cut: None,
                    });
                }
                defects.push(DefectRequest {
                    precision: *w,
                    parameters: w_parameters.clone(),
                    z: at(*w, &candidate.start),
                    top: points.top,
                });
            }
            points.streamed.clone()
        }
        None => points.streamed.start..points.streamed.start,
    };
    let Some(stream) = preparation.stream(precision, parameters, order, context)? else {
        return Ok(None);
    };
    let mut lifted = skeleton(stream.exponents(), precision);
    if lift(&mut lifted).is_err() {
        return Ok(None);
    }
    let exponents = lifted
        .columns
        .into_iter()
        .map(|c| c.exponent)
        .collect::<Vec<_>>();
    if exponents != expected {
        return Ok(None);
    }
    let columns = exponents.len();
    // The candidates' states are held at their check precision.
    let widest = Precision {
        bits: precision
            .bits
            .max(points.check.as_ref().map_or(0, |(w, _)| w.bits)),
    };
    let admitted = if govern {
        admit_stream(
            context,
            &stream,
            columns,
            stream.len(),
            digest_values(columns, 0, requests.len(), defects.len(), points.top),
            widest,
        )?
    } else {
        None
    };
    let mut digest = Digest::new(exponents.clone(), 0, requests, defects);
    if let Some(retention) = retention {
        digest = digest.with_retention(retention.clone());
    }
    stream.run(&mut digest)?;
    if digest.validate().is_err() {
        return Ok(None);
    }
    let _charge = charge_digest(admitted, &digest, widest);
    let kept = match retention {
        Some(_) => match digest.retained(precision) {
            Some(kept) => Some(kept),
            None => return Ok(None),
        },
        None => None,
    };
    Ok(Some((
        kept,
        StreamedInfinity {
            precision,
            exponents,
            digest,
            candidates,
            start: points.start.is_some(),
            _charge,
        },
    )))
}

#[cfg(test)]
#[path = "streamed_bases_tests.rs"]
mod tests;
