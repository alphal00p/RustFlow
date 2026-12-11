//! A full numerical Frobenius basis streamed to the consumers that read it.
//!
//! A flow reads its bases at a few points (matching and transport points),
//! for a source-defect check at a few of them, and through the lowest orders
//! of every column (projections, boundary plans). Holding the whole basis for
//! that costs `columns * orders * logs * components` values per basis; for a
//! 54-master system at series order 80 this is tens of megabytes per worker.
//!
//! A [`BasisStream`] runs the recurrence of [`PreparedFrobenius::evaluate`]
//! and hands every transformed order, once final, to a [`BasisSink`]. A
//! [`Digest`] is the sink that keeps what its consumers stated up front: the
//! values of every column at each requested point (optionally split at a
//! power, as [`FrobeniusBasis::evaluate_split`]), the per-column parts of a
//! source-defect check at each requested point, and a prefix of orders.
//!
//! Point values are accumulated order by order with the operations of
//! [`FrobeniusBasis::evaluate`] in the same order, so they are the same bits.
//! A point where `evaluate` would take its real Horner form (a real
//! coordinate in `(0, 1]`) is not streamed: its caller evaluates the full
//! basis. The source defect needs the matched constants, which a match
//! computes from this very pass; the streamed check therefore keeps each
//! column's evaluated sums and majorants and combines them with the
//! constants afterwards (see [`DefectReport`] and [`Digest::defect`]).
use super::defect::{DefectReport, DefectRows};
use super::recurrence::TransformTerms;
use super::*;
use std::collections::VecDeque;
use symbolica::domains::float::Float;

/// Receives the transformed orders of a full basis: order `k` of column
/// `column`, its rows by logarithm power, once final. A column's orders
/// arrive in increasing order; the columns of one eigenspace interleave.
pub(crate) trait BasisSink {
    fn order(&mut self, column: usize, k: usize, rows: &[Vec<C>]) -> Result<()>;
    /// Every order of `column` has arrived.
    fn column(&mut self, _column: usize) -> Result<()> {
        Ok(())
    }
    /// Forget every order received, for the basis to stream again from
    /// the start; `false` if the sink cannot.
    fn restart(&mut self) -> bool {
        false
    }
}

/// A full numerical basis ready to stream: the recurrence's rows and the
/// basis transformation are evaluated, the recurrence has not run.
pub(crate) struct BasisStream<'a> {
    prepared: &'a PreparedFrobenius,
    p: Precision,
    values: &'a ahash::HashMap<Atom, C>,
    order: usize,
    strict: bool,
    context: &'a RunContext,
    admission: FullBasisAdmission,
    rows: std::sync::Arc<ExactRows>,
    terms: TransformTerms<C>,
}

impl PreparedFrobenius {
    /// Prepare to stream the basis [`Self::evaluate`] returns. The same
    /// admission and row checks run first. `Ok(None)` when the basis
    /// transformation fails to evaluate: the full evaluation then returns
    /// the error the recurrence or the transformation raises first.
    pub(crate) fn stream<'a>(
        &'a self,
        p: Precision,
        values: &'a ahash::HashMap<Atom, C>,
        order: usize,
        context: &'a RunContext,
    ) -> Result<Option<BasisStream<'a>>> {
        let strict = false;
        let mut admission = FullBasisAdmission::new(self, p, order, strict);
        let (rows, source_values) =
            self.numerical_rows(p, values, order, context, strict, Some(&admission))?;
        admission.source_values = source_values;
        let Ok(terms) = self.numerical_transform_terms(
            p,
            values,
            order,
            context,
            strict,
            &rows.prepared,
            &admission,
        ) else {
            return Ok(None);
        };
        Ok(Some(BasisStream {
            prepared: self,
            p,
            values,
            order,
            strict,
            context,
            admission,
            rows,
            terms,
        }))
    }
}

impl BasisStream<'_> {
    /// The exponents of the basis columns, in column order.
    pub(crate) fn exponents(&self) -> Vec<Atom> {
        self.prepared
            .eigenspaces
            .iter()
            .flat_map(|space| {
                let exponent = super::recurrence::transformed_exponent(&space.exponent, self.terms.low);
                std::iter::repeat_n(exponent, space.leading.len())
            })
            .collect()
    }

    /// The number of orders of every column.
    pub(crate) fn len(&self) -> usize {
        self.order + 1 + self.terms.span()
    }

    /// Run the recurrence into `sink`.
    pub(crate) fn run(self, sink: &mut dyn BasisSink) -> Result<()> {
        self.prepared.numerical_recurrence_stream(
            self.p,
            self.values,
            self.order,
            self.context,
            self.strict,
            &self.rows.prepared,
            &self.admission,
            &self.terms,
            sink,
        )
    }
}

/// Values of the columns at a point, as [`FrobeniusBasis::evaluate`] (or
/// [`FrobeniusBasis::evaluate_split`] at `cut`) gives them with the basis
/// precision set to `precision`.
pub(crate) struct PointRequest {
    pub(crate) precision: Precision,
    pub(crate) parameters: ahash::HashMap<Atom, C>,
    pub(crate) z: C,
    pub(crate) cut: Option<usize>,
}

impl PointRequest {
    /// Whether `evaluate` could take its real Horner form at this point.
    pub(crate) fn may_be_real(&self) -> bool {
        let p = self.precision;
        self.z.im.is_zero() && self.z.re > p.real(0) && self.z.re <= p.real(1)
    }
}

/// The per-column parts of a source-defect check at `z`, evaluated with
/// `precision`. `top` is the number of highest orders the omitted powers
/// read ([`DefectRows::top_orders`]).
pub(crate) struct DefectRequest {
    pub(crate) precision: Precision,
    pub(crate) parameters: ahash::HashMap<Atom, C>,
    pub(crate) z: C,
    pub(crate) top: usize,
}

/// What a set of consumers reads of one basis, kept while it streams.
pub(crate) struct Digest {
    n: usize,
    exponents: Vec<Atom>,
    prefix_orders: usize,
    prefix: Vec<Vec<Vec<Vec<C>>>>,
    lengths: Vec<usize>,
    finished: Vec<bool>,
    dimensions: bool,
    nonfinite: bool,
    points: Vec<PointState>,
    defects: Vec<DefectState>,
    retained: Option<(Retention, Vec<RetainedColumn>)>,
}

/// The coefficients a boundary plan and match read of a basis whose columns
/// have these `exponents`, kept while it streams: every component of the
/// lowest `dense[j]` orders of column `j`, and at every later order the
/// nonzero coefficients of its `rows[j]` components (in increasing order).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Retention {
    pub(crate) exponents: Vec<Atom>,
    pub(crate) dense: Vec<usize>,
    pub(crate) rows: Vec<Vec<usize>>,
}

/// What a [`Retention`] kept of a streamed basis.
#[derive(Debug)]
pub(crate) struct RetainedBasis {
    pub(crate) precision: Precision,
    n: usize,
    zero: C,
    columns: Vec<RetainedColumn>,
    /// Set by any read of a coefficient that was not kept.
    missed: std::cell::Cell<bool>,
}

#[derive(Debug, Default)]
struct RetainedColumn {
    exponent: Atom,
    /// `dense[k][l][i]`, all components of the lowest orders.
    dense: Vec<Vec<Vec<C>>>,
    /// The components kept at the later orders.
    rows: Vec<usize>,
    /// Each later order: its logarithm count, and the nonzero coefficients
    /// `(component, log, value)` of the kept components, in that order.
    tail: Vec<(usize, Vec<(usize, usize, C)>)>,
}

/// Test switch and counters of retained infinity bases: `FULL` makes a flow
/// build its complete infinity basis in full, `RETAINED` counts boundary
/// matches on a retained basis and `MISSED` reads outside one. `LOCK`
/// serializes the tests that set the switch.
#[cfg(test)]
pub(crate) mod retention_stats {
    use std::sync::atomic::{AtomicBool, AtomicUsize};
    pub(crate) static FULL: AtomicBool = AtomicBool::new(false);
    pub(crate) static RETAINED: AtomicUsize = AtomicUsize::new(0);
    pub(crate) static MISSED: AtomicUsize = AtomicUsize::new(0);
    pub(crate) static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
}

/// The message of a read outside a [`RetainedBasis`]: the reader falls back
/// to the full basis.
pub(crate) const RETENTION_MISS: &str = "a boundary read a coefficient its retained basis did not keep";

impl RetainedBasis {
    pub(crate) fn columns(&self) -> usize {
        self.columns.len()
    }

    /// The number of components of each coefficient row.
    pub(crate) fn components(&self) -> usize {
        self.n
    }

    pub(crate) fn exponent(&self, column: usize) -> &Atom {
        &self.columns[column].exponent
    }

    pub(crate) fn orders(&self, column: usize) -> usize {
        let column = &self.columns[column];
        column.dense.len() + column.tail.len()
    }

    /// The logarithm count of order `k` of `column`, `None` past its end.
    pub(crate) fn logs(&self, column: usize, k: usize) -> Option<usize> {
        let column = &self.columns[column];
        match column.dense.get(k) {
            Some(rows) => Some(rows.len()),
            None => column.tail.get(k - column.dense.len()).map(|(logs, _)| *logs),
        }
    }

    /// Coefficient `[k][l][i]` of `column` (`l` below [`Self::logs`]), or
    /// `None` (and the miss recorded) if it was not kept.
    pub(crate) fn value(&self, column: usize, k: usize, l: usize, i: usize) -> Option<&C> {
        let kept = &self.columns[column];
        if let Some(rows) = kept.dense.get(k) {
            return Some(&rows[l][i]);
        }
        let Some((_, entries)) = kept.tail.get(k - kept.dense.len()) else {
            self.miss();
            return None;
        };
        if kept.rows.binary_search(&i).is_err() {
            self.miss();
            return None;
        }
        Some(
            match entries.binary_search_by(|(c, log, _)| (*c, *log).cmp(&(i, l))) {
                Ok(at) => &entries[at].2,
                Err(_) => &self.zero,
            },
        )
    }

    /// Calls `f(i)` for each component `i`, increasing, nonzero in some
    /// logarithm at order `k` of `column`. Past the lowest orders only the
    /// kept components are visited.
    pub(crate) fn nonzero_components(&self, column: usize, k: usize, f: &mut dyn FnMut(usize)) {
        let kept = &self.columns[column];
        if let Some(rows) = kept.dense.get(k) {
            for i in 0..self.n {
                if rows.iter().any(|row| row[i] != self.zero) {
                    f(i);
                }
            }
        } else if let Some((_, entries)) = kept.tail.get(k - kept.dense.len()) {
            let mut last = None;
            for (i, _, _) in entries {
                if last != Some(*i) {
                    last = Some(*i);
                    f(*i);
                }
            }
        }
    }

    /// Calls `f(k)` for each order `k`, increasing, at which component `i`
    /// of `column` is nonzero in some logarithm. `false` (and the miss
    /// recorded) if that component was not kept at every order.
    pub(crate) fn nonzero_orders(&self, column: usize, i: usize, f: &mut dyn FnMut(usize)) -> bool {
        let kept = &self.columns[column];
        if !kept.tail.is_empty() && kept.rows.binary_search(&i).is_err() {
            self.miss();
            return false;
        }
        for (k, rows) in kept.dense.iter().enumerate() {
            if rows.iter().any(|row| row[i] != self.zero) {
                f(k);
            }
        }
        for (t, (_, entries)) in kept.tail.iter().enumerate() {
            if entries.iter().any(|(c, _, _)| *c == i) {
                f(kept.dense.len() + t);
            }
        }
        true
    }

    /// Whether a read missed a coefficient that was not kept.
    pub(crate) fn missed(&self) -> bool {
        self.missed.get()
    }

    fn miss(&self) {
        #[cfg(test)]
        if !self.missed.get() {
            retention_stats::MISSED.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        }
        self.missed.set(true);
    }

    /// The number of coefficient values held.
    #[cfg(test)]
    pub(crate) fn values(&self) -> usize {
        self.columns
            .iter()
            .map(|c| {
                c.dense.iter().flatten().map(Vec::len).sum::<usize>()
                    + c.tail.iter().map(|(_, e)| e.len()).sum::<usize>()
            })
            .sum()
    }
}

/// Running sums `sum[i] = p.add(&sum[i], &p.mul(a, b))` of one column. With
/// the native kernel they are held in allocation-free registers
/// ([`crate::numeric::kernel`], the same operations, so the same values);
/// a faster kernel changes only this type.
#[cfg(feature = "native")]
struct Sums {
    kernel: crate::numeric::kernel::Kernel,
    values: Vec<crate::numeric::kernel::Raw>,
}

#[cfg(feature = "native")]
impl Sums {
    fn new(p: Precision, n: usize) -> Self {
        Self {
            kernel: crate::numeric::kernel::Kernel::new(p),
            values: (0..n).map(|_| crate::numeric::kernel::Raw::zero(p)).collect(),
        }
    }

    #[inline]
    fn mul_add(&mut self, i: usize, a: &C, b: &C) {
        self.kernel.mul_add(&mut self.values[i], a, b);
    }

    fn get(&self, i: usize) -> C {
        self.values[i].to_complex()
    }
}

#[cfg(not(feature = "native"))]
struct Sums {
    p: Precision,
    values: Vec<C>,
}

#[cfg(not(feature = "native"))]
impl Sums {
    fn new(p: Precision, n: usize) -> Self {
        Self {
            p,
            values: vec![p.zero(); n],
        }
    }

    #[inline]
    fn mul_add(&mut self, i: usize, a: &C, b: &C) {
        self.values[i] = self.p.add(&self.values[i], &self.p.mul(a, b));
    }

    fn get(&self, i: usize) -> C {
        self.values[i].clone()
    }
}

struct PointState {
    request: PointRequest,
    log: Result<C>,
    /// Per column: `(power, low, high)`, or the exponent's evaluation error.
    columns: Vec<Option<Result<(C, Sums, Sums)>>>,
}

struct DefectState {
    request: DefectRequest,
    setup: Result<DefectSetup>,
    columns: Vec<Option<Result<ColumnDefect>>>,
}

struct DefectSetup {
    log: C,
    r: Float,
    lr: Float,
}

/// One column's share of a source-defect check: its evaluated sums of the
/// solution and of `theta` of it, with their no-cancellation majorants, its
/// logarithm count per order and its highest orders.
struct ColumnDefect {
    lambda: C,
    prefactor: C,
    weight: Float,
    zk: C,
    rk: Float,
    y: Sums,
    theta: Sums,
    y_major: Vec<Float>,
    theta_major: Vec<Float>,
    logs: Vec<usize>,
    top: VecDeque<Vec<Vec<C>>>,
}

impl Digest {
    /// A digest of a basis with these column `exponents` (lifted as its
    /// consumers read them), keeping the first `prefix_orders` orders.
    pub(crate) fn new(
        exponents: Vec<Atom>,
        prefix_orders: usize,
        points: Vec<PointRequest>,
        defects: Vec<DefectRequest>,
    ) -> Self {
        let n = exponents.len();
        Self {
            n,
            prefix_orders,
            prefix: vec![Vec::new(); n],
            lengths: vec![0; n],
            finished: vec![false; n],
            dimensions: false,
            nonfinite: false,
            points: points
                .into_iter()
                .map(|request| PointState {
                    log: super::evaluate::logarithm(request.precision, &request.z, 0),
                    request,
                    columns: (0..n).map(|_| None).collect(),
                })
                .collect(),
            defects: defects
                .into_iter()
                .map(|request| {
                    let p = request.precision;
                    let z = &request.z;
                    let setup = if !p.finite(z) || *z == p.zero() {
                        Err(Error::InvalidInput(
                            "source defect at a nonzero matching point".into(),
                        ))
                    } else {
                        let log = p.log(z);
                        let r = p.norm(z);
                        let lr = super::defect::circle_log_bound(p, &r);
                        Ok(DefectSetup { log, r, lr })
                    };
                    DefectState {
                        request,
                        setup,
                        columns: (0..n).map(|_| None).collect(),
                    }
                })
                .collect(),
            exponents,
            retained: None,
        }
    }

    /// Also keep the coefficients `retention` states; see
    /// [`Self::retained`].
    pub(crate) fn with_retention(mut self, retention: Retention) -> Self {
        let columns = self
            .exponents
            .iter()
            .zip(&retention.rows)
            .map(|(exponent, rows)| RetainedColumn {
                exponent: exponent.clone(),
                rows: rows.clone(),
                ..Default::default()
            })
            .collect();
        self.retained = Some((retention, columns));
        self
    }

    /// The coefficients kept by [`Self::with_retention`], at `precision`.
    pub(crate) fn retained(&mut self, precision: Precision) -> Option<RetainedBasis> {
        let (_, columns) = self.retained.take()?;
        Some(RetainedBasis {
            precision,
            n: self.n,
            zero: precision.zero(),
            columns,
            missed: std::cell::Cell::new(false),
        })
    }

    /// The coefficient checks of [`FrobeniusBasis::validate`].
    pub(crate) fn validate(&self) -> Result<()> {
        if self.n == 0
            || self.dimensions
            || self.lengths.iter().zip(&self.finished).any(|(&l, &f)| l == 0 || !f)
        {
            return Err(Error::InvalidInput(
                "Frobenius coefficient dimensions".into(),
            ));
        }
        if self.nonfinite {
            return Err(Error::Numerical("nonfinite Frobenius coefficient".into()));
        }
        Ok(())
    }

    /// The number of orders of the shortest column.
    pub(crate) fn len(&self) -> usize {
        self.lengths.iter().copied().min().unwrap_or(0)
    }

    /// The basis truncated to its first `prefix_orders` orders (all of a
    /// shorter column), at `precision`.
    pub(crate) fn prefix(&mut self, precision: Precision) -> FrobeniusBasis {
        FrobeniusBasis {
            columns: self
                .exponents
                .iter()
                .zip(std::mem::take(&mut self.prefix))
                .map(|(exponent, coefficients)| FrobeniusColumn {
                    exponent: exponent.clone(),
                    coefficients,
                })
                .collect(),
            precision,
        }
    }

    /// The point values of request `index`: `(below cut, from cut)`, the
    /// second all zero without a cut, as [`FrobeniusBasis::evaluate_split`].
    pub(crate) fn split(&self, index: usize) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)> {
        self.validate()?;
        let state = &self.points[index];
        let p = state.request.precision;
        if let Err(error) = &state.log {
            return Err(reraise(error));
        }
        let n = self.n;
        let mut low = vec![vec![p.zero(); n]; n];
        let mut high = vec![vec![p.zero(); n]; n];
        for (j, column) in state.columns.iter().enumerate() {
            let (_, a, b) = column
                .as_ref()
                .expect("a validated column has its values")
                .as_ref()
                .map_err(reraise)?;
            for i in 0..n {
                low[i][j] = a.get(i);
                high[i][j] = b.get(i);
            }
        }
        Ok((low, high))
    }

    /// The point values of request `index` without a cut, as
    /// [`FrobeniusBasis::evaluate`].
    pub(crate) fn matrix(&self, index: usize) -> Result<Vec<Vec<C>>> {
        debug_assert!(self.points[index].request.cut.is_none());
        Ok(self.split(index)?.0)
    }

    /// The source-defect check of request `index` for `constants`, as
    /// [`super::defect::defect_report`] of the matched solution, with the
    /// solution and its majorants summed per column before the constants
    /// are applied: the omitted powers are the same bits, the evaluated
    /// residual and the solution scale round differently, and the rounding
    /// bound is that of the per-column sums.
    pub(crate) fn defect(
        &self,
        index: usize,
        rows: &DefectRows,
        constants: &[C],
        tolerance: &Float,
    ) -> Result<DefectReport> {
        let state = &self.defects[index];
        let p = state.request.precision;
        let n = self.n;
        if rows.rows() != n || constants.len() != n {
            return Err(Error::InvalidInput("source defect dimensions".into()));
        }
        let setup = state.setup.as_ref().map_err(reraise)?;
        if rows.top_orders() > state.request.top {
            return Err(Error::InvalidInput(
                "streamed source defect kept too few orders".into(),
            ));
        }
        let zero = p.zero();
        let mut parts = Vec::new();
        for (j, constant) in constants.iter().enumerate() {
            if *constant == zero {
                continue;
            }
            let column = state.columns[j]
                .as_ref()
                .ok_or_else(|| Error::InvalidInput("incomplete streamed source defect".into()))?
                .as_ref()
                .map_err(reraise)?;
            parts.push((j, constant, column));
        }
        let length = self.len();
        let classes = super::defect::streamed_classes(
            p,
            n,
            &self.exponents,
            &parts
                .iter()
                .map(|(j, constant, column)| {
                    (
                        *j,
                        *constant,
                        &column.lambda,
                        &column.logs,
                        &column.top,
                    )
                })
                .collect::<Vec<_>>(),
            length,
        );
        let mut y = vec![p.zero(); n];
        let mut theta = vec![p.zero(); n];
        let mut y_major = vec![p.real(0); n];
        let mut theta_major = vec![p.real(0); n];
        for (_, constant, column) in &parts {
            let size = p.norm(constant);
            for i in 0..n {
                y[i] = p.add(&y[i], &p.mul(constant, &column.y.get(i)));
                theta[i] = p.add(&theta[i], &p.mul(constant, &column.theta.get(i)));
                y_major[i] += size.clone() * &column.y_major[i];
                theta_major[i] += size.clone() * &column.theta_major[i];
            }
        }
        let mut operations = parts.len();
        let mut omitted = vec![p.real(0); n];
        for class in &classes {
            operations += class.operations;
            let weight = &parts[class.first].2.weight;
            super::defect::omitted_powers(
                p,
                rows,
                &class.values,
                &class.theta,
                class.start,
                length,
                class.logs,
                weight,
                &setup.r,
                &setup.lr,
                &mut omitted,
            );
        }
        Ok(super::defect::defect_rows(
            p,
            rows,
            &state.request.z,
            &setup.r,
            &y,
            &theta,
            &y_major,
            &theta_major,
            omitted,
            operations,
            tolerance,
        ))
    }

    fn point_order(state: &mut PointState, exponent: &Atom, n: usize, column: usize, k: usize, rows: &[Vec<C>]) {
        let p = state.request.precision;
        let Ok(log) = &state.log else {
            return;
        };
        let slot = &mut state.columns[column];
        if slot.is_none() {
            *slot = Some(
                p.eval(exponent, &state.request.parameters)
                    .map(|exponent| (p.exp(&p.mul(log, &exponent)), Sums::new(p, n), Sums::new(p, n))),
            );
        }
        let Some(Ok((power, low, high))) = slot else {
            return;
        };
        let values = if state.request.cut.is_some_and(|cut| k >= cut) {
            high
        } else {
            low
        };
        let mut logpower = p.i(1);
        for (index, row) in rows.iter().enumerate() {
            let term_power = if index == 0 {
                power.clone()
            } else {
                p.mul(power, &logpower)
            };
            for (i, value) in row.iter().enumerate().take(n) {
                values.mul_add(i, &term_power, value);
            }
            if index + 1 < rows.len() {
                logpower = p.mul(&logpower, log);
            }
        }
        *power = p.mul(power, &state.request.z);
    }

    fn defect_order(state: &mut DefectState, exponent: &Atom, n: usize, column: usize, k: usize, rows: &[Vec<C>]) {
        let p = state.request.precision;
        let Ok(setup) = &state.setup else {
            return;
        };
        let slot = &mut state.columns[column];
        if slot.is_none() {
            *slot = Some(p.eval(exponent, &state.request.parameters).map(|lambda| {
                let prefactor = p.exp(&p.mul(&lambda, &setup.log));
                let weight = super::defect::circle_power_bound(p, &lambda, &setup.r);
                ColumnDefect {
                    lambda,
                    prefactor,
                    weight,
                    zk: p.i(1),
                    rk: p.real(1),
                    y: Sums::new(p, n),
                    theta: Sums::new(p, n),
                    y_major: vec![p.real(0); n],
                    theta_major: vec![p.real(0); n],
                    logs: Vec::new(),
                    top: VecDeque::new(),
                }
            }));
        }
        let Some(Ok(c)) = slot else {
            return;
        };
        let shift = p.add(&c.lambda, &p.i(k as i64));
        let mut ll = p.i(1);
        let mut lrl = p.real(1);
        for l in 0..rows.len() {
            let factor = p.mul(&p.mul(&c.prefactor, &c.zk), &ll);
            let size = c.rk.clone() * &lrl;
            for i in 0..n {
                let a = &rows[l][i];
                let mut b = p.mul(&shift, a);
                if let Some(next) = rows.get(l + 1) {
                    b = p.add(&b, &p.scale(&next[i], (l + 1) as i64, 1));
                }
                c.y.mul_add(i, &factor, a);
                c.theta.mul_add(i, &factor, &b);
                c.y_major[i] += size.clone() * p.norm(a) * &c.weight;
                c.theta_major[i] += size.clone() * p.norm(&b) * &c.weight;
            }
            ll = p.mul(&ll, &setup.log);
            lrl *= &setup.lr;
        }
        c.zk = p.mul(&c.zk, &state.request.z);
        c.rk *= &setup.r;
        c.logs.push(rows.len());
        if state.request.top > 0 {
            if c.top.len() == state.request.top {
                c.top.pop_front();
            }
            c.top.push_back(rows.to_vec());
        }
    }
}

impl BasisSink for Digest {
    fn restart(&mut self) -> bool {
        let n = self.n;
        self.prefix = vec![Vec::new(); n];
        self.lengths = vec![0; n];
        self.finished = vec![false; n];
        self.dimensions = false;
        self.nonfinite = false;
        for state in &mut self.points {
            state.columns = (0..n).map(|_| None).collect();
        }
        for state in &mut self.defects {
            state.columns = (0..n).map(|_| None).collect();
        }
        if let Some((_, columns)) = &mut self.retained {
            for column in columns {
                column.dense.clear();
                column.tail.clear();
            }
        }
        true
    }

    fn order(&mut self, column: usize, k: usize, rows: &[Vec<C>]) -> Result<()> {
        let n = self.n;
        if column >= n || k != self.lengths[column] {
            self.dimensions = true;
            return Ok(());
        }
        self.lengths[column] += 1;
        if rows.is_empty() || rows.iter().any(|row| row.len() != n) {
            self.dimensions = true;
            return Ok(());
        }
        if rows
            .iter()
            .flatten()
            .any(|value| !value.re.is_finite() || !value.im.is_finite())
        {
            self.nonfinite = true;
        }
        if k < self.prefix_orders {
            self.prefix[column].push(rows.to_vec());
        }
        if let Some((retention, columns)) = &mut self.retained
            && let Some(kept) = columns.get_mut(column)
        {
            if k < retention.dense[column] {
                kept.dense.push(rows.to_vec());
            } else {
                // A coefficient equals zero as `value != zero` decides it.
                let mut entries = Vec::new();
                for &i in &kept.rows {
                    for (l, row) in rows.iter().enumerate() {
                        let value = &row[i];
                        if !(value.re.is_zero() && value.im.is_zero()) {
                            entries.push((i, l, value.clone()));
                        }
                    }
                }
                kept.tail.push((rows.len(), entries));
            }
        }
        let exponent = &self.exponents[column];
        for state in &mut self.points {
            Self::point_order(state, exponent, n, column, k, rows);
        }
        for state in &mut self.defects {
            Self::defect_order(state, exponent, n, column, k, rows);
        }
        Ok(())
    }

    fn column(&mut self, column: usize) -> Result<()> {
        if let Some(finished) = self.finished.get_mut(column) {
            *finished = true;
        }
        Ok(())
    }
}

/// The same error again: a kept evaluation error is raised by each read
/// that needs the value, as the full basis raises it at each evaluation.
fn reraise(error: &Error) -> Error {
    match error {
        Error::InvalidInput(m) => Error::InvalidInput(m.clone()),
        Error::Unsupported(m) => Error::Unsupported(m.clone()),
        Error::Reduction(m) => Error::Reduction(m.clone()),
        Error::IncompleteReduction(m) => Error::IncompleteReduction(m.clone()),
        Error::Numerical(m) => Error::Numerical(m.clone()),
        Error::Limit(m) => Error::Limit(m.clone()),
        Error::Accuracy(m) => Error::Accuracy(m.clone()),
        Error::InsufficientPrecision {
            minimum_bits,
            context,
        } => Error::InsufficientPrecision {
            minimum_bits: *minimum_bits,
            context: context.clone(),
        },
        Error::Cancelled => Error::Cancelled,
        Error::Cache(m) => Error::Cache(m.clone()),
        Error::Io(e) => Error::Io(std::io::Error::new(e.kind(), e.to_string())),
    }
}

#[cfg(test)]
#[path = "stream_tests.rs"]
pub(crate) mod tests;
