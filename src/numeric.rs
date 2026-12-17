#![allow(clippy::needless_range_loop)] // Matrix row/column indexing mirrors the recurrence equations.
//! Fixed working-precision operations on Symbolica's selected arbitrary-precision numbers.
//!
//! Symbolica's ordinary Float arithmetic tracks significant bits. ODE recurrences
//! instead round each operation to an explicit working precision; accuracy is
//! assessed separately by recomputation, never inferred from that precision.
use crate::{Error, Result};
use std::{cell::RefCell, collections::VecDeque};
use symbolica::domains::float::{Complex, Float, RoundingDirection::Nearest};
use symbolica::prelude::*;

pub type ComplexFloat = Complex<Float>;

thread_local! {
    // Recursive boundaries repeatedly request the same gamma arguments at a
    // fixed precision. Keep a small per-worker cache; separate precisions never
    // share results during independent numerical refinement.
    static GAMMA_VALUES: RefCell<VecDeque<(u32, Float, ComplexFloat)>> = const {
        RefCell::new(VecDeque::new())
    };
}

const GAMMA_CACHE_MAX_ENTRIES: usize = 64;
const GAMMA_CACHE_MAX_BYTES: u64 = 8 * 1024 * 1024;

fn gamma_cache_entry_bytes(bits: u32) -> u64 {
    // One argument and the real/imaginary components of the value, plus
    // conservative float/container bookkeeping. The key stores working bits.
    3 * (u64::from(bits).div_ceil(8) + 64)
}

fn remember_gamma(bits: u32, argument: Float, value: ComplexFloat) {
    let bytes = gamma_cache_entry_bytes(bits);
    if bytes > GAMMA_CACHE_MAX_BYTES {
        return;
    }
    GAMMA_VALUES.with(|cache| {
        let mut cache = cache.borrow_mut();
        let mut retained = cache
            .iter()
            .map(|(bits, _, _)| gamma_cache_entry_bytes(*bits))
            .sum::<u64>();
        while cache.len() >= GAMMA_CACHE_MAX_ENTRIES || retained + bytes > GAMMA_CACHE_MAX_BYTES {
            let (bits, _, _) = cache.pop_front().unwrap();
            retained -= gamma_cache_entry_bytes(bits);
        }
        cache.push_back((bits, argument, value));
    });
}

#[cfg(test)]
thread_local! {
    static GAMMA_REQUEST_COUNTS: RefCell<Option<std::collections::HashMap<(u32, Float), usize>>> = const { RefCell::new(None) };
    static GAMMA_EVALUATIONS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

#[cfg(all(test, feature = "native"))]
thread_local! {
    static NATIVE_SCALE_HITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(all(test, feature = "native"))]
fn native_scale_hits() -> usize {
    NATIVE_SCALE_HITS.with(std::cell::Cell::get)
}

#[derive(Clone, Copy, Debug)]
pub struct Precision {
    pub bits: u32,
}

/// `x` is a zero of either sign: numerica's `Float::is_zero`, which compares
/// with the `f64` zero through `mpfr_cmp_d` (converting the zero into a
/// temporary each time), as MPFR's `mpfr_zero_p`, which reads the exponent
/// field. Both are false for a NaN, so every branch taken is the same.
#[inline]
pub(crate) fn exactly_zero(x: &Float) -> bool {
    x.as_raw().is_zero()
}

impl Precision {
    /// Sample the physical midpoint without discarding higher-precision input
    /// coordinates before averaging. This need not be an exact dyadic midpoint
    /// when the endpoints have widely separated binary exponents.
    pub(crate) fn coordinate_midpoint(
        &self,
        a: &ComplexFloat,
        b: &ComplexFloat,
    ) -> Result<ComplexFloat> {
        let bits = [
            self.bits,
            a.re.prec(),
            a.im.prec(),
            b.re.prec(),
            b.im.prec(),
        ]
        .into_iter()
        .max()
        .unwrap()
        .checked_add(1)
        .ok_or_else(|| Error::Limit("midpoint coordinate precision overflow".into()))?;
        let p = Self { bits };
        Ok(p.scale(&p.add(a, b), 1, 2))
    }

    /// Raise a decimal working precision using an integer bit-count hint.
    /// The conversion is conservative and shares `decimal`'s 3322/1000 scale.
    pub(crate) fn refinement_digits(current: u32, minimum_bits: u32) -> Result<u32> {
        let suggested = u64::from(minimum_bits)
            .checked_mul(1000)
            .and_then(|v| v.checked_add(3321))
            .map(|v| v / 3322 + 1)
            .and_then(|v| u32::try_from(v).ok())
            .ok_or_else(|| Error::Limit("precision retry hint overflow".into()))?;
        current
            .checked_add(20)
            .map(|next| next.max(suggested))
            .ok_or_else(|| Error::Limit("precision refinement overflow".into()))
    }

    pub fn decimal(digits: u32) -> Result<Self> {
        let bits = digits
            .checked_mul(3322)
            .and_then(|v| v.checked_add(999))
            .map(|v| v / 1000 + 16)
            .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?;
        if digits == 0 {
            return Err(Error::InvalidInput("precision must be positive".into()));
        }
        Ok(Self { bits })
    }
    pub fn real(&self, v: i64) -> Float {
        Float::with_val(self.bits, v)
    }
    pub fn zero(&self) -> ComplexFloat {
        self.i(0)
    }
    pub fn i(&self, v: i64) -> ComplexFloat {
        Complex::new(self.real(v), self.real(0))
    }
    pub fn complex(&self, re: i64, im: i64) -> ComplexFloat {
        Complex::new(self.real(re), self.real(im))
    }
    pub fn parse(&self, re: &str, im: &str) -> Result<ComplexFloat> {
        Ok(Complex::new(
            Float::parse(re, Some(self.bits)).map_err(Error::InvalidInput)?,
            Float::parse(im, Some(self.bits)).map_err(Error::InvalidInput)?,
        ))
    }
    pub fn rational(&self, value: &Rational) -> ComplexFloat {
        Complex::new(value.to_multi_prec_float(self.bits), self.real(0))
    }
    pub fn round(&self, a: &ComplexFloat) -> ComplexFloat {
        Complex::new(
            Float::with_val(self.bits, a.re.as_raw()),
            Float::with_val(self.bits, a.im.as_raw()),
        )
    }
    pub fn add(&self, a: &ComplexFloat, b: &ComplexFloat) -> ComplexFloat {
        Complex::new(
            a.re.add_round(&b.re, self.bits, Nearest),
            a.im.add_round(&b.im, self.bits, Nearest),
        )
    }
    pub fn neg(&self, a: &ComplexFloat) -> ComplexFloat {
        Complex::new(-a.re.clone(), -a.im.clone())
    }
    pub fn sub(&self, a: &ComplexFloat, b: &ComplexFloat) -> ComplexFloat {
        Complex::new(
            a.re.sub_round(&b.re, self.bits, Nearest),
            a.im.sub_round(&b.im, self.bits, Nearest),
        )
    }
    pub fn mul(&self, a: &ComplexFloat, b: &ComplexFloat) -> ComplexFloat {
        // Keep the same rounded nonzero products as the general formula.
        // Real coefficients occur throughout the Taylor and Frobenius solves;
        // multiplying their exact zero imaginary part only allocates temporaries.
        // Nonfinite operands retain the general IEEE zero-times-infinity behavior.
        if exactly_zero(&b.im) && self.finite(a) && self.finite(b) {
            return Complex::new(
                a.re.mul_round(&b.re, self.bits, Nearest),
                a.im.mul_round(&b.re, self.bits, Nearest),
            );
        }
        if exactly_zero(&a.im) && self.finite(a) && self.finite(b) {
            return Complex::new(
                a.re.mul_round(&b.re, self.bits, Nearest),
                a.re.mul_round(&b.im, self.bits, Nearest),
            );
        }
        let ac = a.re.mul_round(&b.re, self.bits, Nearest);
        let bd = a.im.mul_round(&b.im, self.bits, Nearest);
        let ad = a.re.mul_round(&b.im, self.bits, Nearest);
        let bc = a.im.mul_round(&b.re, self.bits, Nearest);
        Complex::new(
            ac.sub_round(&bd, self.bits, Nearest),
            ad.add_round(&bc, self.bits, Nearest),
        )
    }
    pub fn div(&self, a: &ComplexFloat, b: &ComplexFloat) -> ComplexFloat {
        if exactly_zero(&b.im) && !exactly_zero(&b.re) && self.finite(a) && self.finite(b) {
            // Divide each component directly by the real denominator. This
            // gives the correctly rounded quotient without intermediate
            // products or the extra rounding of the conjugate formula.
            return Complex::new(
                a.re.div_round(&b.re, self.bits, Nearest),
                a.im.div_round(&b.re, self.bits, Nearest),
            );
        }
        let conj = Complex::new(b.re.clone(), -b.im.clone());
        let top = self.mul(a, &conj);
        let den = self.mul(b, &conj).re;
        Complex::new(
            top.re.div_round(&den, self.bits, Nearest),
            top.im.div_round(&den, self.bits, Nearest),
        )
    }
    pub fn scale(&self, a: &ComplexFloat, n: i64, d: i64) -> ComplexFloat {
        // Native integer operands give the same correctly rounded quotient or
        // product without materializing `i(n)`, `i(d)` or a division by one.
        #[cfg(feature = "native")]
        if let Some(value) = kernel::scale(*self, a, n, d) {
            #[cfg(test)]
            NATIVE_SCALE_HITS.with(|hits| hits.set(hits.get() + 1));
            return value;
        }
        if n == 1 && d != 0 && self.finite(a) {
            return self.div(a, &self.i(d));
        }
        self.div(&self.mul(a, &self.i(n)), &self.i(d))
    }
    pub fn norm(&self, a: &ComplexFloat) -> Float {
        if exactly_zero(&a.im) && self.finite(a) {
            return Float::with_val(self.bits, a.re.as_raw()).norm();
        }
        if self.finite(a) {
            let real_square = a.re.mul_round(&a.re, self.bits, Nearest);
            let imaginary_square = a.im.mul_round(&a.im, self.bits, Nearest);
            return real_square
                .add_round(&imaginary_square, self.bits, Nearest)
                .sqrt();
        }
        self.mul(a, &Complex::new(a.re.clone(), -a.im.clone()))
            .re
            .sqrt()
    }
    pub fn exp(&self, a: &ComplexFloat) -> ComplexFloat {
        self.round(&self.round(a).exp())
    }
    pub fn log(&self, a: &ComplexFloat) -> ComplexFloat {
        self.round(&self.round(a).log())
    }
    pub fn pow(&self, a: &ComplexFloat, b: &ComplexFloat) -> ComplexFloat {
        self.exp(&self.mul(b, &self.log(a)))
    }
    pub fn powi(&self, a: &ComplexFloat, n: i64) -> ComplexFloat {
        let mut power = n.unsigned_abs();
        let mut base = self.round(a);
        let mut out = self.i(1);
        while power != 0 {
            if power & 1 != 0 {
                out = self.mul(&out, &base);
            }
            power >>= 1;
            if power != 0 {
                base = self.mul(&base, &base);
            }
        }
        if n < 0 {
            self.div(&self.i(1), &out)
        } else {
            out
        }
    }
    /// Evaluate Gamma through Symbolica's selected arbitrary-precision backend.
    /// Keep the argument symbolic until evaluation so normalization does not
    /// select a different precision for the numeric function.
    pub fn gamma_real(&self, a: &Float) -> Result<ComplexFloat> {
        if !a.is_finite() {
            return Err(Error::Numerical("nonfinite gamma argument".into()));
        }
        let rounded = Float::with_val(self.bits, a.as_raw());
        #[cfg(test)]
        GAMMA_REQUEST_COUNTS.with(|counts| {
            if let Some(counts) = counts.borrow_mut().as_mut() {
                *counts.entry((self.bits, rounded.clone())).or_default() += 1;
            }
        });
        if let Some(value) = GAMMA_VALUES.with(|cache| {
            let mut cache = cache.borrow_mut();
            let index = cache
                .iter()
                .position(|(bits, argument, _)| *bits == self.bits && argument == &rounded)?;
            let entry = cache.remove(index).unwrap();
            let value = entry.2.clone();
            cache.push_back(entry);
            Some(value)
        }) {
            return Ok(value);
        }
        #[cfg(test)]
        GAMMA_EVALUATIONS.with(|evaluations| {
            if let Some(count) = evaluations.get() {
                evaluations.set(Some(count + 1));
            }
        });
        let argument = Atom::var(symbol!("symbolica_amflow::gamma_argument"));
        let expression = symbolica::transcendental::gamma().call(&argument);
        let parameters = ahash::HashMap::from_iter([(argument, rounded.clone())]);
        let value: Float = expression
            .evaluate_with_prec(&parameters, self.bits)
            .map_err(|error| Error::Numerical(format!("gamma evaluation: {error}")))?;
        if !value.is_finite() {
            return Err(Error::Numerical(
                "gamma evaluation reached a pole or exceeded the numeric backend's range".into(),
            ));
        }
        let result = Complex::new(Float::with_val(self.bits, value.as_raw()), self.real(0));
        remember_gamma(self.bits, rounded, result.clone());
        Ok(result)
    }
    pub fn tolerance(&self, digits: u32) -> Float {
        self.powi(&self.i(10), -(digits as i64)).re
    }
    pub fn finite(&self, a: &ComplexFloat) -> bool {
        a.re.is_finite() && a.im.is_finite()
    }
    pub fn close(&self, a: &ComplexFloat, b: &ComplexFloat, digits: u32) -> bool {
        if !self.finite(a) || !self.finite(b) {
            return false;
        }
        let norm = self.norm(a);
        let scale = if norm > self.real(1) {
            norm
        } else {
            self.real(1)
        };
        self.norm(&self.sub(a, b)) <= self.tolerance(digits) * scale
    }
    pub fn eval(
        &self,
        a: &Atom,
        values: &ahash::HashMap<Atom, ComplexFloat>,
    ) -> Result<ComplexFloat> {
        let mut values = values.clone();
        values.insert(
            Atom::var(crate::family::imaginary_parameter()),
            self.complex(0, 1),
        );
        let value = a
            .evaluate_with_prec(&values, self.bits)
            .map_err(|e| Error::Numerical(e.to_string()))?;
        if !self.finite(&value) {
            return Err(Error::Numerical(format!("nonfinite evaluation of {a}")));
        }
        Ok(self.round(&value))
    }
}

#[cfg(test)]
#[path = "numeric/precision_tests.rs"]
mod precision_tests;

#[cfg(test)]
#[path = "numeric/constraint_tests.rs"]
mod constraint_tests;

#[cfg(test)]
#[path = "numeric/constraint_adversarial_tests.rs"]
mod constraint_adversarial_tests;

#[cfg(feature = "native")]
#[path = "numeric/kernel.rs"]
pub(crate) mod kernel;

#[cfg(all(test, feature = "native"))]
#[path = "numeric/kernel_tests.rs"]
mod kernel_tests;

#[cfg(feature = "native")]
#[path = "numeric/fixed.rs"]
pub(crate) mod fixed;

#[cfg(all(test, feature = "native"))]
#[path = "numeric/fixed_tests.rs"]
mod fixed_tests;

#[cfg(feature = "native")]
#[path = "numeric/fixed_ball.rs"]
pub(crate) mod fixed_ball;

/// Pivoted elimination, with all arithmetic at the chosen working precision.
pub fn solve(
    p: Precision,
    mut a: Vec<Vec<ComplexFloat>>,
    mut b: Vec<ComplexFloat>,
) -> Result<Vec<ComplexFloat>> {
    let n = b.len();
    if a.len() != n || a.iter().any(|r| r.len() != n) {
        return Err(Error::InvalidInput("linear system dimensions".into()));
    }
    for k in 0..n {
        let pivot = (k..n)
            .max_by(|&i, &j| {
                p.norm(&a[i][k])
                    .partial_cmp(&p.norm(&a[j][k]))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .unwrap();
        if p.norm(&a[pivot][k]) == p.real(0) {
            return Err(Error::Numerical("singular matching matrix".into()));
        }
        a.swap(k, pivot);
        b.swap(k, pivot);
        for i in k + 1..n {
            let factor = p.div(&a[i][k], &a[k][k]);
            for j in k..n {
                a[i][j] = p.sub(&a[i][j], &p.mul(&factor, &a[k][j]));
            }
            b[i] = p.sub(&b[i], &p.mul(&factor, &b[k]));
        }
    }
    let mut x = vec![p.zero(); n];
    for i in (0..n).rev() {
        let mut v = b[i].clone();
        for (j, xj) in x.iter().enumerate().skip(i + 1) {
            v = p.sub(&v, &p.mul(&a[i][j], xj));
        }
        x[i] = p.div(&v, &a[i][i]);
        if !p.finite(&x[i]) {
            return Err(Error::Numerical("nonfinite linear solution".into()));
        }
    }
    Ok(x)
}

pub(crate) fn solve_constraints(
    p: Precision,
    a: Vec<Vec<ComplexFloat>>,
    b: Vec<ComplexFloat>,
    columns: usize,
) -> Result<Vec<ComplexFloat>> {
    solve_constraints_at_digits(p, a, b, columns, p.bits / 5)
}

pub(crate) fn solve_constraints_at_digits(
    p: Precision,
    a: Vec<Vec<ComplexFloat>>,
    b: Vec<ComplexFloat>,
    columns: usize,
    check_digits: u32,
) -> Result<Vec<ComplexFloat>> {
    solve_constraints_with_precision_hint(p, a, b, columns, check_digits)
        .map_err(|failure| failure.error)
}

#[derive(Debug)]
pub(crate) struct ConstraintFailure {
    pub error: Error,
    pub refined_precision: Option<Precision>,
    /// For inconsistent constraints: the decimal digits by which their
    /// largest relative residual lies below the terms of its equation
    /// (`-log10` of the residual relative to `max(1, |b_k|, max_j |a_kj
    /// x_j|)`), so that a caller can tell a residual the precision left from
    /// a genuine inconsistency. `None` for every other failure.
    pub residual_digits: Option<f64>,
}

impl From<Error> for ConstraintFailure {
    fn from(error: Error) -> Self {
        Self {
            error,
            refined_precision: None,
            residual_digits: None,
        }
    }
}

/// One constraint row by its entries in increasing column order. Columns
/// not listed are zero; listed entries may also be zero.
pub(crate) type ConstraintRow = Vec<(usize, ComplexFloat)>;

pub(crate) fn solve_constraints_with_precision_hint(
    p: Precision,
    a: Vec<Vec<ComplexFloat>>,
    b: Vec<ComplexFloat>,
    columns: usize,
    check_digits: u32,
) -> std::result::Result<Vec<ComplexFloat>, ConstraintFailure> {
    if a.len() != b.len() || a.iter().any(|r| r.len() != columns) {
        return Err(Error::InvalidInput("constraint dimensions".into()).into());
    }
    let rows = a
        .into_iter()
        .map(|row| {
            row.into_iter()
                .enumerate()
                .filter(|(_, v)| !(v.re.is_zero() && v.im.is_zero()))
                .collect()
        })
        .collect();
    solve_sparse_constraints(p, rows, b, columns, check_digits)
}

/// [`solve_constraints_with_precision_hint`] of sparse rows.
///
/// Gauss-Jordan elimination never combines two rows unless one has a
/// nonzero entry in the other's pivot column, so the columns split into
/// the connected components of the rows' supports, and the elimination is
/// that of each component's dense block. The blocks are eliminated in the
/// original column order with the original row positions: a pivot is the
/// last row position of largest norm in its column, and a row swap moves
/// the same rows as in the full matrix. Every entry inside a block takes
/// the same arithmetic in the same order as in the full matrix; outside the
/// blocks the full elimination only adds or subtracts zeros, which leaves
/// every value unchanged. The solution and every residual are therefore the
/// full matrix's values; only the sign of an exact zero can differ.
///
/// That holds for finite operands of the precision `p`. The full
/// elimination rounds a wider operand to `p` when it first subtracts a zero
/// from it, which a block reaches later or never, so wider and non-finite
/// operands take the full elimination itself.
///
/// Memory is that of the blocks and the sparse equations instead of two
/// dense copies of the full matrix, and the work that of the blocks.
pub(crate) fn solve_sparse_constraints(
    p: Precision,
    rows: Vec<ConstraintRow>,
    mut b: Vec<ComplexFloat>,
    columns: usize,
    check_digits: u32,
) -> std::result::Result<Vec<ComplexFloat>, ConstraintFailure> {
    let m = rows.len();
    if m != b.len()
        || rows
            .iter()
            .any(|row| row.windows(2).any(|w| w[0].0 >= w[1].0) || row.last().is_some_and(|e| e.0 >= columns))
    {
        return Err(Error::InvalidInput("constraint dimensions".into()).into());
    }
    let native =
        |v: &ComplexFloat| p.finite(v) && v.re.prec() == p.bits && v.im.prec() == p.bits;
    if !(rows.iter().flatten().all(|(_, v)| native(v)) && b.iter().all(native)) {
        // Infinities and NaNs propagate through zero products in the full
        // elimination, and operands of another precision are rounded by
        // them; keep its exact course.
        let dense = rows
            .iter()
            .map(|row| {
                let mut dense = vec![p.zero(); columns];
                for (j, v) in row {
                    dense[*j] = v.clone();
                }
                dense
            })
            .collect();
        return solve_dense_constraints(p, dense, b, columns, check_digits);
    }
    let zero = |v: &ComplexFloat| v.re.is_zero() && v.im.is_zero();
    // Connected components of the columns linked by a row's nonzero entries.
    let mut parent = (0..columns).collect::<Vec<_>>();
    fn find(parent: &mut [usize], mut j: usize) -> usize {
        while parent[j] != j {
            parent[j] = parent[parent[j]];
            j = parent[j];
        }
        j
    }
    for row in &rows {
        let mut entries = row.iter().filter(|(_, v)| !zero(v));
        if let Some(&(first, _)) = entries.next() {
            let root = find(&mut parent, first);
            for &(j, _) in entries {
                let other = find(&mut parent, j);
                if other != root {
                    parent[other] = root;
                }
            }
        }
    }
    let mut component_of_root = vec![usize::MAX; columns];
    let mut component_columns: Vec<Vec<usize>> = Vec::new();
    let mut component = vec![0; columns];
    let mut local = vec![0; columns];
    for j in 0..columns {
        let root = find(&mut parent, j);
        if component_of_root[root] == usize::MAX {
            component_of_root[root] = component_columns.len();
            component_columns.push(Vec::new());
        }
        let c = component_of_root[root];
        component[j] = c;
        local[j] = component_columns[c].len();
        component_columns[c].push(j);
    }
    // Each nonzero row joins the block of its columns, densely.
    let mut component_rows: Vec<Vec<usize>> = vec![Vec::new(); component_columns.len()];
    let mut block_row = vec![usize::MAX; m];
    let mut blocks: Vec<Vec<ComplexFloat>> = (0..m).map(|_| Vec::new()).collect();
    for (i, row) in rows.iter().enumerate() {
        let Some(&(first, _)) = row.iter().find(|(_, v)| !zero(v)) else {
            continue;
        };
        let c = component[first];
        block_row[i] = c;
        component_rows[c].push(i);
        let mut dense = vec![p.zero(); component_columns[c].len()];
        for (j, v) in row {
            if !zero(v) {
                dense[local[*j]] = v.clone();
            }
        }
        blocks[i] = dense;
    }
    let equations = (rows, b.clone());
    let tolerance = p.tolerance(check_digits);
    // Per row, the largest norm of the terms its elimination combined and
    // the number of combinations: the rounding it can carry
    // ([`above_rounding`]).
    let mut magnitude = blocks
        .iter()
        .map(|row| row.iter().map(|v| p.norm(v)).fold(p.real(0), larger))
        .collect::<Vec<_>>();
    let mut steps = vec![1_u32; m];
    let mut row_at = (0..m).collect::<Vec<_>>();
    let mut position = (0..m).collect::<Vec<_>>();
    let mut row = 0;
    let mut pivots = Vec::new();
    let mut pivot_rows = Vec::new();
    let mut rejected_at_rounding = false;
    for col in 0..columns {
        if row >= m {
            break;
        }
        let c = component[col];
        let k = local[col];
        // The full matrix's pivot: among positions from `row` on, the last of
        // largest norm. Rows outside the block are zero in this column.
        let mut best: Option<(usize, Float)> = None;
        for &i in &component_rows[c] {
            if position[i] < row {
                continue;
            }
            let norm = p.norm(&blocks[i][k]);
            let better = match &best {
                None => true,
                Some((current, largest)) => match norm.partial_cmp(largest).unwrap() {
                    std::cmp::Ordering::Greater => true,
                    std::cmp::Ordering::Equal => position[i] > position[*current],
                    std::cmp::Ordering::Less => false,
                },
            };
            if better {
                best = Some((i, norm));
            }
        }
        let Some((pivot, norm)) = best else {
            continue;
        };
        if norm <= tolerance {
            continue;
        }
        let pivot = if above_rounding(p, &norm, &magnitude[pivot], steps[pivot]) {
            pivot
        } else {
            // The largest entry is rounding: the largest entry above both
            // its tolerance and its row's rounding, the last of equal norm.
            crate::path_ledger::count(crate::path_ledger::Path::RankAtRoundingNoise);
            let mut fallback: Option<(usize, Float)> = None;
            for &i in &component_rows[c] {
                if position[i] < row {
                    continue;
                }
                let norm = p.norm(&blocks[i][k]);
                if norm <= tolerance || !above_rounding(p, &norm, &magnitude[i], steps[i]) {
                    continue;
                }
                let better = match &fallback {
                    None => true,
                    Some((current, largest)) => match norm.partial_cmp(largest).unwrap() {
                        std::cmp::Ordering::Greater => true,
                        std::cmp::Ordering::Equal => position[i] > position[*current],
                        std::cmp::Ordering::Less => false,
                    },
                };
                if better {
                    fallback = Some((i, norm));
                }
            }
            let Some((pivot, _)) = fallback else {
                rejected_at_rounding = true;
                continue;
            };
            pivot
        };
        // Swap positions `row` and that of the pivot.
        let displaced = row_at[row];
        let from = position[pivot];
        row_at[row] = pivot;
        row_at[from] = displaced;
        position[pivot] = row;
        position[displaced] = from;
        // Columns of the block from `col` on, in column order.
        let tail = &component_columns[c][k..];
        let divisor = blocks[pivot][k].clone();
        for t in k..k + tail.len() {
            blocks[pivot][t] = p.div(&blocks[pivot][t], &divisor);
        }
        b[pivot] = p.div(&b[pivot], &divisor);
        let pivot_block = std::mem::take(&mut blocks[pivot]);
        let pivot_size = pivot_block[k..]
            .iter()
            .map(|v| p.norm(v))
            .fold(p.real(0), larger);
        for &i in &component_rows[c] {
            if i == pivot {
                continue;
            }
            let factor = blocks[i][k].clone();
            if !zero(&factor) {
                magnitude[i] = larger(
                    std::mem::replace(&mut magnitude[i], p.real(0)),
                    p.norm(&factor) * &pivot_size,
                );
                steps[i] = steps[i].saturating_add(1);
            }
            for t in k..k + tail.len() {
                blocks[i][t] = p.sub(&blocks[i][t], &p.mul(&factor, &pivot_block[t]));
            }
            b[i] = p.sub(&b[i], &p.mul(&factor, &b[pivot]));
        }
        blocks[pivot] = pivot_block;
        pivots.push(col);
        pivot_rows.push(pivot);
        row += 1;
    }
    drop(blocks);
    if pivots.len() != columns {
        let refined_precision = rejected_at_rounding
            .then(|| p.bits.checked_add(64).map(|bits| Precision { bits }))
            .flatten();
        return Err(ConstraintFailure {
            error: Error::IncompleteReduction(format!(
                "boundary data fix {} of {columns} constants",
                pivots.len()
            )),
            refined_precision,
            residual_digits: None,
        });
    }
    let mut out = vec![p.zero(); columns];
    for (&j, &i) in pivots.iter().zip(&pivot_rows) {
        out[j] = b[i].clone();
    }
    let check = ConstraintResiduals::sparse(p, &equations.0, &equations.1, &out);
    let large = || {
        let one = p.real(1);
        equations
            .0
            .iter()
            .map(|row| row.iter().any(|(_, c)| p.norm(c) > one))
            .collect::<Vec<_>>()
    };
    finish_constraints(p, check, large, &equations.1, out, &tolerance, columns)
}

/// The full Gauss-Jordan elimination of [`solve_sparse_constraints`], kept
/// for constraints with nonfinite entries.
fn solve_dense_constraints(
    p: Precision,
    mut a: Vec<Vec<ComplexFloat>>,
    mut b: Vec<ComplexFloat>,
    columns: usize,
    check_digits: u32,
) -> std::result::Result<Vec<ComplexFloat>, ConstraintFailure> {
    if a.len() != b.len() || a.iter().any(|r| r.len() != columns) {
        return Err(Error::InvalidInput("constraint dimensions".into()).into());
    }
    let equations = (a.clone(), b.clone());
    let mut row = 0;
    let mut pivots = Vec::new();
    let mut rejected_at_rounding = false;
    let tolerance = p.tolerance(check_digits);
    let mut magnitude = a
        .iter()
        .map(|row| row.iter().map(|v| p.norm(v)).fold(p.real(0), larger))
        .collect::<Vec<_>>();
    let mut steps = vec![1_u32; a.len()];
    for col in 0..columns {
        let Some(pivot) = (row..a.len())
            .max_by(|&i, &j| p.norm(&a[i][col]).partial_cmp(&p.norm(&a[j][col])).unwrap())
        else {
            break;
        };
        let norm = p.norm(&a[pivot][col]);
        if norm <= tolerance {
            continue;
        }
        let pivot = if above_rounding(p, &norm, &magnitude[pivot], steps[pivot]) {
            pivot
        } else {
            // As in the sparse solve: the largest entry above both tests,
            // the last of equal norm.
            crate::path_ledger::count(crate::path_ledger::Path::RankAtRoundingNoise);
            let Some(pivot) = (row..a.len())
                .filter(|&i| {
                    let norm = p.norm(&a[i][col]);
                    norm > tolerance && above_rounding(p, &norm, &magnitude[i], steps[i])
                })
                .max_by(|&i, &j| p.norm(&a[i][col]).partial_cmp(&p.norm(&a[j][col])).unwrap())
            else {
                rejected_at_rounding = true;
                continue;
            };
            pivot
        };
        a.swap(row, pivot);
        b.swap(row, pivot);
        magnitude.swap(row, pivot);
        steps.swap(row, pivot);
        let divisor = a[row][col].clone();
        for j in col..columns {
            a[row][j] = p.div(&a[row][j], &divisor);
        }
        b[row] = p.div(&b[row], &divisor);
        let pivot_size = a[row][col..]
            .iter()
            .map(|v| p.norm(v))
            .fold(p.real(0), larger);
        for i in 0..a.len() {
            if i != row {
                let factor = a[i][col].clone();
                if !(factor.re.is_zero() && factor.im.is_zero()) {
                    magnitude[i] = larger(
                        std::mem::replace(&mut magnitude[i], p.real(0)),
                        p.norm(&factor) * &pivot_size,
                    );
                    steps[i] = steps[i].saturating_add(1);
                }
                for j in col..columns {
                    a[i][j] = p.sub(&a[i][j], &p.mul(&factor, &a[row][j]));
                }
                b[i] = p.sub(&b[i], &p.mul(&factor, &b[row]));
            }
        }
        pivots.push(col);
        row += 1;
    }
    if pivots.len() != columns {
        let refined_precision = rejected_at_rounding
            .then(|| p.bits.checked_add(64).map(|bits| Precision { bits }))
            .flatten();
        return Err(ConstraintFailure {
            error: Error::IncompleteReduction(format!(
                "boundary data fix {} of {columns} constants",
                pivots.len()
            )),
            refined_precision,
            residual_digits: None,
        });
    }
    let mut out = vec![p.zero(); columns];
    for (i, &j) in pivots.iter().enumerate() {
        out[j] = b[i].clone();
    }
    let check = ConstraintResiduals::new(p, &equations.0, &equations.1, &out);
    let large = || {
        let one = p.real(1);
        equations
            .0
            .iter()
            .map(|row| row.iter().any(|c| p.norm(c) > one))
            .collect::<Vec<_>>()
    };
    finish_constraints(p, check, large, &equations.1, out, &tolerance, columns)
}

/// The rounding a Gauss-Jordan elimination can leave in an entry of a row:
/// `steps` combinations of terms of norm up to `magnitude`, each rounded at
/// `2^-bits`, with 16 bits to spare. An entry at or below it cannot be told
/// from zero at this precision, whatever the absolute tolerance; a pivot
/// must exceed both. Only a row with terms above `2^(bits - 16) tolerance`
/// can have an entry above the tolerance and below its noise, so the test
/// leaves every decision on rows of moderate size unchanged. A non-finite
/// magnitude keeps the absolute test alone (the dense elimination of
/// non-finite operands).
pub(crate) fn above_rounding(p: Precision, norm: &Float, magnitude: &Float, steps: u32) -> bool {
    if !magnitude.is_finite() {
        return true;
    }
    let noise = p.powi(&p.i(2), 16 - i64::from(p.bits)).re * magnitude * steps;
    *norm > noise
}

/// The larger of `a` and `b`.
fn larger(a: Float, b: Float) -> Float {
    if b > a { b } else { a }
}

/// Accept a solution whose every equation holds to the tolerance, or report
/// the violation with a refined precision when it may help. `large()[k]` is
/// whether equation `k` has a coefficient of norm above one.
fn finish_constraints(
    p: Precision,
    check: ConstraintResiduals,
    large: impl FnOnce() -> Vec<bool>,
    rhs: &[ComplexFloat],
    out: Vec<ComplexFloat>,
    tolerance: &Float,
    columns: usize,
) -> std::result::Result<Vec<ComplexFloat>, ConstraintFailure> {
    let violated = check.violated(tolerance);
    if violated > 0 {
        let max_relative = check.max_relative();
        let refined_precision = check.refinement_precision(&large(), rhs, tolerance);
        let residual_digits = -max_relative.to_f64().log10();
        return Err(ConstraintFailure {
            error: Error::Numerical(format!(
                "inconsistent asymptotic boundary constraints ({violated} of {} equations violated; \
                 max relative residual {:.3e}, tolerance {:.3e}, max absolute residual {:.3e}, \
                 max |constant| {:.3e}, {columns} constants, {} bits)",
                rhs.len(),
                max_relative.to_f64(),
                tolerance.to_f64(),
                check.max_absolute().to_f64(),
                check.max_constant(&out).to_f64(),
                p.bits
            )),
            refined_precision,
            residual_digits: residual_digits.is_finite().then_some(residual_digits),
        });
    }
    Ok(out)
}

/// Residuals of a solved constraint system, one per equation.
///
/// Consistency is judged per equation relative to the size of the terms that
/// cancel in it: |b_k - a_k x| <= tolerance * max(1, |b_k|, max_j |a_kj x_j|).
/// Equations of size at most one keep the absolute test. Large data, such as
/// boundary values carrying inverse powers of a small regulator, are compared
/// at the working precision instead of against an absolute threshold that
/// becomes stricter as their magnitude grows; the test is scale invariant.
struct ConstraintResiduals {
    p: Precision,
    absolute: Vec<Float>,
    relative: Vec<Float>,
}
impl ConstraintResiduals {
    /// The residuals of sparse equations: the values of [`Self::new`] for
    /// their dense rows with finite `x`, whose zero terms leave every sum and
    /// maximum unchanged.
    fn sparse(
        p: Precision,
        a: &[ConstraintRow],
        b: &[ComplexFloat],
        x: &[ComplexFloat],
    ) -> Self {
        if !x.iter().all(|v| p.finite(v)) {
            let dense = a
                .iter()
                .map(|row| {
                    let mut dense = vec![p.zero(); x.len()];
                    for (j, v) in row {
                        dense[*j] = v.clone();
                    }
                    dense
                })
                .collect::<Vec<_>>();
            return Self::new(p, &dense, b, x);
        }
        let one = p.real(1);
        let mut absolute = Vec::with_capacity(b.len());
        let mut relative = Vec::with_capacity(b.len());
        for (coefficients, value) in a.iter().zip(b) {
            let mut scale = p.norm(value);
            let mut residual = value.clone();
            for (j, c) in coefficients {
                if c.re.is_zero() && c.im.is_zero() {
                    continue;
                }
                let term = p.mul(c, &x[*j]);
                let size = p.norm(&term);
                if size > scale {
                    scale = size;
                }
                residual = p.sub(&residual, &term);
            }
            let scale = if scale > one { scale } else { one.clone() };
            let size = p.norm(&residual);
            relative.push(p.norm(&p.div(&residual, &ComplexFloat::new(scale, p.real(0)))));
            absolute.push(size);
        }
        Self {
            p,
            absolute,
            relative,
        }
    }
    fn new(p: Precision, a: &[Vec<ComplexFloat>], b: &[ComplexFloat], x: &[ComplexFloat]) -> Self {
        let one = p.real(1);
        let mut absolute = Vec::with_capacity(b.len());
        let mut relative = Vec::with_capacity(b.len());
        for (coefficients, value) in a.iter().zip(b) {
            let mut scale = p.norm(value);
            let mut residual = value.clone();
            for (c, v) in coefficients.iter().zip(x) {
                let term = p.mul(c, v);
                let size = p.norm(&term);
                if size > scale {
                    scale = size;
                }
                residual = p.sub(&residual, &term);
            }
            let scale = if scale > one { scale } else { one.clone() };
            let size = p.norm(&residual);
            relative.push(p.norm(&p.div(&residual, &ComplexFloat::new(scale, p.real(0)))));
            absolute.push(size);
        }
        Self {
            p,
            absolute,
            relative,
        }
    }
    fn violated(&self, tolerance: &Float) -> usize {
        self.relative.iter().filter(|r| *r > tolerance).count()
    }
    /// `large[k]`: whether equation `k` has a coefficient of norm above one.
    fn refinement_precision(
        &self,
        large: &[bool],
        rhs: &[ComplexFloat],
        tolerance: &Float,
    ) -> Option<Precision> {
        // A large Frobenius coefficient in a homogeneous equation can amplify
        // roundoff in the generated basis. The recorded RHS is zero.
        // Keep this a retry hint; every equation must pass at the same tolerance.
        let fails_homogeneous_rows =
            self.relative
                .iter()
                .zip(large)
                .zip(rhs)
                .all(|((residual, &large), value)| {
                    residual <= tolerance || (value.re.is_zero() && value.im.is_zero() && large)
                });
        if !fails_homogeneous_rows {
            return None;
        }
        let ratio = self
            .max_relative()
            .div_round(tolerance, self.p.bits, Nearest);
        let extra_bits = ratio.to_f64().log2().ceil() + 64.0;
        if !(64.0..=512.0).contains(&extra_bits) {
            return None;
        }
        Some(Precision {
            bits: self.p.bits.checked_add(extra_bits as u32)?,
        })
    }

    fn maximum(&self, values: &[Float]) -> Float {
        values
            .iter()
            .fold(self.p.real(0), |m, v| if *v > m { v.clone() } else { m })
    }
    fn max_relative(&self) -> Float {
        self.maximum(&self.relative)
    }
    fn max_absolute(&self) -> Float {
        self.maximum(&self.absolute)
    }
    fn max_constant(&self, x: &[ComplexFloat]) -> Float {
        self.maximum(&x.iter().map(|v| self.p.norm(v)).collect::<Vec<_>>())
    }
}

/// Reusable block-triangular LU factorization for Frobenius recurrences.
type BlockFactors = (Vec<usize>, Vec<Vec<ComplexFloat>>, Vec<usize>);

/// Block owner of every row, as `BlockSolve` orders the blocks.
fn block_owners(n: usize, blocks: &[Vec<usize>]) -> Vec<usize> {
    let mut owners = vec![usize::MAX; n];
    for (k, block) in blocks.iter().enumerate() {
        for &i in block {
            owners[i] = k;
        }
    }
    owners
}

/// Partially pivoted LU of one diagonal block, in place.
fn factor_block(
    p: Precision,
    lu: Vec<Vec<ComplexFloat>>,
) -> Result<(Vec<Vec<ComplexFloat>>, Vec<usize>)> {
    #[cfg(feature = "native")]
    if let Some(factored) = factor_block_registers(p, &lu) {
        return factored;
    }
    factor_block_allocating(p, lu)
}

/// [`factor_block`] on allocating values.
fn factor_block_allocating(
    p: Precision,
    mut lu: Vec<Vec<ComplexFloat>>,
) -> Result<(Vec<Vec<ComplexFloat>>, Vec<usize>)> {
    let size = lu.len();
    let mut permutation = (0..size).collect::<Vec<_>>();
    for k in 0..size {
        let pivot = (k..size)
            .max_by(|&i, &j| p.norm(&lu[i][k]).partial_cmp(&p.norm(&lu[j][k])).unwrap())
            .unwrap();
        if lu[pivot][k] == p.zero() {
            return Err(Error::Numerical("singular Frobenius block".into()));
        }
        lu.swap(k, pivot);
        permutation.swap(k, pivot);
        for i in k + 1..size {
            if lu[i][k] == p.zero() {
                continue;
            }
            lu[i][k] = p.div(&lu[i][k], &lu[k][k]);
            for j in k + 1..size {
                lu[i][j] = p.sub(&lu[i][j], &p.mul(&lu[i][k], &lu[k][j]));
            }
        }
    }
    Ok((lu, permutation))
}

/// [`factor_block`] with every quotient and update in reusable registers
/// ([`kernel`] replicas of the same operations, in the same order), so only
/// the pivot norms and the returned factors are allocated. `None` when an
/// entry is not a finite value of exactly the working precision.
#[cfg(feature = "native")]
fn factor_block_registers(
    p: Precision,
    entries: &[Vec<ComplexFloat>],
) -> Option<Result<(Vec<Vec<ComplexFloat>>, Vec<usize>)>> {
    use kernel::{Kernel, Raw};
    let size = entries.len();
    let mut lu = Vec::with_capacity(size);
    for row in entries {
        let mut registers = Vec::with_capacity(row.len());
        for value in row {
            let mut register = Raw::zero(p);
            if !register.load(value) {
                return None;
            }
            registers.push(register);
        }
        lu.push(registers);
    }
    let mut kernel = Kernel::new(p);
    let mut quotient = Raw::zero(p);
    let mut permutation = (0..size).collect::<Vec<_>>();
    for k in 0..size {
        // The norms `factor_block` compares, each computed once.
        let norms = lu[k..]
            .iter()
            .map(|row: &Vec<Raw>| p.norm(&row[k].to_complex()))
            .collect::<Vec<_>>();
        let pivot = k + (0..norms.len())
            .max_by(|&i, &j| norms[i].partial_cmp(&norms[j]).unwrap())
            .unwrap();
        if lu[pivot][k].is_zero() {
            return Some(Err(Error::Numerical("singular Frobenius block".into())));
        }
        lu.swap(k, pivot);
        permutation.swap(k, pivot);
        let (head, rest) = lu.split_at_mut(k + 1);
        let pivot_row = &head[k];
        for row in rest {
            if row[k].is_zero() {
                continue;
            }
            kernel.div(&mut quotient, &row[k], &pivot_row[k]);
            std::mem::swap(&mut row[k], &mut quotient);
            let (left, right) = row.split_at_mut(k + 1);
            for (entry, upper) in right.iter_mut().zip(&pivot_row[k + 1..]) {
                kernel.mul_sub(entry, &left[k], upper);
            }
        }
    }
    let lu = lu
        .into_iter()
        .map(|row| row.into_iter().map(Raw::into_complex).collect())
        .collect();
    Some(Ok((lu, permutation)))
}

pub(crate) struct BlockSolve {
    p: Precision,
    /// Nonzero coefficients in previously solved blocks, in original column order.
    predecessors: std::sync::Arc<Vec<Vec<(usize, ComplexFloat)>>>,
    factors: Vec<BlockFactors>,
}
impl BlockSolve {
    pub(crate) fn new(
        p: Precision,
        matrix: Vec<Vec<ComplexFloat>>,
        blocks: &[Vec<usize>],
    ) -> Result<Self> {
        let n = matrix.len();
        let owners = block_owners(n, blocks);
        let zero = p.zero();
        for (i, row) in matrix.iter().enumerate() {
            for (j, a) in row.iter().enumerate() {
                if owners[j] > owners[i] && *a != zero {
                    return Err(Error::Numerical("invalid triangular block order".into()));
                }
            }
        }
        let mut factors = Vec::new();
        for block in blocks {
            let lu = block
                .iter()
                .map(|&i| {
                    block
                        .iter()
                        .map(|&j| matrix[i][j].clone())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let (lu, permutation) = factor_block(p, lu)?;
            factors.push((block.clone(), lu, permutation));
        }
        // All intra-block coefficients are now held by the LU factors.
        // Consume the input so repeated right-hand sides visit only actual
        // dependencies. Keep their order to preserve floating-point sums.
        let predecessors = matrix
            .into_iter()
            .enumerate()
            .map(|(i, row)| {
                row.into_iter()
                    .enumerate()
                    .filter(|(j, value)| owners[*j] < owners[i] && *value != zero)
                    .collect()
            })
            .collect();
        Ok(Self {
            p,
            predecessors: std::sync::Arc::new(predecessors),
            factors,
        })
    }
    pub(crate) fn solve(&self, rhs: &[ComplexFloat]) -> Vec<ComplexFloat> {
        #[cfg(feature = "native")]
        if let Some(out) = self.solve_registers(rhs) {
            return out;
        }
        self.solve_allocating(rhs)
    }
    fn solve_allocating(&self, rhs: &[ComplexFloat]) -> Vec<ComplexFloat> {
        let p = self.p;
        let zero = p.zero();
        let mut out = vec![zero.clone(); rhs.len()];
        for (block, lu, permutation) in &self.factors {
            let b = block
                .iter()
                .map(|&i| {
                    self.predecessors[i]
                        .iter()
                        .fold(rhs[i].clone(), |a, (j, coefficient)| {
                            if out[*j] == zero {
                                a
                            } else {
                                p.sub(&a, &p.mul(coefficient, &out[*j]))
                            }
                        })
                })
                .collect::<Vec<_>>();
            let mut x = permutation
                .iter()
                .map(|&i| b[i].clone())
                .collect::<Vec<_>>();
            for i in 0..x.len() {
                for j in 0..i {
                    x[i] = p.sub(&x[i], &p.mul(&lu[i][j], &x[j]));
                }
            }
            for i in (0..x.len()).rev() {
                for j in i + 1..x.len() {
                    x[i] = p.sub(&x[i], &p.mul(&lu[i][j], &x[j]));
                }
                x[i] = p.div(&x[i], &lu[i][i]);
            }
            for (&i, x) in block.iter().zip(x) {
                out[i] = x;
            }
        }
        out
    }
    /// [`Self::solve_allocating`] with every sum, product and quotient in
    /// reusable registers ([`kernel`] replicas of the same operations), so
    /// only the returned values are allocated. `None` when a right-hand side
    /// is not a finite value of exactly the working precision.
    #[cfg(feature = "native")]
    fn solve_registers(&self, rhs: &[ComplexFloat]) -> Option<Vec<ComplexFloat>> {
        use kernel::{Kernel, Raw};
        let p = self.p;
        let size = self.factors.iter().map(|(block, ..)| block.len()).max()?;
        let mut x = (0..size).map(|_| Raw::zero(p)).collect::<Vec<_>>();
        if !rhs.iter().all(|value| x[0].load(value)) {
            return None;
        }
        let mut kernel = Kernel::new(p);
        let mut quotient = Raw::zero(p);
        // Rows of no block keep the zero `solve_allocating` starts from; a
        // predecessor always lies in an earlier block and is set.
        let mut out: Vec<Option<ComplexFloat>> = vec![None; rhs.len()];
        for (block, lu, permutation) in &self.factors {
            let x = &mut x[..block.len()];
            // `b` in the permuted order: each entry reads only earlier blocks.
            for (register, &r) in x.iter_mut().zip(permutation) {
                let i = block[r];
                register.load(&rhs[i]);
                for (j, coefficient) in &self.predecessors[i] {
                    if let Some(value) = &out[*j]
                        && !(exactly_zero(&value.re) && exactly_zero(&value.im))
                    {
                        kernel.mul_sub(register, coefficient, value);
                    }
                }
            }
            for i in 0..x.len() {
                let (solved, rest) = x.split_at_mut(i);
                for (j, solved) in solved.iter().enumerate() {
                    kernel.mul_sub(&mut rest[0], &lu[i][j], solved);
                }
            }
            for i in (0..x.len()).rev() {
                let (head, solved) = x.split_at_mut(i + 1);
                for (offset, solved) in solved.iter().enumerate() {
                    kernel.mul_sub(&mut head[i], &lu[i][i + 1 + offset], solved);
                }
                kernel.div(&mut quotient, &head[i], &lu[i][i]);
                std::mem::swap(&mut head[i], &mut quotient);
            }
            for (&i, x) in block.iter().zip(x.iter()) {
                out[i] = Some(x.to_complex());
            }
        }
        Some(out.into_iter().map(|value| value.unwrap_or_else(|| p.zero())).collect())
    }
}

/// The parts of `BlockSolve::new(shift I - residue, blocks)` that do not
/// depend on the shift: the triangular-order check, the negated intra-block
/// entries and the off-block predecessors. A Frobenius recurrence factors one
/// shifted residue per order; with these parts prepared once, each order only
/// adds its shift to the diagonal and factors the diagonal blocks. The
/// factorization is identical to `BlockSolve::new` on the dense matrix.
pub(crate) struct ShiftedResidue {
    p: Precision,
    blocks: Vec<(Vec<usize>, Vec<Vec<ComplexFloat>>)>,
    predecessors: std::sync::Arc<Vec<Vec<(usize, ComplexFloat)>>>,
    invalid_order: bool,
}
impl ShiftedResidue {
    pub(crate) fn new(p: Precision, residue: &[Vec<ComplexFloat>], blocks: &[Vec<usize>]) -> Self {
        let n = residue.len();
        let owners = block_owners(n, blocks);
        let zero = p.zero();
        // The dense matrix negates every entry; a diagonal entry is never an
        // off-block one, so its shift changes neither check nor predecessor.
        let invalid_order = residue.iter().enumerate().any(|(i, row)| {
            row.iter()
                .enumerate()
                .any(|(j, a)| owners[j] > owners[i] && p.neg(a) != zero)
        });
        let blocks = blocks
            .iter()
            .map(|block| {
                let entries = block
                    .iter()
                    .map(|&i| block.iter().map(|&j| p.neg(&residue[i][j])).collect())
                    .collect();
                (block.clone(), entries)
            })
            .collect();
        let predecessors = residue
            .iter()
            .enumerate()
            .map(|(i, row)| {
                row.iter()
                    .enumerate()
                    .filter(|(j, _)| owners[*j] < owners[i])
                    .map(|(j, value)| (j, p.neg(value)))
                    .filter(|(_, value)| *value != zero)
                    .collect()
            })
            .collect();
        Self {
            p,
            blocks,
            predecessors: std::sync::Arc::new(predecessors),
            invalid_order,
        }
    }

    /// `BlockSolve::new(p, shift I - residue, blocks)`.
    pub(crate) fn factor(&self, shift: &ComplexFloat) -> Result<BlockSolve> {
        if self.invalid_order {
            return Err(Error::Numerical("invalid triangular block order".into()));
        }
        let p = self.p;
        let mut factors = Vec::with_capacity(self.blocks.len());
        for (block, entries) in &self.blocks {
            let mut lu = entries.clone();
            for (r, row) in lu.iter_mut().enumerate() {
                row[r] = p.add(&row[r], shift);
            }
            let (lu, permutation) = factor_block(p, lu)?;
            factors.push((block.clone(), lu, permutation));
        }
        Ok(BlockSolve {
            p,
            predecessors: self.predecessors.clone(),
            factors,
        })
    }
}

#[cfg(test)]
pub(crate) mod block_solve_tests {
    use super::*;

    #[test]
    fn the_mpfr_zero_test_agrees_with_the_float_comparison() -> Result<()> {
        let p = Precision::decimal(40)?;
        let tiny = Float::with_val(p.bits, f64::MIN_POSITIVE) / (1i64 << 52);
        let values = [
            p.real(0),
            -p.real(0),
            p.real(1),
            -p.real(3),
            tiny.clone(),
            -tiny,
            Float::with_val(p.bits, f64::NAN),
            Float::with_val(p.bits, f64::INFINITY),
            Float::with_val(p.bits, f64::NEG_INFINITY),
        ];
        for x in &values {
            assert_eq!(exactly_zero(x), x.is_zero(), "{x:?}");
        }
        Ok(())
    }

    #[test]
    fn sparse_substitution_keeps_permuted_blocks_and_complex_predecessors() -> Result<()> {
        let p = Precision::decimal(40)?;
        let z = p.zero();
        let imaginary = p.parse("0", "1")?;
        let mut matrix = vec![
            vec![p.i(1), z.clone(), imaginary.clone(), p.i(2)],
            vec![p.i(-5), p.i(1), p.i(3), p.i(1)],
            vec![z.clone(), z.clone(), p.i(2), z.clone()],
            vec![p.i(2), z.clone(), p.i(4), z.clone()],
        ];
        let blocks = [vec![2], vec![3, 0], vec![1]];
        let factor = BlockSolve::new(p, matrix.clone(), &blocks)?;
        // The middle block requires a row pivot. Reuse the same factors with
        // both a nonzero and a vanishing predecessor in the first block.
        for first in [imaginary, z] {
            let expected = vec![p.i(-2), p.i(3), first, p.i(4)];
            let rhs = matrix
                .iter()
                .map(|row| {
                    row.iter()
                        .zip(&expected)
                        .fold(p.zero(), |s, (a, x)| p.add(&s, &p.mul(a, x)))
                })
                .collect::<Vec<_>>();
            assert_eq!(factor.solve(&rhs), expected);
        }
        matrix[2][3] = p.i(1);
        assert!(matches!(
            BlockSolve::new(p, matrix, &blocks),
            Err(Error::Numerical(_))
        ));
        Ok(())
    }

    /// Bitwise equality of returned values: precision, value and zero sign.
    pub(crate) fn assert_identical(actual: &[ComplexFloat], expected: &[ComplexFloat]) {
        assert_eq!(actual.len(), expected.len());
        for (a, e) in actual.iter().zip(expected) {
            for (a, e) in [(&a.re, &e.re), (&a.im, &e.im)] {
                assert_eq!(a.prec(), e.prec());
                assert_eq!(a.as_raw().is_nan(), e.as_raw().is_nan());
                if !e.as_raw().is_nan() {
                    assert_eq!(a.as_raw(), e.as_raw());
                    assert_eq!(a.is_sign_negative(), e.is_sign_negative());
                }
            }
        }
    }

    /// Deterministic non-dyadic complex entries, with exact and signed zeros.
    fn entry(p: Precision, seed: &mut u64) -> ComplexFloat {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let r = (*seed >> 33) as i64;
        match r % 7 {
            0 => p.zero(),
            1 => p.neg(&p.zero()),
            _ => p.scale(&p.complex(r % 97 - 48, (r / 97) % 89 - 44), 1, 2 * (r % 13) + 3),
        }
    }

    #[test]
    fn register_factorizations_match_allocating_ones() -> Result<()> {
        let (mut factored, mut singular) = (0, 0);
        for bits in [64, 201, 1000] {
            let p = Precision { bits };
            let mut seed = u64::from(bits) + 17;
            for size in 1..6 {
                for case in 0..8 {
                    let mut block = (0..size)
                        .map(|_| (0..size).map(|_| entry(p, &mut seed)).collect::<Vec<_>>())
                        .collect::<Vec<_>>();
                    match case {
                        // Exact zeros below and on the diagonal.
                        1 => block.iter_mut().for_each(|row| row[0] = p.zero()),
                        2 => block[size - 1] = vec![p.zero(); size],
                        // Pivot candidates of equal norm, real and complex.
                        3 => block.iter_mut().for_each(|row| row[0] = p.i(2)),
                        4 => block
                            .iter_mut()
                            .enumerate()
                            .for_each(|(i, row)| row[0] = if i % 2 == 0 { p.complex(0, 3) } else { p.i(-3) }),
                        // A negative zero and a singular block.
                        5 => block[0][0] = p.neg(&p.zero()),
                        6 if size > 1 => block[1] = block[0].clone(),
                        _ => {}
                    }
                    let expected = factor_block_allocating(p, block.clone());
                    let actual = factor_block(p, block);
                    match (&expected, &actual) {
                        (Ok((a, pa)), Ok((b, pb))) => {
                            assert_eq!(pa, pb);
                            for (x, y) in a.iter().zip(b) {
                                assert_identical(x, y);
                            }
                            factored += 1;
                        }
                        (Err(a), Err(b)) => {
                            assert_eq!(format!("{a:?}"), format!("{b:?}"));
                            singular += 1;
                        }
                        _ => panic!("{expected:?} vs {actual:?}"),
                    }
                }
            }
        }
        assert!(factored >= 30 && singular >= 3, "{factored} factored, {singular} singular");
        Ok(())
    }

    #[test]
    fn shifted_residues_and_register_solves_match_dense_factorizations() -> Result<()> {
        for bits in [64, 201, 1000] {
            let p = Precision { bits };
            let mut seed = u64::from(bits);
            // Unordered blocks of sizes 1-3 with a pivoting middle block.
            let blocks = [vec![4], vec![2, 0, 5], vec![1], vec![6, 3]];
            let owners = block_owners(7, &blocks);
            for _ in 0..6 {
                let residue = (0..7)
                    .map(|i| {
                        (0..7)
                            .map(|j| {
                                if owners[j] > owners[i] {
                                    p.zero()
                                } else {
                                    entry(p, &mut seed)
                                }
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                let prepared = ShiftedResidue::new(p, &residue, &blocks);
                for k in 1..5 {
                    let shift = p.add(&p.scale(&p.complex(1, 2), 1, 3), &p.i(k));
                    // The dense matrix that the recurrence used to rebuild.
                    let mut dense = residue
                        .iter()
                        .map(|row| row.iter().map(|v| p.neg(v)).collect::<Vec<_>>())
                        .collect::<Vec<_>>();
                    for (i, row) in dense.iter_mut().enumerate() {
                        row[i] = p.add(&row[i], &shift);
                    }
                    let reference = BlockSolve::new(p, dense, &blocks);
                    let factored = prepared.factor(&shift);
                    let (reference, factored) = match (reference, factored) {
                        (Ok(a), Ok(b)) => (a, b),
                        (Err(a), Err(b)) => {
                            assert_eq!(format!("{a:?}"), format!("{b:?}"));
                            continue;
                        }
                        (a, b) => panic!("{:?} vs {:?}", a.is_ok(), b.is_ok()),
                    };
                    for _ in 0..3 {
                        let rhs = (0..7).map(|_| entry(p, &mut seed)).collect::<Vec<_>>();
                        let expected = reference.solve_allocating(&rhs);
                        assert_identical(&reference.solve(&rhs), &expected);
                        assert_identical(&factored.solve(&rhs), &expected);
                        assert_identical(&factored.solve_allocating(&rhs), &expected);
                    }
                }
            }
            // An off-order coefficient is rejected exactly as by the dense form.
            let mut residue = vec![vec![p.zero(); 7]; 7];
            residue[4][0] = p.i(1);
            let prepared = ShiftedResidue::new(p, &residue, &blocks);
            assert!(matches!(prepared.factor(&p.i(1)), Err(Error::Numerical(_))));
        }
        Ok(())
    }
}
