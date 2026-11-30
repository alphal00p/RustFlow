//! Helpers of the tests of the algebraic kernel.
#![allow(dead_code)] // Every test file uses a part of them.
use std::collections::BTreeMap;
use symbolica::domains::float::RealLike;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelRequest, KernelSolution, SquareRoot,
};
use symbolica_amflow::transport_cache::*;
use symbolica_amflow::{ComplexFloat as C, FlowOptions, Precision, RunContext};

pub(crate) const NAMESPACE: &str = "algebraic_kernel";
/// Bits of the exact references.
pub(crate) const P: Precision = Precision { bits: 700 };

pub(crate) fn atom(text: &str) -> Atom {
    Atom::parse(text, NAMESPACE, Default::default()).unwrap()
}
pub(crate) fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => unreachable!(),
    }
}
pub(crate) fn point(values: &[(&str, &str)]) -> BTreeMap<Symbol, Atom> {
    values
        .iter()
        .map(|(name, value)| (symbol(name), atom(value)))
        .collect()
}
pub(crate) fn germ(sheets: &[(&str, RootSheet)]) -> RootGerm {
    RootGerm {
        sheets: sheets.iter().map(|(name, s)| (symbol(name), *s)).collect(),
    }
}
pub(crate) fn options(digits: u32, guard: u32) -> FlowOptions {
    FlowOptions {
        digits,
        guard_digits: guard,
        series_order: 80,
        ..Default::default()
    }
}
pub(crate) fn policy() -> impl TransportCost {
    ScaledDistance {
        scales: BTreeMap::new(),
        admissible: |_: &CachedBoundary, _: &CachedPoint| Ok(true),
    }
}
pub(crate) fn real(value: &str) -> C {
    P.parse(value, "0").unwrap()
}
pub(crate) fn ratio(n: i64, d: i64) -> C {
    P.rational(&Rational::from((n, d)))
}

/// Cases of a randomized test: `RUSTFLOW_ALGEBRAIC_CASES`, if it is set.
pub(crate) fn cases(default: u64) -> u64 {
    std::env::var("RUSTFLOW_ALGEBRAIC_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(default)
}

/// A small pseudorandom generator (xorshift64*), reproducible by its seed.
pub(crate) struct Random(pub(crate) u64);

impl Random {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    pub(crate) fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    /// Integer in `[low, high]`.
    pub(crate) fn integer(&mut self, low: i64, high: i64) -> i64 {
        low + self.below((high - low + 1) as u64) as i64
    }
    pub(crate) fn nonzero(&mut self, size: i64) -> i64 {
        let value = self.integer(1, size);
        if self.below(2) == 0 { value } else { -value }
    }
}

/// A system from the rows of its matrices in every variable.
pub(crate) fn system(
    matrices: &[(&str, &[&[&str]])],
    roots: &[(&str, &str)],
) -> AlgebraicKinematicSystem {
    AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives: matrices
            .iter()
            .map(|(variable, rows)| {
                (
                    symbol(variable),
                    rows.iter()
                        .map(|row| row.iter().map(|a| atom(a)).collect())
                        .collect(),
                )
            })
            .collect(),
        roots: roots
            .iter()
            .map(|(r, radicand)| SquareRoot {
                symbol: symbol(r),
                radicand: atom(radicand),
            })
            .collect(),
    }
}

pub(crate) fn kernel(system: &AlgebraicKinematicSystem, orders: usize) -> AlgebraicKernel {
    AlgebraicKernel::new(system, orders, 1, &RunContext::default()).unwrap()
}

pub(crate) fn zero_errors(coefficients: &[Vec<C>]) -> Vec<Vec<Float>> {
    coefficients
        .iter()
        .map(|row| row.iter().map(|_| Float::with_val(64, 0)).collect())
        .collect()
}

/// Every coefficient of `solution` lies within its reported error of the exact
/// one, and the verified digits hold. Returns the largest ratio of the true to
/// the reported error.
pub(crate) fn check(solution: &KernelSolution, exact: &[Vec<C>], what: &str) -> f64 {
    let mut largest = 0.0_f64;
    for (e, (row, errors)) in solution
        .coefficients
        .iter()
        .zip(&solution.errors)
        .enumerate()
    {
        for (i, (value, error)) in row.iter().zip(errors).enumerate() {
            let difference = P.norm(&P.sub(value, &exact[e][i]));
            assert!(
                difference <= *error,
                "{what}: order {e} component {i}: {value} against {}, error {error}, difference {difference}",
                exact[e][i]
            );
            if !difference.is_zero() {
                largest = largest.max(difference.to_f64() / error.to_f64());
            }
            let norm = P.norm(&exact[e][i]);
            let scale = if norm > P.real(1) { norm } else { P.real(1) };
            assert!(
                difference <= P.tolerance(solution.verified_digits) * scale,
                "{what}: verified digits {}",
                solution.verified_digits
            );
        }
    }
    largest
}

/// Transport the exact values at `start` to `end` and check them there.
#[allow(clippy::too_many_arguments)]
pub(crate) fn exact_case(
    kernel: &AlgebraicKernel,
    start: &BTreeMap<Symbol, Atom>,
    end: &BTreeMap<Symbol, Atom>,
    sheets: Option<&RootGerm>,
    at_start: &[Vec<C>],
    at_end: &[Vec<C>],
    options: &FlowOptions,
    what: &str,
) -> KernelSolution {
    let errors = zero_errors(at_start);
    let solution = kernel
        .transport(
            &KernelRequest::new(start, end, sheets, at_start, &errors, 200)
                .with_complete_errors(true),
            options,
            &RunContext::default(),
        )
        .unwrap_or_else(|error| panic!("{what}: {error}"));
    check(&solution, at_end, what);
    assert_eq!(solution.germ.as_ref(), sheets, "{what}");
    solution
}
