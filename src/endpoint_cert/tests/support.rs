//! Shared builders for the integration tests.
#![allow(dead_code)]

use crate::endpoint_cert::projection::evaluate;
use crate::endpoint_cert::*;

pub fn q(s: &str) -> BigRat {
    BigRat::parse(s).unwrap()
}
pub fn g(s: &str) -> GaussRat {
    GaussRat::parse(s).unwrap()
}

/// A column with exact epsilon-independent exponent and a single epsilon order.
pub fn col(id: &str, lambda: &str, max_log: u32, order: u32) -> ColumnSpec {
    ColumnSpec {
        id: id.into(),
        exponent: ColumnExponent::Exact(RegulatedExponent {
            constant: q(lambda),
            eps_coeff: BigRat::zero(),
        }),
        max_log,
        series_order: order,
        series_eps: (0, 0),
        constant_eps: (0, 0),
    }
}
pub fn unit_weight() -> Vec<WeightTerm> {
    vec![WeightTerm {
        power: 0,
        log: 0,
        eps_order: 0,
        coeff: GaussRat::one(),
    }]
}
pub fn spec(
    columns: Vec<ColumnSpec>,
    weights: Vec<WeightTerm>,
    target_eps: (i64, i64),
) -> ExpansionSpec {
    ExpansionSpec {
        basis_id: "basis-T".into(),
        target_id: "target-T".into(),
        sample_id: "sample-T".into(),
        chart: "eta".into(),
        branch: "eta -> 0+".into(),
        normalization: "unit".into(),
        columns,
        weights,
        target_eps,
    }
}
pub fn inventory(columns: Vec<ColumnSpec>) -> ExpectedInventory {
    ExpectedInventory::build(&spec(columns, unit_weight(), (0, 0))).unwrap()
}

/// Exact data: every specified coefficient set to zero, then `entries` applied.
pub fn exact(inv: &ExpectedInventory, entries: &[(usize, u32, u32, i64, &str)]) -> ExactColumnData {
    let mut d = ExactColumnData {
        basis_id: inv.spec().basis_id.clone(),
        sample_id: inv.spec().sample_id.clone(),
        ..Default::default()
    };
    for (j, c) in inv.spec().columns.iter().enumerate() {
        for k in 0..=c.series_order {
            for l in 0..=c.max_log {
                for e in c.series_eps.0..=c.series_eps.1 {
                    d.coeffs.insert(
                        CoeffIndex {
                            column: j,
                            k,
                            log: l,
                            eps: e,
                        },
                        GaussRat::zero(),
                    );
                }
            }
        }
    }
    for &(column, k, log, eps, v) in entries {
        d.coeffs.insert(
            CoeffIndex {
                column,
                k,
                log,
                eps,
            },
            g(v),
        );
    }
    d
}

pub fn derivation(label: &str) -> Derivation {
    Derivation {
        source_ref: label.into(),
        basis_id: "basis-T".into(),
        derivation_sha256: crate::endpoint_cert::digest::sha256_hex(label.as_bytes()),
        producer: "producer-P".into(),
        reviewer: "reviewer-R".into(),
    }
}
pub fn row(a: &[&str], h: &str, label: &str) -> BoundaryRow {
    BoundaryRow {
        a: a.iter().map(|x| g(x)).collect(),
        h: g(h),
        kind: RowKind::ExactBoundaryValue,
        derivation: derivation(label),
    }
}
pub fn system(inv: &ExpectedInventory, rows: Vec<BoundaryRow>) -> JointBoundarySystem {
    JointBoundarySystem {
        rows,
        ..JointBoundarySystem::empty("basis-T", "sample-T", inv.unknowns())
    }
}

/// Constant boxes `v +- 10^-digits` (radius 0 when `digits` is `None`).
pub fn constants(vals: &[&str], digits: Option<u32>, p: u32) -> Vec<CBall> {
    vals.iter()
        .map(|v| {
            let b = CBall::from_gauss(&g(v), p).unwrap();
            match digits {
                Some(d) => b.inflate(&Mag::pow10_neg_up(d).unwrap()).unwrap(),
                None => b,
            }
        })
        .collect()
}

pub fn tol14() -> Tolerance {
    Tolerance::pow10_neg(14, NormKind::Modulus).unwrap()
}

/// Evidence from the reference projection of exact data, bound to `sys`.
pub fn evidence(
    inv: &ExpectedInventory,
    data: &ExactColumnData,
    sys: Option<&JointBoundarySystem>,
    consts: &[CBall],
    budget: &ErrorBudget,
    p: u32,
) -> (Vec<ModeEvidence>, Vec<FiniteEvidence>) {
    let boxes = ColumnBoxes::from_exact(data, p).unwrap();
    evaluate(
        inv,
        &boxes,
        consts,
        &data.inhomogeneous,
        budget,
        budget,
        sys.map(|s| s.id()),
        p,
    )
    .unwrap()
}

pub fn run<'a>(
    inv: &'a ExpectedInventory,
    data: Option<&'a ExactColumnData>,
    sys: Option<&'a JointBoundarySystem>,
    modes: Vec<ModeEvidence>,
    finite: Vec<FiniteEvidence>,
) -> EndpointDecision {
    certify(&CertificationInput {
        inventory: inv,
        exact: data,
        system: sys,
        modes,
        finite,
        tolerance: tol14(),
    })
}

pub fn pole(eps: i64) -> InventoryKey {
    InventoryKey::new(BigRat::from_i64(-1), 0, eps)
}
