//! Reference projection: per-operation directed-rounding boxes over the
//! complete inventory (`must_fix #2`).
//!
//! Replaces v1's `4 N S 2^-p` sequential radius, which is unsound: at
//! `p = 236` the 97-term sum `32 * 1 + 32 * (32u) - 32 * 1 - 1024u`
//! (`u = 2^-236`) computes `-1024u` with an exact value `0`, and
//! `4 * 97 * 1 * u = 388u < 1024u` falsely excludes zero. Here every weight
//! conversion, both complex products and every partial sum of every key,
//! including the finite coefficient, is a [`CBall`] operation that charges its
//! own rounding error. Input errors enter through the boxes of the exact-data
//! conversion, the column boxes (`matrix / evaluation / tail / transport`
//! errors belong in them) and the constant boxes (from [`crate::endpoint_cert::solve`]).
//! The traversal follows the inventory's summand list, never the midpoints.

use crate::endpoint_cert::arith::ArithError;
use crate::endpoint_cert::ball::CBall;
use crate::endpoint_cert::decision::{ErrorBudget, FiniteEvidence, ModeEvidence};
use crate::endpoint_cert::exact::ExactColumnData;
use crate::endpoint_cert::inventory::{CoeffIndex, ExpectedInventory, InventoryKey, Summand};
use crate::endpoint_cert::rational::{BigRat, GaussRat};
use std::collections::BTreeMap;

/// Enclosures of the column series coefficients at the numerical sample.
#[derive(Clone, Debug, Default)]
pub struct ColumnBoxes {
    pub basis_id: String,
    pub sample_id: String,
    pub boxes: BTreeMap<CoeffIndex, CBall>,
}
impl ColumnBoxes {
    /// Boxes of exact data converted at precision `p` (conversion error included).
    pub fn from_exact(data: &ExactColumnData, p: u32) -> Result<Self, ArithError> {
        let mut boxes = BTreeMap::new();
        for (k, v) in &data.coeffs {
            boxes.insert(k.clone(), CBall::from_gauss(v, p)?);
        }
        Ok(Self {
            basis_id: data.basis_id.clone(),
            sample_id: data.sample_id.clone(),
            boxes,
        })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ProjectionError {
    BasisMismatch,
    SampleMismatch,
    ConstantCount { expected: usize, found: usize },
    MissingColumnBox(CoeffIndex),
    Arith(ArithError),
}
impl From<ArithError> for ProjectionError {
    fn from(e: ArithError) -> Self {
        Self::Arith(e)
    }
}

fn sum_boxes(
    inv: &ExpectedInventory,
    summands: &[Summand],
    columns: &ColumnBoxes,
    constants: &[CBall],
    b: Option<&GaussRat>,
    p: u32,
) -> Result<CBall, ProjectionError> {
    // The exact inhomogeneous part `b` enters through its conversion box.
    let mut acc = match b {
        Some(b) => CBall::from_gauss(b, p)?,
        None => CBall::zero(),
    };
    for s in summands {
        let x = columns
            .boxes
            .get(&s.coeff)
            .ok_or_else(|| ProjectionError::MissingColumnBox(s.coeff.clone()))?;
        let w = CBall::from_gauss(&inv.spec().weights[s.weight].coeff, p)?;
        let term = w.mul(x, p)?.mul(&constants[s.unknown], p)?;
        acc = acc.add(&term, p)?;
    }
    Ok(acc)
}

/// Evaluate every divergent key and every finite part of the inventory.
/// `budget` / `finite_budget` hold only error components *not* already inside
/// the boxes; anything not produced must be `Mag::infinite()`. `inhomogeneous`
/// holds the exact `b` of each key (normally `ExactColumnData::inhomogeneous`).
#[allow(clippy::too_many_arguments)]
pub fn evaluate(
    inv: &ExpectedInventory,
    columns: &ColumnBoxes,
    constants: &[CBall],
    inhomogeneous: &BTreeMap<InventoryKey, GaussRat>,
    budget: &ErrorBudget,
    finite_budget: &ErrorBudget,
    system_id: Option<String>,
    p: u32,
) -> Result<(Vec<ModeEvidence>, Vec<FiniteEvidence>), ProjectionError> {
    if columns.basis_id != inv.spec().basis_id {
        return Err(ProjectionError::BasisMismatch);
    }
    if columns.sample_id != inv.spec().sample_id {
        return Err(ProjectionError::SampleMismatch);
    }
    if constants.len() != inv.unknowns().len() {
        return Err(ProjectionError::ConstantCount {
            expected: inv.unknowns().len(),
            found: constants.len(),
        });
    }
    let mut modes = Vec::new();
    for (key, summands) in inv.divergent() {
        modes.push(ModeEvidence {
            key: key.clone(),
            inventory_id: inv.id().to_string(),
            key_digest: inv.key_digest(key).expect("inventory key"),
            summands: summands.len(),
            system_id: system_id.clone(),
            value: sum_boxes(inv, summands, columns, constants, inhomogeneous.get(key), p)?,
            budget: budget.clone(),
            witness: None,
        });
    }
    let mut finite = Vec::new();
    for (eps, summands) in inv.finite() {
        finite.push(FiniteEvidence {
            eps: *eps,
            inventory_id: inv.id().to_string(),
            key_digest: inv.finite_digest(*eps).expect("finite order"),
            summands: summands.len(),
            value: sum_boxes(
                inv,
                summands,
                columns,
                constants,
                inhomogeneous.get(&InventoryKey::new(BigRat::zero(), 0, *eps)),
                p,
            )?,
            budget: finite_budget.clone(),
        });
    }
    Ok((modes, finite))
}
