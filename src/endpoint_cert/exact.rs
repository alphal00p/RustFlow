//! Exact column data at the exact sample and the mechanically derived affine
//! form `d = w . c + b` of every inventory key (`must_fix #1`).
//!
//! `w` is never supplied by a producer: it is the exact sum, over the
//! inventory's summand list for the key, of `weight coefficient * X`. Every
//! summand needs an exact coefficient (missing data is an error) and every
//! supplied coefficient must lie inside the specified ranges (extra data is an
//! error), so `w` cannot silently lose a column, a summand or an epsilon order.

use crate::endpoint_cert::inventory::{CoeffIndex, ExpectedInventory, InventoryKey, Summand};
use crate::endpoint_cert::rational::GaussRat;
use crate::endpoint_cert::witness::AffineMode;
use std::collections::BTreeMap;

/// Exact series coefficients `X[column][k][log][eps]` over Q(i) at the exact
/// sample, specialized exactly before any Gaussian conversion.
#[derive(Clone, Debug, Default)]
pub struct ExactColumnData {
    pub basis_id: String,
    pub sample_id: String,
    pub coeffs: BTreeMap<CoeffIndex, GaussRat>,
    /// Exact contributions `b` not multiplying any integration constant.
    pub inhomogeneous: BTreeMap<InventoryKey, GaussRat>,
    /// Labels of numerical-only (transcendental) inputs in `X` or `b`.
    pub transcendental_inputs: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BindingError {
    BasisMismatch { expected: String, found: String },
    SampleMismatch { expected: String, found: String },
    MissingCoefficient(CoeffIndex),
    ExtraCoefficient(CoeffIndex),
    ExtraInhomogeneous(String),
    UnknownKey(String),
}

impl ExactColumnData {
    /// Check identity binding and that every coefficient lies inside the spec.
    pub fn check_against(&self, inv: &ExpectedInventory) -> Result<(), BindingError> {
        let spec = inv.spec();
        if self.basis_id != spec.basis_id {
            return Err(BindingError::BasisMismatch {
                expected: spec.basis_id.clone(),
                found: self.basis_id.clone(),
            });
        }
        if self.sample_id != spec.sample_id {
            return Err(BindingError::SampleMismatch {
                expected: spec.sample_id.clone(),
                found: self.sample_id.clone(),
            });
        }
        for idx in self.coeffs.keys() {
            let ok = spec.columns.get(idx.column).is_some_and(|c| {
                idx.k <= c.series_order
                    && idx.log <= c.max_log
                    && (c.series_eps.0..=c.series_eps.1).contains(&idx.eps)
            });
            if !ok {
                return Err(BindingError::ExtraCoefficient(idx.clone()));
            }
        }
        for key in self.inhomogeneous.keys() {
            let known = inv.divergent().contains_key(key)
                || (key.mode.is_finite_part() && inv.finite().contains_key(&key.eps));
            if !known {
                return Err(BindingError::ExtraInhomogeneous(key.to_string()));
            }
        }
        Ok(())
    }

    fn form(
        &self,
        inv: &ExpectedInventory,
        summands: &[Summand],
        b: GaussRat,
    ) -> Result<AffineMode, BindingError> {
        let mut w = vec![GaussRat::zero(); inv.unknowns().len()];
        for s in summands {
            let x = self
                .coeffs
                .get(&s.coeff)
                .ok_or_else(|| BindingError::MissingCoefficient(s.coeff.clone()))?;
            let term = &inv.spec().weights[s.weight].coeff * x;
            w[s.unknown] = &w[s.unknown] + &term;
        }
        Ok(AffineMode {
            w,
            b,
            transcendental_inputs: self.transcendental_inputs.clone(),
        })
    }

    /// Mechanically derived `d = w . c + b` for a divergent inventory key.
    pub fn affine_form(
        &self,
        inv: &ExpectedInventory,
        key: &InventoryKey,
    ) -> Result<AffineMode, BindingError> {
        self.check_against(inv)?;
        let summands = inv
            .divergent()
            .get(key)
            .ok_or_else(|| BindingError::UnknownKey(key.to_string()))?;
        let b = self
            .inhomogeneous
            .get(key)
            .cloned()
            .unwrap_or_else(GaussRat::zero);
        self.form(inv, summands, b)
    }

    /// Mechanically derived affine form of the finite part at target order `eps`.
    pub fn finite_form(
        &self,
        inv: &ExpectedInventory,
        eps: i64,
    ) -> Result<AffineMode, BindingError> {
        self.check_against(inv)?;
        let summands = inv
            .finite()
            .get(&eps)
            .ok_or_else(|| BindingError::UnknownKey(format!("finite eps^{eps}")))?;
        let key = InventoryKey::new(crate::endpoint_cert::rational::BigRat::zero(), 0, eps);
        let b = self
            .inhomogeneous
            .get(&key)
            .cloned()
            .unwrap_or_else(GaussRat::zero);
        self.form(inv, summands, b)
    }
}
