//! Exact row-membership witnesses over Q(i) against ONE joint boundary system.
//!
//! A divergent endpoint coefficient is the exact affine form `d = w . c + b`
//! in the integration constants `c` (derived mechanically in
//! [`crate::endpoint_cert::exact`]). Independently derived and reviewed boundary identities
//! state `A c = h`. A witness `y` with `y A = w` and `y h + b = 0` proves
//! `d = y A c + b = y h + b = 0` for every admissible `c`.
//!
//! v2 (`must_fix #1`):
//!
//! * There is exactly one [`JointBoundarySystem`] per certification. Every key
//!   is checked against it, and its full set of original conditions is
//!   validated jointly (`rank A == rank [A|h]`) even when no divergent key
//!   exists. Two separately consistent systems (`c = 0`, `c = 1`) can no
//!   longer certify different keys.
//! * Each row carries a [`Derivation`] bound to the basis, with a derivation
//!   digest and a reviewer distinct from the producer. A row whose kind is the
//!   finiteness of the limit itself is refused. No algebraic comparison with
//!   the target is made: a legitimate independent identity that happens to
//!   coincide with `w` is accepted.
//! * Prefix coverage lives in the inventory, not in selectors mentioned by
//!   identities, so a structural zero (`w = 0`, `b = 0`) with zero asserted
//!   rows is certified, and directions without identities stay free.

use crate::endpoint_cert::digest::Encoder;
use crate::endpoint_cert::rational::GaussRat;
use std::fmt;

/// Kind of an exact boundary identity.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RowKind {
    /// A region proven absent, or an exactly vanishing boundary contribution.
    RegionAbsence,
    /// An exactly known boundary value.
    ExactBoundaryValue,
    /// An exact reduction (IBP / symmetry) identity.
    ReductionIdentity,
    /// A rational invariant of the differential system (`r' = -r M`).
    DifferentialInvariant,
    /// An exact relation between expansion orders (indicial / recurrence).
    ExpansionRecurrence,
    /// "The endpoint coefficient is finite / zero": the desired conclusion.
    EndpointFinitenessAssumption,
}

/// Provenance of one row: source, basis binding and independent review.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Derivation {
    pub source_ref: String,
    pub basis_id: String,
    /// SHA-256 (64 lowercase hex) of the archived derivation.
    pub derivation_sha256: String,
    pub producer: String,
    pub reviewer: String,
}

/// One exact equality `sum_j a[j] c[j] = h`.
#[derive(Clone, Debug)]
pub struct BoundaryRow {
    pub a: Vec<GaussRat>,
    pub h: GaussRat,
    pub kind: RowKind,
    pub derivation: Derivation,
}

/// The single exact boundary system `A c = h` of one certification.
#[derive(Clone, Debug)]
pub struct JointBoundarySystem {
    pub basis_id: String,
    pub sample_id: String,
    /// Labels `(column id, constant epsilon order)`; must equal the inventory's.
    pub unknowns: Vec<(String, i64)>,
    pub rows: Vec<BoundaryRow>,
    /// Labels of transcendental inputs (e.g. `zeta3`) that appear only
    /// numerically. Any entry makes membership unresolved.
    pub transcendental_inputs: Vec<String>,
}

/// The exact affine form `d = w . c + b` of one key.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AffineMode {
    pub w: Vec<GaussRat>,
    pub b: GaussRat,
    pub transcendental_inputs: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum WitnessError {
    DimensionMismatch {
        expected: usize,
        found: usize,
        what: &'static str,
    },
    CircularPremise {
        row: usize,
    },
    /// The system's own `basis_id` or `sample_id` is empty.
    EmptyBinding {
        field: &'static str,
    },
    MissingProvenance {
        row: usize,
        field: &'static str,
    },
    /// Reviewer missing or identical to the producer.
    UnreviewedDerivation {
        row: usize,
    },
    /// The row's derivation is bound to a different basis.
    DerivationBasisMismatch {
        row: usize,
    },
    /// `A c = h` has no solution: rank A < rank [A | h].
    InconsistentBoundary {
        rank_a: usize,
        rank_ah: usize,
    },
    /// `y A != w` at the given column.
    RowCombinationMismatch {
        column: usize,
    },
    /// `y h + b != 0` (boxed: keeps `Result<_, WitnessError>` small).
    NonzeroConstant {
        value: Box<GaussRat>,
    },
    TranscendentalUnresolved {
        inputs: Vec<String>,
    },
}
impl fmt::Display for WitnessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

/// Result of the exact row-membership analysis of one key.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Membership {
    /// `w` is in the row space and `y h + b = 0`: `d = 0` exactly.
    Zero { y: Vec<GaussRat> },
    /// `w` is in the row space and `y h + b = v != 0`: `d = v` exactly.
    ExactNonzero { y: Vec<GaussRat>, value: GaussRat },
    /// `w` is not in the row space of `A`: the identities do not fix `d`.
    NotInRowSpan,
    /// Inputs outside Q(i) without exact identities: no exact conclusion.
    Unresolved { inputs: Vec<String> },
}

/// Summary of the rank structure of `A c = h`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SystemReport {
    pub rank: usize,
    pub unknowns: usize,
    /// `unknowns - rank`: free directions of the integration constants.
    pub nullity: usize,
}

/// Row-reduce `m` in place over Q(i); returns pivot columns (one per pivot row,
/// in row order). Only columns `< col_limit` may hold pivots.
fn rref(m: &mut [Vec<GaussRat>], col_limit: usize) -> Vec<usize> {
    let rows = m.len();
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..col_limit {
        if r == rows {
            break;
        }
        let Some(p) = (r..rows).find(|&i| !m[i][c].is_zero()) else {
            continue;
        };
        m.swap(r, p);
        let inv = m[r][c].inv().expect("nonzero pivot");
        for v in m[r].iter_mut() {
            *v = &*v * &inv;
        }
        let pivot_row = m[r].clone();
        for (i, row) in m.iter_mut().enumerate() {
            if i == r || row[c].is_zero() {
                continue;
            }
            let f = row[c].clone();
            for (v, pv) in row.iter_mut().zip(&pivot_row) {
                if !pv.is_zero() {
                    *v = &*v - &(&f * pv);
                }
            }
        }
        pivots.push(c);
        r += 1;
    }
    pivots
}

fn dot(a: &[GaussRat], b: &[GaussRat]) -> GaussRat {
    a.iter()
        .zip(b)
        .fold(GaussRat::zero(), |acc, (x, y)| &acc + &(x * y))
}

fn is_hex64(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
}

impl JointBoundarySystem {
    /// A system with no asserted identities: every direction is free.
    pub fn empty(basis_id: &str, sample_id: &str, unknowns: &[(String, i64)]) -> Self {
        Self {
            basis_id: basis_id.into(),
            sample_id: sample_id.into(),
            unknowns: unknowns.to_vec(),
            rows: Vec::new(),
            transcendental_inputs: Vec::new(),
        }
    }

    /// Content identity of the whole system (all rows, labels and bindings).
    pub fn id(&self) -> String {
        let mut e = Encoder::new("joint-boundary-system/v2");
        e.field(&self.basis_id)
            .field(&self.sample_id)
            .num(self.unknowns.len());
        for (c, eps) in &self.unknowns {
            e.field(c).num(eps);
        }
        e.num(self.rows.len());
        for r in &self.rows {
            e.field(&format!("{:?}", r.kind));
            let d = &r.derivation;
            e.field(&d.source_ref)
                .field(&d.basis_id)
                .field(&d.derivation_sha256)
                .field(&d.producer)
                .field(&d.reviewer);
            e.num(r.a.len());
            for a in &r.a {
                e.num(&a.re).num(&a.im);
            }
            e.num(&r.h.re).num(&r.h.im);
        }
        e.num(self.transcendental_inputs.len());
        for t in &self.transcendental_inputs {
            e.field(t);
        }
        e.finish()
    }

    /// Provenance, binding, dimensions and joint consistency of ALL rows.
    pub fn validate(&self) -> Result<SystemReport, WitnessError> {
        if self.basis_id.trim().is_empty() {
            return Err(WitnessError::EmptyBinding { field: "basis_id" });
        }
        if self.sample_id.trim().is_empty() {
            return Err(WitnessError::EmptyBinding { field: "sample_id" });
        }
        let n = self.unknowns.len();
        for (i, row) in self.rows.iter().enumerate() {
            if row.a.len() != n {
                return Err(WitnessError::DimensionMismatch {
                    expected: n,
                    found: row.a.len(),
                    what: "boundary row",
                });
            }
            if row.kind == RowKind::EndpointFinitenessAssumption {
                return Err(WitnessError::CircularPremise { row: i });
            }
            let d = &row.derivation;
            if d.source_ref.trim().is_empty() {
                return Err(WitnessError::MissingProvenance {
                    row: i,
                    field: "source_ref",
                });
            }
            if !is_hex64(&d.derivation_sha256) {
                return Err(WitnessError::MissingProvenance {
                    row: i,
                    field: "derivation_sha256",
                });
            }
            if d.producer.trim().is_empty() {
                return Err(WitnessError::MissingProvenance {
                    row: i,
                    field: "producer",
                });
            }
            if d.reviewer.trim().is_empty() || d.reviewer.trim() == d.producer.trim() {
                return Err(WitnessError::UnreviewedDerivation { row: i });
            }
            if d.basis_id != self.basis_id {
                return Err(WitnessError::DerivationBasisMismatch { row: i });
            }
        }
        let mut aug: Vec<Vec<GaussRat>> = self
            .rows
            .iter()
            .map(|r| {
                let mut v = r.a.clone();
                v.push(r.h.clone());
                v
            })
            .collect();
        let pivots = rref(&mut aug, n + 1);
        let rank_ah = pivots.len();
        let rank_a = pivots.iter().filter(|&&c| c < n).count();
        if rank_a != rank_ah {
            return Err(WitnessError::InconsistentBoundary { rank_a, rank_ah });
        }
        Ok(SystemReport {
            rank: rank_a,
            unknowns: n,
            nullity: n - rank_a,
        })
    }

    fn check_mode(&self, mode: &AffineMode) -> Result<(), WitnessError> {
        if mode.w.len() != self.unknowns.len() {
            return Err(WitnessError::DimensionMismatch {
                expected: self.unknowns.len(),
                found: mode.w.len(),
                what: "mode weights w",
            });
        }
        Ok(())
    }

    fn transcendental(&self, mode: &AffineMode) -> Vec<String> {
        let mut inputs = self.transcendental_inputs.clone();
        inputs.extend(mode.transcendental_inputs.iter().cloned());
        inputs
    }

    /// Search for a witness: solve `A^T y = w` exactly, then evaluate `y h + b`.
    /// Since `A c = h` is consistent, `y h` does not depend on which solution
    /// `y` is taken (any two differ by `z` with `z A = 0`, hence `z h = 0`).
    pub fn membership(&self, mode: &AffineMode) -> Result<Membership, WitnessError> {
        self.validate()?;
        self.check_mode(mode)?;
        let inputs = self.transcendental(mode);
        if !inputs.is_empty() {
            return Ok(Membership::Unresolved { inputs });
        }
        let m = self.rows.len();
        let mut t: Vec<Vec<GaussRat>> = (0..self.unknowns.len())
            .map(|j| {
                let mut v: Vec<GaussRat> = self.rows.iter().map(|r| r.a[j].clone()).collect();
                v.push(mode.w[j].clone());
                v
            })
            .collect();
        let pivots = rref(&mut t, m + 1);
        if pivots.contains(&m) {
            return Ok(Membership::NotInRowSpan);
        }
        let mut y = vec![GaussRat::zero(); m];
        for (r, &c) in pivots.iter().enumerate() {
            y[c] = t[r][m].clone();
        }
        self.verify_combination(mode, &y)?;
        let h: Vec<GaussRat> = self.rows.iter().map(|r| r.h.clone()).collect();
        let value = &dot(&y, &h) + &mode.b;
        if value.is_zero() {
            Ok(Membership::Zero { y })
        } else {
            Ok(Membership::ExactNonzero { y, value })
        }
    }

    fn verify_combination(&self, mode: &AffineMode, y: &[GaussRat]) -> Result<(), WitnessError> {
        if y.len() != self.rows.len() {
            return Err(WitnessError::DimensionMismatch {
                expected: self.rows.len(),
                found: y.len(),
                what: "witness y",
            });
        }
        for j in 0..self.unknowns.len() {
            let col: Vec<GaussRat> = self.rows.iter().map(|r| r.a[j].clone()).collect();
            if dot(y, &col) != mode.w[j] {
                return Err(WitnessError::RowCombinationMismatch { column: j });
            }
        }
        Ok(())
    }

    /// Independent verification of a supplied witness: joint consistency and
    /// provenance of `A c = h`, `y A = w` and `y h + b = 0`, all exact.
    pub fn verify_witness(&self, mode: &AffineMode, y: &[GaussRat]) -> Result<(), WitnessError> {
        self.validate()?;
        self.check_mode(mode)?;
        let inputs = self.transcendental(mode);
        if !inputs.is_empty() {
            return Err(WitnessError::TranscendentalUnresolved { inputs });
        }
        self.verify_combination(mode, y)?;
        let h: Vec<GaussRat> = self.rows.iter().map(|r| r.h.clone()).collect();
        let value = &dot(y, &h) + &mode.b;
        if !value.is_zero() {
            return Err(WitnessError::NonzeroConstant {
                value: Box::new(value),
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(v: i64) -> GaussRat {
        GaussRat::from_i64(v)
    }
    fn deriv() -> Derivation {
        Derivation {
            source_ref: "unit test".into(),
            basis_id: "B".into(),
            derivation_sha256: "0".repeat(64),
            producer: "producer-a".into(),
            reviewer: "reviewer-b".into(),
        }
    }
    fn row(a: &[i64], h: i64) -> BoundaryRow {
        BoundaryRow {
            a: a.iter().map(|&x| g(x)).collect(),
            h: g(h),
            kind: RowKind::ExactBoundaryValue,
            derivation: deriv(),
        }
    }
    fn sys(n: usize, rows: Vec<BoundaryRow>) -> JointBoundarySystem {
        let unknowns: Vec<(String, i64)> = (0..n).map(|j| (format!("c{j}"), 0)).collect();
        JointBoundarySystem {
            rows,
            ..JointBoundarySystem::empty("B", "S", &unknowns)
        }
    }
    fn mode(w: &[i64], b: i64) -> AffineMode {
        AffineMode {
            w: w.iter().map(|&x| g(x)).collect(),
            b: g(b),
            transcendental_inputs: vec![],
        }
    }

    #[test]
    fn empty_bindings_are_rejected_and_row_length_is_in_the_id() {
        let mut s = sys(1, vec![row(&[1], 0)]);
        assert!(s.validate().is_ok());
        s.basis_id = " ".into();
        assert_eq!(
            s.validate(),
            Err(WitnessError::EmptyBinding { field: "basis_id" })
        );
        let mut s = sys(1, vec![]);
        s.sample_id = String::new();
        assert_eq!(
            s.validate(),
            Err(WitnessError::EmptyBinding { field: "sample_id" })
        );
        // Each row's coefficient count is part of the identity (length-prefixed row).
        let a = sys(2, vec![row(&[1, 2], 3)]);
        let mut b = a.clone();
        b.rows[0].a.pop();
        assert_ne!(a.id(), b.id());
    }

    #[test]
    fn witness_found_for_combination_of_rows() {
        let s = sys(3, vec![row(&[1, 1, 0], 2), row(&[0, 1, -1], 5)]);
        let m = mode(&[1, 2, -1], -7);
        match s.membership(&m).unwrap() {
            Membership::Zero { y } => s.verify_witness(&m, &y).unwrap(),
            other => panic!("{other:?}"),
        }
        assert_eq!(s.validate().unwrap().nullity, 1);
    }

    #[test]
    fn redundant_rows_do_not_change_yh() {
        let s = sys(2, vec![row(&[1, 0], 3), row(&[2, 0], 6), row(&[0, 1], 1)]);
        assert_eq!(s.validate().unwrap().rank, 2);
        assert!(matches!(
            s.membership(&mode(&[1, 1], -4)).unwrap(),
            Membership::Zero { .. }
        ));
        assert_eq!(
            s.membership(&mode(&[1, 1], 0)).unwrap(),
            Membership::ExactNonzero {
                y: vec![g(1), g(0), g(1)],
                value: g(4)
            }
        );
    }

    #[test]
    fn provenance_is_checked_mechanically() {
        let mut r = row(&[1], 0);
        r.derivation.reviewer = r.derivation.producer.clone();
        assert_eq!(
            sys(1, vec![r]).validate(),
            Err(WitnessError::UnreviewedDerivation { row: 0 })
        );
        let mut r = row(&[1], 0);
        r.derivation.derivation_sha256 = "not-a-digest".into();
        assert!(matches!(
            sys(1, vec![r]).validate(),
            Err(WitnessError::MissingProvenance { .. })
        ));
        let mut r = row(&[1], 0);
        r.derivation.basis_id = "other".into();
        assert_eq!(
            sys(1, vec![r]).validate(),
            Err(WitnessError::DerivationBasisMismatch { row: 0 })
        );
        let mut r = row(&[1], 0);
        r.kind = RowKind::EndpointFinitenessAssumption;
        assert_eq!(
            sys(1, vec![r]).validate(),
            Err(WitnessError::CircularPremise { row: 0 })
        );
    }

    #[test]
    fn system_identity_changes_with_any_row() {
        let a = sys(1, vec![row(&[1], 0)]);
        let b = sys(1, vec![row(&[1], 1)]);
        assert_ne!(a.id(), b.id());
        assert_eq!(a.id(), sys(1, vec![row(&[1], 0)]).id());
    }
}
