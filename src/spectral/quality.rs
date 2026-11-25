//! Quality checks for generated and previously recorded spectral gluing samples.

use crate::{Error, Result};

/// The internal consistency of one glued sample, summarized for acceptance.
/// Digits are significant digits of agreement (999 for exact agreement).
#[derive(Clone, Debug)]
pub struct GluingQuality {
    /// Smallest tail-split agreement of a glued master.
    pub min_master_tail_split_digits: f64,
    /// Smallest tail-split agreement of a contour integral.
    pub min_contour_tail_split_digits: f64,
    /// Smallest agreement of a target's large-z expansion with its value
    /// transported to the last arm node.
    pub min_asym_vs_node_digits: f64,
    /// Smallest node-versus-endpoint agreement of the eta-independent
    /// targets, if there are any.
    pub min_eta_independent_digits: Option<f64>,
    pub bubble_self_check_digits: f64,
    /// `SpectralSample::log_terms_residual`: dropped logarithmic part of the
    /// large-z expansions relative to the kept part.
    pub log_terms_residual: f64,
    /// Largest |Im| of an endpoint value that `chain_const` / `product_T1`
    /// terms use through its real part, relative to the largest |Re| of all
    /// endpoint values (0 when no such term occurs).
    pub endpoint_imaginary_relative: f64,
}

/// Acceptance thresholds for [`GluingQuality`].
#[derive(Clone, Copy, Debug)]
pub struct GluingAcceptance {
    /// Every agreement must reach `min_digits`; the relative log residual
    /// and the relative imaginary part must stay below `10^-min_digits`.
    pub min_digits: f64,
}

impl GluingAcceptance {
    /// The violated thresholds, empty when the sample is acceptable.
    pub fn violations(&self, quality: &GluingQuality) -> Vec<String> {
        let mut out = Vec::new();
        let mut digits = |name: &str, value: f64| {
            // NaN (an undefined agreement) is a violation.
            if !(value >= self.min_digits) {
                out.push(format!("{name} {value:.1} < {:.1} digits", self.min_digits));
            }
        };
        digits("master tail split", quality.min_master_tail_split_digits);
        digits("contour tail split", quality.min_contour_tail_split_digits);
        digits("expansion vs arm node", quality.min_asym_vs_node_digits);
        if let Some(value) = quality.min_eta_independent_digits {
            digits("eta-independent node vs endpoint", value);
        }
        digits("bubble self check", quality.bubble_self_check_digits);
        let bound = 10f64.powf(-self.min_digits);
        for (name, value) in [
            ("log terms residual", quality.log_terms_residual),
            (
                "endpoint imaginary part",
                quality.endpoint_imaginary_relative,
            ),
        ] {
            if !(value <= bound) {
                out.push(format!("{name} {value:.3e} > {bound:.1e}"));
            }
        }
        out
    }

    pub fn check(&self, quality: &GluingQuality) -> Result<()> {
        let violations = self.violations(quality);
        if violations.is_empty() {
            Ok(())
        } else {
            Err(Error::Accuracy(format!(
                "glued sample fails acceptance: {}",
                violations.join("; ")
            )))
        }
    }
}
