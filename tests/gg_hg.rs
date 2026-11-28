//! Complete supplied mixed QCD–EW Higgs-plus-jet systems; no Mathematica required.
#[path = "common/gg_hg.rs"]
mod gg_hg;
use symbolica_amflow::{Precision, Result};

#[test]
fn complete_planar_gg_hg_system_matches_original_and_restarts() -> Result<()> {
    let fixture = gg_hg::fixture();
    gg_hg::evaluate_case(&fixture, 0, 40, 64)?;
    Ok(())
}

#[test]
#[ignore = "full48/61 systems, four W/Z permutations and precision/order refinement; run in release mode"]
fn complete_crossed_gg_hg_systems_refine_and_match_original() -> Result<()> {
    let fixture = gg_hg::fixture();
    let p = Precision::decimal(120)?;
    assert_eq!(fixture["cases"].as_array().unwrap().len(), 16);
    let mut count = 0;
    let mut boundaries = Vec::new();
    for index in 0..16 {
        let low = gg_hg::evaluate_case(&fixture, index, 40, 64)?;
        let high = gg_hg::evaluate_case(&fixture, index, 60, 96)?;
        for (a, b) in low
            .coefficients
            .iter()
            .flatten()
            .zip(high.coefficients.iter().flatten())
        {
            assert!(
                p.norm(&p.sub(a, b)) < p.tolerance(24),
                "case{index} refinement"
            );
            count += 1;
        }
        boundaries.push(high);
    }
    assert_eq!(count, 4360);
    gg_hg::check_projections(&fixture, &boundaries)?;
    Ok(())
}

#[test]
fn canonical_kernel_matches_original_endpoints_and_an_independent_record() -> Result<()> {
    let fixture = gg_hg::fixture();
    // Planar and nonplanar W boundaries of the second crossing, in double-
    // double arithmetic, against the original solver's end points.
    gg_hg::kernel_case(&fixture, 1, None, 16, 8)?;
    gg_hg::kernel_case(&fixture, 9, None, 16, 8)?;
    // The same planar boundary in MPFR arithmetic at a tighter local budget.
    gg_hg::kernel_case(&fixture, 1, None, 20, 20)?;
    // From the W record to the Z record of the same crossing: a path in all
    // three variables over several charts, compared with a boundary that was
    // generated independently of the one transported.
    gg_hg::kernel_case(&fixture, 1, Some(5), 16, 8)?;
    Ok(())
}

#[test]
#[ignore = "both full systems, all sixteen records and their W/Z partners; run in release mode"]
fn canonical_kernel_matches_all_original_endpoints_and_partner_records() -> Result<()> {
    let fixture = gg_hg::fixture();
    for index in 0..16 {
        let kernel = gg_hg::kernel_case(&fixture, index, None, 16, 8)?.boundary;
        // The checked interface from the same boundary: both carry their own
        // estimates, and the kernel must also agree with it directly.
        let checked = gg_hg::evaluate_case(&fixture, index, 40, 64)?;
        let p = Precision::decimal(120)?;
        for (order, row) in kernel.coefficients.iter().enumerate() {
            for (component, value) in row.iter().enumerate() {
                let allowed = kernel.accuracy.comparison_errors()[order][component].clone()
                    + &checked.accuracy.comparison_errors()[order][component];
                assert!(
                    p.norm(&p.sub(value, &checked.coefficients[order][component])) <= allowed,
                    "case{index} order {order} component {component}"
                );
            }
        }
        // W records pair with the Z record four places later, and back.
        let partner = if index % 8 < 4 { index + 4 } else { index - 4 };
        gg_hg::kernel_case(&fixture, index, Some(partner), 16, 8)?;
    }
    // A local budget of 10^-27 is below the rounding of double-double
    // arithmetic on the long nonplanar path, but 18 digits stay reachable:
    // the kernel repeats the transport in double-double arithmetic with a
    // relaxed budget instead of restarting in MPFR.
    let relaxed = gg_hg::kernel_case(&fixture, 9, Some(13), 18, 9)?;
    assert_eq!(relaxed.boundary.accuracy.working_bits(), 107);
    let diagnostics = relaxed.diagnostics.as_ref().unwrap();
    assert!(diagnostics.budget_relaxations >= 1, "{diagnostics:?}");
    assert!(diagnostics.budget_digits < 18 + 9, "{diagnostics:?}");
    assert_eq!(diagnostics.precision_escalations, 0, "{diagnostics:?}");
    // One more guard digit selects MPFR arithmetic from the start.
    let multiprecision = gg_hg::kernel_case(&fixture, 9, Some(13), 18, 10)?;
    assert!(multiprecision.boundary.accuracy.working_bits() > 107);
    Ok(())
}
