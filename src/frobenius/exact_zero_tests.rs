//! An analytically vanishing basis coefficient that the MPFR right-hand
//! sides leave exactly zero (each product is rounded, and
//! `round(3 * round(-7/3)) == -7` exactly) and that the fixed-width sums
//! leave at a residual below the rounding (`-7 - 3 * round(-7/3) != 0`).
//!
//! System (y' = M y):
//!   M = [[-7/(3x), 0, 1/(1+3x)], [0, -7/(3x), 0], [0, 0, 1/(2x)]].
//! Row 0 is `x (1 + 3x) y0' = (-7/3 - 7x) y0 + x y2`. For the column
//! `x^(-7/3) e0` the order-1 right-hand side is `-7 * 1 - 3 * (-7/3) * 1`,
//! analytically zero. A sealed projection (`project_limit_at_digits`, no
//! refined basis) of weights (1, -1, 0) on constants (1, 1, 0) cancels the
//! leading power exactly; the power `x^(-4/3)` is fed by that coefficient
//! only, and the projection skips it only when it is exactly empty.
use super::*;

fn system() -> DifferentialSystem {
    DifferentialSystem {
        variable: symbol!("exact_zero::x"),
        matrix: [
            ["-7/(3*exact_zero::x)", "0", "1/(1+3*exact_zero::x)"],
            ["0", "-7/(3*exact_zero::x)", "0"],
            ["0", "0", "1/(2*exact_zero::x)"],
        ]
        .iter()
        .map(|row| row.iter().map(|entry| parse!(entry)).collect())
        .collect(),
    }
}

/// Constants one on the two columns of exponent -7/3, zero on the third.
fn constants(p: Precision, basis: &FrobeniusBasis) -> Vec<C> {
    basis
        .columns
        .iter()
        .map(|c| {
            if c.exponent == Atom::num((-7, 3)) {
                p.i(1)
            } else {
                p.zero()
            }
        })
        .collect()
}

/// The largest order-1 first component among the columns of exponent -7/3.
fn residual(p: Precision, basis: &FrobeniusBasis) -> Float {
    basis
        .columns
        .iter()
        .filter(|c| c.exponent == Atom::num((-7, 3)))
        .map(|c| p.norm(&c.coefficients[1][0][0]))
        .fold(p.real(0), |a, b| if a > b { a } else { b })
}

#[test]
fn the_sealed_projection_reads_the_exact_zeros_of_the_mpfr_sums() -> Result<()> {
    let system = system();
    let (x, epsilon) = (system.variable, symbol!("exact_zero::eps"));
    let context = RunContext::default();
    let prepared = system.prepare_frobenius(&context)?;
    let values = ahash::HashMap::default();
    let weights = [Atom::num(1), Atom::num(-1), Atom::num(0)];
    for bits in [128u32, 250, 400, 1080] {
        let p = Precision { bits };
        // The bases a sealed projection reads: exact zeros, and no divergence.
        for basis in [
            prepared.evaluate(p, &values, 6, &context)?,
            prepared.evaluate_endpoint(p, &values, 6, &context)?,
        ] {
            assert_eq!(residual(p, &basis), p.real(0), "{bits} bits");
            let value = project_limit_at_digits(
                &basis,
                &constants(p, &basis),
                &weights,
                epsilon,
                x,
                &values,
                bits / 5,
            )?;
            assert_eq!(value, p.zero(), "{bits} bits");
        }
        // The fixed-width sums leave a residual below the rounding where they
        // apply (2 to 16 limbs), which the sealed projection must reject and
        // the ordinary flow's refined basis resolves.
        let basis = prepared.evaluate_with_fixed_sums(p, &values, 6, &context)?;
        let left = residual(p, &basis);
        assert!(left <= p.powi(&p.i(2), 8 - i64::from(bits)).re, "{bits} bits: {left:e}");
        let sealed = project_limit_at_digits(
            &basis,
            &constants(p, &basis),
            &weights,
            epsilon,
            x,
            &values,
            bits / 5,
        );
        if left == p.real(0) {
            assert_eq!(sealed?, p.zero(), "{bits} bits");
        } else {
            assert!(bits <= 1024, "{bits} bits take the MPFR sums");
            assert!(
                matches!(&sealed, Err(Error::Accuracy(message)) if message.contains("uncancelled")),
                "{bits} bits: {sealed:?}"
            );
        }
        let fine = Precision {
            bits: bits + (bits / 2).max(64),
        };
        // The refined basis takes the MPFR sums: the entry is an exact zero
        // there, and the first refinement settles the bucket.
        let refined = prepared.evaluate_refined(fine, &values, 6, &context)?;
        assert_eq!(residual(fine, &refined), fine.real(0), "{bits} bits");
        let asked = std::cell::RefCell::new(Vec::new());
        let refine = |level: u32| -> Result<&FrobeniusBasis> {
            asked.borrow_mut().push(level);
            Ok(&refined)
        };
        let terms = project_limit_terms(
            &basis,
            &constants(p, &basis),
            None,
            &weights,
            epsilon,
            x,
            &values,
            bits / 5,
            Some(&refine),
        )?;
        assert!(terms.divergences.is_empty(), "{bits} bits");
        assert_eq!(terms.value, p.zero(), "{bits} bits");
        assert!(asked.borrow().iter().all(|level| *level == 1), "{bits} bits: {:?}", asked.borrow());
    }
    Ok(())
}

/// With the native kernels the residual is there: the test above is not
/// vacuous, and neither `evaluate` nor the refined basis may take the
/// fixed-width sums.
#[cfg(feature = "native")]
#[test]
fn the_fixed_width_sums_leave_a_residual_below_the_rounding() -> Result<()> {
    let context = RunContext::default();
    let prepared = system().prepare_frobenius(&context)?;
    let values = ahash::HashMap::default();
    for bits in [128u32, 250, 400] {
        let p = Precision { bits };
        let basis = prepared.evaluate_with_fixed_sums(p, &values, 6, &context)?;
        assert!(residual(p, &basis) > p.real(0), "{bits} bits");
        let refined = prepared.evaluate_refined(p, &values, 6, &context)?;
        assert_eq!(residual(p, &refined), p.real(0), "{bits} bits");
    }
    Ok(())
}
