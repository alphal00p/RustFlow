//! First-attempt arithmetic for ordinary evaluations whose physical endpoint
//! projection has divergent buckets.
//!
//! A divergent bucket (a negative power or a logarithm of `eta`) must cancel
//! to the endpoint check ceiling. Where its weights are much larger than the
//! finite part's, such as `eps^-5` poles of a reduction at `eps ~ 1e-7`, the
//! cancellation needs constants more accurate than the working precision.
//! Their accuracy is set by the boundary data and recursive children they are
//! matched from, which the evaluation precision (`digits + guard_digits +
//! arithmetic_guard_digits`) controls; the transport's own tolerance and
//! precision do not move it. Without a sized first attempt such a flow fails
//! its check, and the precision retry repeats the whole evaluation.
//!
//! The excess is estimated before the boundary data, from the endpoint basis
//! and the reduction weights alone (`frobenius::divergent_factor_digits`),
//! and becomes arithmetic guard digits of the first attempt
//! (`transport_profile::divergent_bucket_guard`). Flows whose buckets need
//! no more than the working precision keep their options.

use super::*;

impl PreparedFlow {
    /// The reduction weights of every target on the master basis.
    pub(super) fn target_weights(&self) -> Vec<Vec<Atom>> {
        self.reduced
            .targets
            .iter()
            .map(|target| {
                self.reduced
                    .basis
                    .iter()
                    .map(|i| target.get(i).cloned().unwrap_or_default())
                    .collect::<Vec<_>>()
            })
            .collect()
    }

    /// Options for the first attempt of an ordinary evaluation at `eps`:
    /// `options` with at least [`transport_profile::divergent_bucket_guard`]
    /// arithmetic guard digits, or `None` when that is no more than it has.
    ///
    /// The estimate only advises the first attempt and never decides how an
    /// evaluation fails: a flow that `evaluate_once` returns or rejects
    /// before its endpoint projection (no masters, another epsilon sample,
    /// invalid options) is not estimated, and an estimate that fails leaves
    /// the first attempt unsized, so the evaluation reports its own error in
    /// its own order. Only cancellation is passed on.
    pub(super) fn first_attempt_options(
        &self,
        eps: &Rational,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Option<FlowOptions>> {
        if self.reduced.basis.is_empty()
            || self
                .epsilon_sample
                .as_ref()
                .is_some_and(|sample| sample != eps)
            || options.validate().is_err()
        {
            return Ok(None);
        }
        let started = std::time::Instant::now();
        let estimate = self.divergent_factor_estimate(eps, options, context);
        let (factor_digits, order, parts) = match estimate {
            Ok(estimate) => estimate,
            Err(Error::Cancelled) => return Err(Error::Cancelled),
            Err(error) => {
                crate::ode::transport_trace::record("first_attempt", || {
                    serde_json::json!({
                        "key": blake3::hash(format!("{:?}", self.family).as_bytes()).to_hex()[..12],
                        "eps": eps.to_f64(),
                        "error": error.to_string().chars().take(200).collect::<String>(),
                        "seconds": started.elapsed().as_secs_f64(),
                    })
                });
                return Ok(None);
            }
        };
        // `options` validated above, so the rule cannot overflow; an error
        // here would still be the estimate's, and leaves the attempt unsized.
        let guard = factor_digits
            .and_then(|digits| transport_profile::divergent_bucket_guard(options, digits).ok())
            .unwrap_or(0);
        crate::ode::transport_trace::record("first_attempt", || {
            serde_json::json!({
                "key": blake3::hash(format!("{:?}", self.family).as_bytes()).to_hex()[..12],
                "eps": eps.to_f64(),
                "factor_digits": factor_digits,
                "guard": guard,
                "order": order,
                "seconds": started.elapsed().as_secs_f64(),
                "weights_seconds": parts[0],
                "preparation_seconds": parts[1],
                "skeleton_seconds": parts[2],
                "order_seconds": parts[3],
                "basis_seconds": parts[4],
                "sums_seconds": parts[5],
                "targets": self.reduced.targets.len(),
                "masters": self.reduced.basis.len(),
            })
        });
        if guard <= options.arithmetic_guard_digits {
            return Ok(None);
        }
        let mut sized = options.clone();
        sized.arithmetic_guard_digits = guard;
        // Options the estimate made invalid would fail the evaluation with
        // the estimate's error: leave the attempt unsized instead.
        Ok(sized.validate().is_ok().then_some(sized))
    }

    /// The largest divergent-bucket factor digits of the targets at `eps`
    /// ([`frobenius::divergent_factor_digits`]), the projection order they
    /// were read at, and for the trace the seconds of the weights, the
    /// preparation, the order-one basis, the projection order, the basis at
    /// that order and the factor sums.
    ///
    /// The endpoint basis is evaluated at the working precision and only to
    /// the order the projection reads ([`frobenius::limit_projection_order`]).
    fn divergent_factor_estimate(
        &self,
        eps: &Rational,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Option<f64>, usize, [f64; 6])> {
        let mut parts = [0.0; 6];
        let mut started = std::time::Instant::now();
        let mut lap = |part: usize| {
            parts[part] = started.elapsed().as_secs_f64();
            started = std::time::Instant::now();
        };
        let weights = self.target_weights();
        lap(0);
        let working = transport_profile::working_precision(options)?;
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(self.family.epsilon), working.rational(eps))]);
        let preparation = self
            .frobenius_preparations
            .get(&self.system, false, context)?;
        lap(1);
        let mut skeleton =
            preparation.evaluate_with_fixed_sums(working, &parameters, 1, context)?;
        self.lift_exponents(&mut skeleton, false)?;
        lap(2);
        let order = frobenius::limit_projection_order(
            &skeleton,
            &weights,
            self.family.epsilon,
            self.system.variable,
            options.series_order,
        );
        lap(3);
        let basis = if order <= 1 {
            skeleton
        } else {
            drop(skeleton);
            let mut basis =
                preparation.evaluate_with_fixed_sums(working, &parameters, order, context)?;
            self.lift_exponents(&mut basis, false)?;
            basis
        };
        lap(4);
        let factor_digits = frobenius::divergent_factor_digits(
            &basis,
            &weights,
            self.family.epsilon,
            self.system.variable,
            &parameters,
        )?;
        lap(5);
        Ok((factor_digits, order, parts))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frobenius::divergent_factor_digits;

    fn eta() -> Symbol {
        symbol!("divergent_guard_tests::eta")
    }

    fn eps() -> Symbol {
        symbol!("divergent_guard_tests::eps")
    }

    fn atom(text: &str) -> Atom {
        Atom::parse(
            &text
                .replace("eta", "divergent_guard_tests::eta")
                .replace("eps", "divergent_guard_tests::eps"),
            "divergent_guard_tests",
            Default::default(),
        )
        .unwrap()
    }

    /// A constant and a regulated `eta^-eps` sector.
    fn basis(
        p: Precision,
    ) -> Result<(
        frobenius::FrobeniusBasis,
        ahash::HashMap<Atom, ComplexFloat>,
    )> {
        let context = RunContext::default();
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(eps()), p.rational(&Rational::from((1, 1000))))]);
        let system = DifferentialSystem {
            variable: eta(),
            matrix: vec![
                vec![atom("0"), atom("0")],
                vec![atom("0"), atom("-eps/eta")],
            ],
        };
        let basis = system
            .prepare_frobenius(&context)?
            .evaluate(p, &parameters, 8, &context)?;
        Ok((basis, parameters))
    }

    /// `a/eta + b` on the constant sector gives a divergent bucket of factor
    /// `|a|` against a finite part of `|b|`, whatever the column's
    /// normalization; the regulated sector never enters, and weights without
    /// a pole have no divergent bucket.
    #[test]
    fn divergent_factor_digits_compare_the_bucket_with_the_finite_part() -> Result<()> {
        let p = Precision::decimal(60)?;
        let (basis, parameters) = basis(p)?;
        let digits = |weights: Vec<Vec<&str>>| {
            let weights = weights
                .into_iter()
                .map(|w| w.into_iter().map(atom).collect())
                .collect::<Vec<Vec<Atom>>>();
            divergent_factor_digits(&basis, &weights, eps(), eta(), &parameters)
        };
        let found = digits(vec![vec!["10^40/eta + 3", "1/eta"]])?.unwrap();
        assert!((found - (40.0 - 3f64.log10())).abs() < 1e-9, "{found}");
        // The largest over targets and buckets.
        let found = digits(vec![
            vec!["10^40/eta + 3", "0"],
            vec!["10^20/eta^2 + 10^50/eta + 1", "0"],
        ])?
        .unwrap();
        assert!((found - 50.0).abs() < 1e-9, "{found}");
        assert_eq!(digits(vec![vec!["3 + eta", "1/eta"]])?, None);
        Ok(())
    }

    /// Digits 20 and guard 53 work at 73 digits and check divergent buckets
    /// at 51 (`decimal(73)` is 259 bits): a bucket 40.3 digits above its
    /// finite part needs 18.3 more digits, one 22 digits above needs none.
    #[test]
    fn the_first_attempt_guard_is_the_bucket_excess_over_the_working_precision() -> Result<()> {
        let options = FlowOptions {
            digits: 20,
            guard_digits: 53,
            ..FlowOptions::default()
        };
        assert_eq!(transport_profile::endpoint_check_digits(&options)?, 51);
        assert_eq!(
            transport_profile::divergent_bucket_guard(&options, 40.3)?,
            19
        );
        assert_eq!(
            transport_profile::divergent_bucket_guard(&options, 22.0)?,
            0
        );
        assert_eq!(
            transport_profile::divergent_bucket_guard(&options, -100.0)?,
            0
        );
        assert_eq!(
            transport_profile::divergent_bucket_guard(&options, f64::INFINITY)?,
            0
        );
        Ok(())
    }
}
