//! Python: each EvaluationOptions object carries its own endpoint policy and
//! tolerance, and terminal endpoint outcomes have their own exceptions,
//! which are not NumericalError (a retryable failure for many callers).
use pyo3::{
    prelude::*,
    types::{PyDict, PyModule},
};
use symbolica::api::python::create_symbolica_module;

#[test]
fn endpoint_policies_are_per_options_and_terminal_classes_are_distinct() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let core = PyModule::new(py, "symbolica.core")?;
        create_symbolica_module(&core)?;
        let integration = PyModule::new(py, "symbolica.community.hep.integration")?;
        super::register(&integration)?;
        let locals = PyDict::new(py);
        locals.set_item("integration", integration)?;
        py.run(
            c"
off = integration.EvaluationOptions(digits=20, endpoint_certification='off')
enforce = integration.EvaluationOptions(digits=30, endpoint_certification='enforce')
report = integration.EvaluationOptions(digits=30, endpoint_certification='report',
                                       endpoint_tolerance_digits=25)
# Two simultaneous policies and tolerances, independent of each other.
assert (off.endpoint_certification, off.endpoint_tolerance_digits) == ('off', 20)
assert (enforce.endpoint_certification, enforce.endpoint_tolerance_digits) == ('enforce', 30)
assert (report.endpoint_certification, report.endpoint_tolerance_digits) == ('report', 25)
assert enforce.endpoint_statistics()['projections'] == 0
try:
    integration.EvaluationOptions(endpoint_certification='relaxed')
    raise AssertionError('unknown endpoint mode accepted')
except integration.InvalidInputError:
    pass
# Terminal endpoint outcomes: own classes, never NumericalError.
for name in ['CertifiedDivergenceError', 'EndpointConflictError', 'EndpointWithheldError']:
    cls = getattr(integration, name)
    assert issubclass(cls, integration.EndpointCertificationError)
    assert issubclass(cls, integration.EvaluationError)
    assert not issubclass(cls, integration.NumericalError)
    assert name in integration.__all__
",
            None,
            Some(&locals),
        )
    })
    .unwrap();
}

#[test]
fn terminal_endpoint_errors_map_to_their_own_exceptions() {
    Python::initialize();
    Python::attach(|py| {
        let withheld = super::error(crate::Error::EndpointWithheld {
            cause: "c".into(),
            reason: "r".into(),
        });
        assert!(withheld.is_instance_of::<super::EndpointWithheldError>(py));
        let divergent = super::error(crate::Error::CertifiedDivergence {
            key: "k".into(),
            proof: "p".into(),
        });
        assert!(divergent.is_instance_of::<super::CertifiedDivergenceError>(py));
        let conflict = super::error(crate::Error::EndpointConflict {
            key: None,
            reason: "r".into(),
        });
        assert!(conflict.is_instance_of::<super::EndpointConflictError>(py));
        for e in [&withheld, &divergent, &conflict] {
            assert!(e.is_instance_of::<super::EndpointCertificationError>(py));
            assert!(!e.is_instance_of::<super::NumericalError>(py));
        }
        // Control: a retryable numerical failure stays a NumericalError.
        let numerical = super::error(crate::Error::Numerical("n".into()));
        assert!(numerical.is_instance_of::<super::NumericalError>(py));
        assert!(!numerical.is_instance_of::<super::EndpointCertificationError>(py));
    });
}
