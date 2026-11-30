//! Cache-first transport between regular physical kinematic points.
//!
//! Every request selects a compatible boundary before forming its path. Accepted
//! intermediate physical points are independently checked and retained. The
//! ordinary interface supports regular straight paths. An explicitly bound
//! prescribed interface reuses the same engine for threshold detours. Explicit
//! singular endpoint requests retain regular matching anchors and separately
//! validated terminal evidence.
mod uncertainty;

use crate::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, AlgebraicSystem, CanonicalAlgebraicSystem,
    CompiledAlgebraicSystem, KernelRequest, KernelSolution, PreparedAlgebraicSystem, check_orders,
};
use crate::diffexp::{EpsilonSolution, EpsilonSystem, transport_epsilon};
use crate::kinematics::{KinematicPath, KinematicSystem};
use crate::stage_timing::{Stage, stage};
use crate::transport_cache::{
    BoundaryAccuracy, BoundaryIdentity, BoundaryQuery, CachedBoundary, CachedPoint, EpsilonRange,
    PhysicalContinuation, PointKind, RootGerm, RootSheet, RustFlowCache, TransportCost,
};
use crate::{Error, FlowOptions, Precision, Prescription, Result, RunContext};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};
use std::{cell::RefCell, collections::BTreeMap, rc::Rc};
use symbolica::prelude::*;

/// A planner-generated affine physical route. Vertices are exact binary
/// rational images of the certified rounded contour, shared by all refinements.
#[derive(Clone, Debug)]
pub struct PhysicalRoute {
    pub path: KinematicPath,
    pub waypoints: Vec<Atom>,
    pub crossings: Vec<crate::contour::ContourCrossing>,
}

/// Geometry alone does not establish the integral's global monodromy. The
/// caller must admit each candidate route into the identity's declared domain.
pub trait HomotopyAdmission {
    fn admit(
        &self,
        source: &CachedBoundary,
        destination: &CachedPoint,
        route: &PhysicalRoute,
    ) -> Result<bool>;
}
impl<F> HomotopyAdmission for F
where
    F: Fn(&CachedBoundary, &CachedPoint, &PhysicalRoute) -> Result<bool>,
{
    fn admit(
        &self,
        source: &CachedBoundary,
        destination: &CachedPoint,
        route: &PhysicalRoute,
    ) -> Result<bool> {
        self(source, destination, route)
    }
}

#[derive(Clone, Copy)]
enum RouteMode<'a> {
    Straight,
    Prescribed(&'a dyn HomotopyAdmission),
}
impl RouteMode<'_> {
    fn is_prescribed(self) -> bool {
        matches!(self, Self::Prescribed(_))
    }
}

pub struct RustFlow<S = KinematicSystem> {
    system: S,
    identity: BoundaryIdentity,
    kernel: SharedKernel,
}

/// The numerical kernels of a general system, built on first use and shared by
/// every thread. A kernel serves every request for at most as many epsilon orders
/// as it holds, with the results of a kernel that holds exactly as many.
#[derive(Default)]
struct SharedKernel(Mutex<BTreeMap<usize, Arc<KernelSlot>>>);

/// The kernel for one number of epsilon orders, and the lock of its construction.
#[derive(Default)]
struct KernelSlot {
    kernel: OnceLock<Arc<AlgebraicKernel>>,
    construction: Mutex<()>,
}

impl SharedKernel {
    /// A kernel with at least `orders` epsilon orders. Callers for the same number
    /// wait for one construction. It does not hold up those whom a finished kernel
    /// serves, nor the construction of another one. A number that no kernel can hold
    /// is refused, whatever kernels there are.
    fn get(
        &self,
        orders: usize,
        build: impl FnOnce() -> Result<AlgebraicKernel>,
    ) -> Result<Arc<AlgebraicKernel>> {
        fn locked<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
            mutex
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
        }
        check_orders(orders)?;
        let finished = |slots: &BTreeMap<usize, Arc<KernelSlot>>| {
            slots
                .range(orders..)
                .find_map(|(_, slot)| slot.kernel.get().cloned())
        };
        let slot = {
            let mut slots = locked(&self.0);
            if let Some(kernel) = finished(&slots) {
                return Ok(kernel);
            }
            slots.entry(orders).or_default().clone()
        };
        let _construction = locked(&slot.construction);
        // The caller before may have finished it, or another one a larger kernel.
        if let Some(kernel) = finished(&locked(&self.0)) {
            return Ok(kernel);
        }
        let kernel = Arc::new(build()?);
        let mut slots = locked(&self.0);
        let kernel = slot.kernel.get_or_init(|| kernel).clone();
        // The largest kernel serves what the smaller ones did.
        let largest = slots
            .iter()
            .filter(|(_, slot)| slot.kernel.get().is_some())
            .map(|(&held, _)| held)
            .max();
        slots.retain(|&held, slot| Some(held) >= largest || slot.kernel.get().is_none());
        Ok(kernel)
    }
}

/// Outcome of an actually attempted compatible cached source.
#[derive(Clone, Debug)]
pub enum BoundaryAttemptOutcome {
    Accepted,
    AccuracyRejected { message: String },
}

#[derive(Clone, Debug)]
pub struct BoundaryAttempt {
    pub starting_point: CachedPoint,
    /// The arbitrary-precision cost returned by the caller's policy.
    pub cost: Float,
    pub source_verified_digits: u32,
    pub outcome: BoundaryAttemptOutcome,
}

/// Result of a single-pass kernel transport of a canonical system.
///
/// The boundary carries estimated, not independently recomputed, evidence;
/// its provenance says so. Nothing is inserted into a bank: the caller decides
/// whether to keep the boundary, for example in a thread-local bank that is
/// merged later.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct KernelTransport {
    /// Coefficients, error estimates and evidence at the destination.
    pub boundary: CachedBoundary,
    /// The boundary point the transport started from.
    pub starting_point: CachedPoint,
    /// Error estimates of the transport alone, per coefficient; empty for an
    /// exact-coordinate hit. Two transports of the same boundary values
    /// should differ by no more than the sum of these estimates.
    ///
    /// They are the errors of `boundary` without the inherited boundary
    /// uncertainty: the same two bounds, the weighted Dyson bound and the
    /// componentwise one, of which the smaller is reported, propagated from
    /// zero instead of from the source's errors (plus, unless those are
    /// kernel estimates, the floor `10^-verified_digits` of the source).
    /// They therefore never exceed the errors of `boundary` and differ from
    /// them only by the propagated inherited error. Both include the rounding
    /// of the final polynomial evaluation, four rounding units of the
    /// arithmetic times the summed moduli of the terms, which exceeds the
    /// rounding of the exported coefficients (at most half a unit at 107 bits
    /// or more), so neither adds a separate term for that; both are widened
    /// by four binary64 rounding units.
    pub transport_errors: Vec<Vec<Float>>,
    /// Steps, orders, precision and the composition of the error estimate;
    /// `None` for an exact-coordinate hit.
    pub diagnostics: Option<crate::algebraic::KernelDiagnostics>,
    /// Compatible sources tried in selection order. Empty when the source was
    /// supplied by the caller.
    pub boundary_attempts: Vec<BoundaryAttempt>,
}

pub struct PhysicalResult {
    pub boundary: CachedBoundary,
    pub starting_point: CachedPoint,
    /// None for a compatible cache hit at precisely the requested coordinates.
    pub transport: Option<EpsilonSolution>,
    pub inserted_points: usize,
    /// Compatible sources tried in selection order, including an exact hit.
    pub boundary_attempts: Vec<BoundaryAttempt>,
}

macro_rules! endpoint_api {
    ($system:ty, $kind:ident) => {
        impl RustFlow<$system> {
            /// Evaluate a finite coefficientwise singular limit through a
            /// regular matching anchor. The caller explicitly admits the final
            /// chart approach; terminal limits never initialize regular transport.
            #[allow(clippy::too_many_arguments)]
            pub fn evaluate_endpoint(
                &self,
                cache: &mut RustFlowCache,
                request: &crate::singular_endpoint::EndpointRequest,
                options: &FlowOptions,
                context: &RunContext,
                policy: &dyn TransportCost,
                admission: &dyn crate::singular_endpoint::EndpointAdmission,
            ) -> Result<crate::singular_endpoint::EndpointResult> {
                evaluate_endpoint(
                    Connection::$kind(&self.system),
                    &self.identity,
                    cache,
                    request,
                    None,
                    options,
                    context,
                    policy,
                    RouteMode::Straight,
                    admission,
                )
            }

            /// Reach the regular matching anchor along an explicitly admitted
            /// prescribed route, then admit and evaluate its endpoint chart.
            #[allow(clippy::too_many_arguments)]
            pub fn evaluate_prescribed_endpoint(
                &self,
                cache: &mut RustFlowCache,
                request: &crate::singular_endpoint::EndpointRequest,
                options: &FlowOptions,
                context: &RunContext,
                policy: &dyn TransportCost,
                route_admission: &dyn HomotopyAdmission,
                endpoint_admission: &dyn crate::singular_endpoint::EndpointAdmission,
            ) -> Result<crate::singular_endpoint::EndpointResult> {
                evaluate_endpoint(
                    Connection::$kind(&self.system),
                    &self.identity,
                    cache,
                    request,
                    None,
                    options,
                    context,
                    policy,
                    RouteMode::Prescribed(route_admission),
                    endpoint_admission,
                )
            }
            /// Evaluate a finite coefficientwise singular limit through a
            /// regular matching anchor. The caller explicitly admits the final
            /// chart approach; terminal limits never initialize regular transport.
            #[allow(clippy::too_many_arguments)]
            pub fn evaluate_constrained_endpoint(
                &self,
                cache: &mut RustFlowCache,
                request: &crate::singular_endpoint::EndpointRequest,
                constraints: &crate::singular_endpoint::EndpointConstraints,
                options: &FlowOptions,
                context: &RunContext,
                policy: &dyn TransportCost,
                admission: &dyn crate::singular_endpoint::EndpointAdmission,
            ) -> Result<crate::singular_endpoint::EndpointResult> {
                evaluate_endpoint(
                    Connection::$kind(&self.system),
                    &self.identity,
                    cache,
                    request,
                    Some(constraints),
                    options,
                    context,
                    policy,
                    RouteMode::Straight,
                    admission,
                )
            }

            /// Reach the regular matching anchor along an explicitly admitted
            /// prescribed route, then admit and evaluate its endpoint chart.
            #[allow(clippy::too_many_arguments)]
            pub fn evaluate_prescribed_constrained_endpoint(
                &self,
                cache: &mut RustFlowCache,
                request: &crate::singular_endpoint::EndpointRequest,
                constraints: &crate::singular_endpoint::EndpointConstraints,
                options: &FlowOptions,
                context: &RunContext,
                policy: &dyn TransportCost,
                route_admission: &dyn HomotopyAdmission,
                endpoint_admission: &dyn crate::singular_endpoint::EndpointAdmission,
            ) -> Result<crate::singular_endpoint::EndpointResult> {
                evaluate_endpoint(
                    Connection::$kind(&self.system),
                    &self.identity,
                    cache,
                    request,
                    Some(constraints),
                    options,
                    context,
                    policy,
                    RouteMode::Prescribed(route_admission),
                    endpoint_admission,
                )
            }
        }
    };
}
endpoint_api!(KinematicSystem, Rational);
endpoint_api!(AlgebraicKinematicSystem, Algebraic);
endpoint_api!(CanonicalAlgebraicSystem, Canonical);

#[allow(clippy::too_many_arguments)]
fn evaluate_endpoint(
    system: Connection<'_>,
    identity: &BoundaryIdentity,
    cache: &mut RustFlowCache,
    request: &crate::singular_endpoint::EndpointRequest,
    constraints: Option<&crate::singular_endpoint::EndpointConstraints>,
    options: &FlowOptions,
    context: &RunContext,
    policy: &dyn TransportCost,
    mode: RouteMode<'_>,
    admission: &dyn crate::singular_endpoint::EndpointAdmission,
) -> Result<crate::singular_endpoint::EndpointResult> {
    use crate::singular_endpoint::{EndpointResult, PreparedEndpoint};
    options.validate()?;
    request.preflight(identity)?;
    if let Some(constraints) = constraints {
        constraints.preflight(identity, request.range, context)?;
    }
    request.chart.validate(identity)?;
    if mode.is_prescribed() != identity.physical_continuation().is_some() {
        return Err(Error::InvalidInput("endpoint matching route must use the identity's prescribed/ordinary transport interface".into()));
    }
    context.cancellation.check()?;
    if let Some(boundary) = cache.endpoint(
        identity,
        &request.chart,
        request.range,
        options.digits,
        constraints,
    )? {
        if !admission.admit(&boundary.matching_boundary, &request.chart)? {
            return Err(Error::InvalidInput(
                "endpoint approach was not admitted".into(),
            ));
        }
        context.cancellation.check()?;
        return Ok(EndpointResult {
            boundary,
            matching_transport: None,
            inserted_regular_points: 0,
            cache_hit: true,
            boundary_attempts: Vec::new(),
        });
    }
    let order = (i64::from(request.range.last) - i64::from(request.range.leading)) as usize;
    let source = match system.pullback(&request.chart.path, order)? {
        PulledConnection::Rational(system) => AlgebraicSystem {
            system,
            roots: Vec::new(),
            nonzero_conditions: Vec::new(),
        },
        PulledConnection::Algebraic(system) => system,
    };
    let prepared = PreparedEndpoint::new(source, identity, request, constraints, options, context)?;
    evaluate_physical_with(
        system,
        identity,
        cache,
        request.chart.matching_point()?,
        request.range,
        options,
        context,
        policy,
        mode,
        |regular| {
            if !admission.admit(&regular.boundary, &request.chart)? {
                return Err(Error::InvalidInput(
                    "endpoint approach was not admitted".into(),
                ));
            }
            let boundary = prepared.evaluate(regular.boundary, options, context)?;
            Ok((
                EndpointResult {
                    boundary: boundary.clone(),
                    matching_transport: regular.transport,
                    inserted_regular_points: regular.inserted_points,
                    cache_hit: false,
                    boundary_attempts: regular.boundary_attempts,
                },
                vec![boundary],
            ))
        },
    )
}

impl RustFlow {
    /// Regularize rational physical matrices with exact diagonal epsilon
    /// powers. The returned adapter preserves the original identity for
    /// checked boundary conversion and uses this same transport/cache engine.
    pub fn regularize_epsilon(&self, context: &RunContext) -> Result<crate::EpsilonShearedFlow> {
        let (system, shearing) = crate::EpsilonShearing::regularize(&self.system, context)?;
        let identity = self.identity.epsilon_sheared(&system, &shearing)?;
        Ok(crate::EpsilonShearedFlow {
            original_identity: self.identity.clone(),
            flow: Self {
                system,
                identity,
                kernel: SharedKernel::default(),
            },
            shearing,
        })
    }

    /// Continue through planner-generated threshold detours. The identity must
    /// be bound to exact prescriptions and the caller must admit its homotopy.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_prescribed_to(
        &self,
        cache: &mut RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
        admission: &dyn HomotopyAdmission,
    ) -> Result<PhysicalResult> {
        let target = CachedPoint::Exact(destination.clone());
        evaluate_physical(
            Connection::Rational(&self.system),
            &self.identity,
            cache,
            target,
            range,
            options,
            context,
            policy,
            RouteMode::Prescribed(admission),
        )
    }

    pub fn new(
        system: KinematicSystem,
        basis: &[Atom],
        normalization: &Atom,
        prescription: Prescription,
        branch_domain: &str,
    ) -> Result<Self> {
        Self::with_conditions(
            system,
            basis,
            normalization,
            prescription,
            branch_domain,
            &[],
        )
    }

    /// Preserve all exact assumptions used in deriving the physical system.
    pub fn with_conditions(
        system: KinematicSystem,
        basis: &[Atom],
        normalization: &Atom,
        prescription: Prescription,
        branch_domain: &str,
        conditions: &[Atom],
    ) -> Result<Self> {
        let identity = BoundaryIdentity::with_conditions(
            &system,
            basis,
            normalization,
            prescription,
            branch_domain,
            conditions,
        )?;
        Ok(Self {
            system,
            identity,
            kernel: SharedKernel::default(),
        })
    }

    /// Select a verified cached boundary and transport to this exact point.
    /// The cost policy must validate physical path/sheet compatibility. Nearby
    /// entries are starting values, never replacements for the requested point.
    /// The entire cache update is committed only after successful validation.
    pub fn evaluate_to(
        &self,
        cache: &mut RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
    ) -> Result<PhysicalResult> {
        evaluate_physical(
            Connection::Rational(&self.system),
            &self.identity,
            cache,
            CachedPoint::Exact(destination.clone()),
            range,
            options,
            context,
            policy,
            RouteMode::Straight,
        )
    }
}

impl<S> RustFlow<S> {
    /// Bind exact prescriptions into a distinct typed cache identity. A bound
    /// flow must use `evaluate_prescribed_to` with explicit homotopy admission.
    pub fn with_prescribed_continuation(
        mut self,
        continuation: PhysicalContinuation,
    ) -> Result<Self> {
        self.identity = self.identity.with_prescribed_continuation(continuation)?;
        Ok(self)
    }
    /// The exact common-basis physical connection.
    pub fn system(&self) -> &S {
        &self.system
    }
    pub fn identity(&self) -> &BoundaryIdentity {
        &self.identity
    }
}

impl RustFlow<AlgebraicKinematicSystem> {
    /// Apply the shared exact epsilon gauge after native root normalization.
    pub fn regularize_epsilon(
        &self,
        context: &RunContext,
    ) -> Result<crate::EpsilonShearedFlow<AlgebraicKinematicSystem>> {
        let (system, shearing) =
            crate::EpsilonShearing::regularize_algebraic(&self.system, context)?;
        let identity = self
            .identity
            .epsilon_sheared_algebraic(&system, &shearing)?;
        Ok(crate::EpsilonShearedFlow {
            original_identity: self.identity.clone(),
            flow: Self {
                system,
                identity,
                kernel: SharedKernel::default(),
            },
            shearing,
        })
    }

    /// Continue through planner-generated threshold detours. The identity must
    /// be bound to exact prescriptions and the caller must admit its homotopy.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_prescribed_to(
        &self,
        cache: &mut RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        germ: &RootGerm,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
        admission: &dyn HomotopyAdmission,
    ) -> Result<PhysicalResult> {
        let target = CachedPoint::Exact(destination.clone()).with_root_germ(germ.clone())?;
        evaluate_physical(
            Connection::Algebraic(&self.system),
            &self.identity,
            cache,
            target,
            range,
            options,
            context,
            policy,
            RouteMode::Prescribed(admission),
        )
    }

    pub fn new_algebraic(
        system: AlgebraicKinematicSystem,
        basis: &[Atom],
        normalization: &Atom,
        prescription: Prescription,
        branch_domain: &str,
    ) -> Result<Self> {
        Self::with_algebraic_conditions(
            system,
            basis,
            normalization,
            prescription,
            branch_domain,
            &[],
        )
    }
    pub fn with_algebraic_conditions(
        system: AlgebraicKinematicSystem,
        basis: &[Atom],
        normalization: &Atom,
        prescription: Prescription,
        branch_domain: &str,
        conditions: &[Atom],
    ) -> Result<Self> {
        if system.roots.is_empty() {
            return Err(Error::InvalidInput(
                "use the rational RustFlow constructor for a system without registered roots"
                    .into(),
            ));
        }
        let identity = BoundaryIdentity::with_algebraic_conditions(
            &system,
            basis,
            normalization,
            prescription,
            branch_domain,
            conditions,
        )?;
        Ok(Self {
            system,
            identity,
            kernel: SharedKernel::default(),
        })
    }
    /// Transport along a regular affine path with exact rational-complex coordinates.
    /// Every radicand must remain nonzero; the requested local root germ is explicit. The caller's
    /// admissibility policy additionally controls integral/logarithmic monodromy.
    #[allow(clippy::too_many_arguments)] // Ordinary physical inputs plus the required destination root germ.
    pub fn evaluate_to(
        &self,
        cache: &mut RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        germ: &RootGerm,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
    ) -> Result<PhysicalResult> {
        evaluate_physical(
            Connection::Algebraic(&self.system),
            &self.identity,
            cache,
            CachedPoint::Exact(destination.clone()).with_root_germ(germ.clone())?,
            range,
            options,
            context,
            policy,
            RouteMode::Straight,
        )
    }
}

impl RustFlow<CanonicalAlgebraicSystem> {
    /// Continue through planner-generated threshold detours. The identity must
    /// be bound to exact prescriptions and the caller must admit its homotopy.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_prescribed_to(
        &self,
        cache: &mut RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        germ: Option<&RootGerm>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
        admission: &dyn HomotopyAdmission,
    ) -> Result<PhysicalResult> {
        let target = match (self.system.roots().is_empty(), germ) {
            (true, None) => CachedPoint::Exact(destination.clone()),
            (false, Some(germ)) => {
                CachedPoint::Exact(destination.clone()).with_root_germ(germ.clone())?
            }
            _ => {
                return Err(Error::InvalidInput(
                    "canonical root germ must be supplied exactly when roots are registered".into(),
                ));
            }
        };
        evaluate_physical(
            Connection::Canonical(&self.system),
            &self.identity,
            cache,
            target,
            range,
            options,
            context,
            policy,
            RouteMode::Prescribed(admission),
        )
    }

    pub fn new_canonical(
        system: CanonicalAlgebraicSystem,
        basis: &[Atom],
        normalization: &Atom,
        prescription: Prescription,
        branch_domain: &str,
    ) -> Result<Self> {
        Self::with_canonical_conditions(
            system,
            basis,
            normalization,
            prescription,
            branch_domain,
            &[],
        )
    }
    /// Keep the canonical form separate until a physical path is selected.
    pub fn with_canonical_conditions(
        system: CanonicalAlgebraicSystem,
        basis: &[Atom],
        normalization: &Atom,
        prescription: Prescription,
        branch_domain: &str,
        conditions: &[Atom],
    ) -> Result<Self> {
        let identity = BoundaryIdentity::with_canonical_conditions(
            &system,
            basis,
            normalization,
            prescription,
            branch_domain,
            conditions,
        )?;
        Ok(Self {
            system,
            identity,
            kernel: SharedKernel::default(),
        })
    }
    /// Use an explicit germ when roots are registered, and None otherwise.
    /// The same regular affine path and caller monodromy contract as the dense
    /// algebraic interface applies; no dense physical matrix is assembled.
    #[allow(clippy::too_many_arguments)] // Physical transport inputs plus explicit optional root germ.
    pub fn evaluate_to(
        &self,
        cache: &mut RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        germ: Option<&RootGerm>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
    ) -> Result<PhysicalResult> {
        let point = CachedPoint::Exact(destination.clone());
        let point = match (self.system.roots().is_empty(), germ) {
            (true, None) => point,
            (false, Some(germ)) => point.with_root_germ(germ.clone())?,
            _ => {
                return Err(Error::InvalidInput(
                    "canonical root germ must be supplied exactly when roots are registered".into(),
                ));
            }
        };
        evaluate_physical(
            Connection::Canonical(&self.system),
            &self.identity,
            cache,
            point,
            range,
            options,
            context,
            policy,
            RouteMode::Straight,
        )
    }

    fn kernel_target(
        &self,
        destination: &BTreeMap<Symbol, Atom>,
        germ: Option<&RootGerm>,
    ) -> Result<CachedPoint> {
        let point = CachedPoint::Exact(destination.clone());
        let roots = self.system.roots();
        let point = match (roots.is_empty(), germ) {
            (true, None) => point,
            (false, Some(germ))
                if germ.sheets.len() == roots.len()
                    && roots
                        .iter()
                        .all(|root| germ.sheets.contains_key(&root.symbol)) =>
            {
                point.with_root_germ(germ.clone())?
            }
            (false, Some(_)) => {
                return Err(Error::InvalidInput(
                    "canonical root germ must name exactly the registered roots".into(),
                ));
            }
            _ => {
                return Err(Error::InvalidInput(
                    "canonical root germ must be supplied exactly when roots are registered".into(),
                ));
            }
        };
        Ok(point)
    }

    /// Transport one supplied boundary to `destination` in a single numerical
    /// pass of the [path-independent kernel](crate::algebraic::CanonicalKernel).
    ///
    /// No exact path algebra and no second precision/order profile is
    /// performed, and no bank is read or written: the call needs only shared
    /// references, so any number of threads can use one flow at once. The
    /// returned evidence is an estimate from the differential defect, the
    /// Taylor tail and the rounding of that one pass, propagated together
    /// with the uncertainty of `source` by the weighted Dyson bound that the
    /// checked interface uses for inherited errors or, where it is smaller, a
    /// componentwise bound. `options.digits` must be reached by that
    /// estimate, otherwise [`Error::Accuracy`] is returned.
    /// The straight segment must be real and free of singular points.
    ///
    /// `source` need not come from a bank and is checked as a bank would
    /// check it: the coefficients of the requested orders must be stored at
    /// its declared working precision ([`Error::InvalidInput`] otherwise) and
    /// their errors must lie within its claimed digits ([`Error::Accuracy`]
    /// otherwise), whether a kernel runs or the destination is the source's
    /// own point.
    ///
    /// Use [`Self::evaluate_to`] when an independently recomputed result is
    /// required, for example to grow a bank that later transports start from.
    pub fn transport_from(
        &self,
        source: &CachedBoundary,
        destination: &BTreeMap<Symbol, Atom>,
        germ: Option<&RootGerm>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelTransport> {
        transport_with_kernel(
            &self.identity,
            source,
            range,
            options,
            context,
            "canonical",
            || self.kernel_target(destination, germ),
            destination,
            crate::algebraic::KERNEL_PROVENANCE,
            |request, _| self.system.kernel()?.transport(request, options, context),
        )
    }

    /// Select the cheapest compatible boundary of a shared bank and transport
    /// it with [`Self::transport_from`].
    ///
    /// Selection, exact path admission and the fallback to the next source
    /// after an accuracy failure follow [`Self::evaluate_to`]. The bank is only
    /// read. The result is returned to the caller and not inserted.
    #[allow(clippy::too_many_arguments)] // Mirrors evaluate_to with a shared bank.
    pub fn evaluate_single_pass(
        &self,
        cache: &RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        germ: Option<&RootGerm>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
    ) -> Result<KernelTransport> {
        options.validate()?;
        if self.identity.physical_continuation().is_some() {
            return Err(Error::Unsupported(
                "the canonical kernel follows regular straight paths; prescribed identities require evaluate_prescribed_to".into(),
            ));
        }
        let target = self.kernel_target(destination, germ)?;
        single_pass_with_kernel(
            Connection::Canonical(&self.system),
            &self.identity,
            cache,
            &target,
            range,
            options,
            context,
            policy,
            |source| self.transport_from(source, destination, germ, range, options, context),
        )
    }
}

/// One supplied boundary through a numerical kernel: the checks of the source
/// and of the path, the kernel's run and the evidence of its result. `kind` names
/// the kernel in messages; `target` is built from the destination after the
/// checks that come before it.
#[allow(clippy::too_many_arguments)] // The public transport inputs and the kernel.
fn transport_with_kernel(
    identity: &BoundaryIdentity,
    source: &CachedBoundary,
    range: EpsilonRange,
    options: &FlowOptions,
    context: &RunContext,
    kind: &str,
    target: impl FnOnce() -> Result<CachedPoint>,
    destination: &BTreeMap<Symbol, Atom>,
    provenance: &str,
    run: impl FnOnce(&KernelRequest<'_>, usize) -> Result<KernelSolution>,
) -> Result<KernelTransport> {
    options.validate()?;
    context.cancellation.check()?;
    if identity.physical_continuation().is_some() {
        return Err(Error::Unsupported(format!(
            "the {kind} kernel follows regular straight paths; prescribed identities require evaluate_prescribed_to"
        )));
    }
    if source.identity.key() != identity.key() {
        return Err(Error::InvalidInput(
            "boundary belongs to a different system or basis identity".into(),
        ));
    }
    // The fields of a boundary are public and the source need not come
    // from a bank, so its accuracy record, its dimensions and every
    // coefficient that either path reads (stored at the declared working
    // precision, error within the claimed digits) are checked here, as
    // CachedBoundary::validate would check them. The exact domain test of
    // the point is not repeated when a kernel runs: for an identity with
    // the system's own conditions the kernel rejects a start or
    // destination on any singular surface of the connection, and caller
    // conditions are tested along the path below. An exact-coordinate
    // hit runs no kernel, so there the domain test of the point is run
    // before the source is returned.
    source.point.validate()?;
    source.validate_dimensions()?;
    let count = range.count()?;
    if !source.range.covers(range) {
        return Err(Error::InvalidInput(
            "boundary epsilon range does not cover the requested leading power and order".into(),
        ));
    }
    if source.accuracy.verified_digits() < options.digits {
        return Err(Error::Accuracy(
            "boundary accuracy is below the requested digits".into(),
        ));
    }
    source.validate_coefficients(count)?;
    let target = target()?;
    if source.point.root_germ() == target.root_germ() && source.point.same_coordinates(&target)? {
        identity.validate_point(&target)?;
        let mut boundary = source.clone();
        boundary.range = range;
        boundary.coefficients.truncate(count);
        boundary.accuracy = source.accuracy.reindexed(
            source.accuracy.comparison_errors()[..count].to_vec(),
            "compatible exact-coordinate cache hit",
        )?;
        return Ok(KernelTransport {
            boundary,
            starting_point: source.point.clone(),
            transport_errors: Vec::new(),
            diagnostics: None,
            boundary_attempts: Vec::new(),
        });
    }
    if !identity.conditions_are_system_domain() {
        // Conditions supplied in addition to the system's own are not
        // known to the kernel: test them, with both end points, along
        // the whole straight path.
        let p = Precision::decimal(options.digits + options.guard_digits)?;
        let _stage = stage(Stage::PathAdmission);
        if !identity.conditions_admit_straight_path_with_context(
            &source.point,
            &target,
            p,
            options.digits,
            context,
        )? {
            return Err(Error::Unsupported(
                "straight path leaves the domain of the identity's nonzero conditions".into(),
            ));
        }
    }
    let start = source.point.restart_coordinates()?;
    let solution = run(
        &KernelRequest::new(
            &start,
            destination,
            source.point.root_germ(),
            &source.coefficients[..count],
            &source.accuracy.comparison_errors()[..count],
            source.accuracy.verified_digits(),
        )
        // The kernel's own per-coefficient estimates need no uniform
        // floor; every other kind of evidence keeps it.
        .with_complete_errors(source.accuracy.is_kernel_estimate()),
        count,
    )?;
    if solution.germ.as_ref() != target.root_germ() {
        return Err(Error::InvalidInput("straight continuation reaches a different root germ than requested; the route is not admitted to that destination sheet".into()));
    }
    let _stage = stage(Stage::CacheAdmission);
    // A chain of kernel transports records its length and the provenance
    // of the evidence it started from, not every intermediate provenance.
    let (hops, origin) = source.accuracy.next_kernel_hop();
    let provenance = format!(
        "{provenance} (kernel hop {hops} from the origin); error estimated from differential defect, Taylor tail and rounding, including propagated cached input uncertainty; origin: {origin}",
    );
    let boundary = CachedBoundary {
        identity: identity.clone(),
        point: target,
        kind: PointKind::Physical,
        range,
        coefficients: solution.coefficients,
        accuracy: BoundaryAccuracy::kernel_estimate(
            solution.verified_digits,
            solution.working_bits,
            source.accuracy.verified_digits(),
            solution.errors,
            provenance,
            hops,
            origin,
        )?,
    };
    if identity.conditions_are_system_domain() {
        // The kernel has tested the destination exactly against every
        // singular polynomial of the system and matched its root germ.
        boundary.point.validate()?;
        boundary.validate_evidence()?;
    } else {
        boundary.validate()?;
    }
    Ok(KernelTransport {
        boundary,
        starting_point: source.point.clone(),
        transport_errors: solution.transport_errors,
        diagnostics: Some(solution.diagnostics),
        boundary_attempts: Vec::new(),
    })
}

/// Select the cheapest compatible boundary of a shared bank and hand it to
/// `transport`, with the admission and the accuracy fallback of the checked
/// interface.
#[allow(clippy::too_many_arguments)] // The public selection inputs and the kernel.
fn single_pass_with_kernel(
    system: Connection<'_>,
    identity: &BoundaryIdentity,
    cache: &RustFlowCache,
    target: &CachedPoint,
    range: EpsilonRange,
    options: &FlowOptions,
    context: &RunContext,
    policy: &dyn TransportCost,
    transport: impl Fn(&CachedBoundary) -> Result<KernelTransport>,
) -> Result<KernelTransport> {
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let query = BoundaryQuery::new(identity, target, range, options.digits)?;
    let guarded_policy = GuardedCost {
        identity,
        policy,
        digits: options.digits,
        context,
        mode: RouteMode::Straight,
        system,
        range,
        planned: RefCell::new(BTreeMap::new()),
    };
    let mut excluded = std::collections::BTreeSet::new();
    let mut attempts = Vec::new();
    let mut last_accuracy = None;
    // Skipped sources are not attempts and do not use up the budget.
    while attempts.len() < options.max_boundary_attempts {
        context.cancellation.check()?;
        let selection = stage(Stage::SourceSelection);
        let selected = cache.best_excluding_with_germ_policy(
            &query,
            &guarded_policy,
            p,
            &excluded,
            !identity.roots().is_empty(),
        )?;
        drop(selection);
        let Some((index, matched)) = selected else {
            return Err(if let Some(message) = last_accuracy {
                Error::Accuracy(format!(
                    "none of {} compatible cached boundaries reached the target accuracy; last attempt: {message}",
                    attempts.len()
                ))
            } else {
                Error::IncompleteReduction("no compatible cached physical boundary with the requested epsilon range, verified accuracy and regular reduction domain".into())
            });
        };
        excluded.insert(index);
        // The kernel starts from real coordinates only; a source with
        // complex coordinates is skipped, not attempted.
        if !kernel_can_start_from(&matched.boundary.point)? {
            continue;
        }
        let mut diagnostic = BoundaryAttempt {
            starting_point: matched.boundary.point.clone(),
            cost: matched.cost,
            source_verified_digits: matched.boundary.accuracy.verified_digits(),
            outcome: BoundaryAttemptOutcome::Accepted,
        };
        match transport(matched.boundary) {
            Ok(mut result) => {
                attempts.push(diagnostic);
                result.boundary_attempts = attempts;
                return Ok(result);
            }
            Err(error @ (Error::Accuracy(_) | Error::InsufficientPrecision { .. })) => {
                let message = match error {
                    Error::Accuracy(message) => message,
                    error => error.to_string(),
                };
                diagnostic.outcome = BoundaryAttemptOutcome::AccuracyRejected {
                    message: message.clone(),
                };
                attempts.push(diagnostic);
                last_accuracy = Some(message);
            }
            Err(error) => return Err(error),
        }
    }
    Err(Error::Limit(format!(
        "physical boundary attempt budget {} exhausted after accuracy failures; last attempt: {}",
        options.max_boundary_attempts,
        last_accuracy.unwrap_or_default()
    )))
}

/// The target of a kernel transport of a system with registered roots, which
/// names the sheet of every root.
fn rooted_target(
    identity: &BoundaryIdentity,
    destination: &BTreeMap<Symbol, Atom>,
    germ: &RootGerm,
) -> Result<CachedPoint> {
    let roots = identity.roots();
    if germ.sheets.len() != roots.len()
        || !roots
            .iter()
            .all(|root| germ.sheets.contains_key(&root.symbol))
    {
        return Err(Error::InvalidInput(
            "algebraic root germ must name exactly the registered roots".into(),
        ));
    }
    CachedPoint::Exact(destination.clone()).with_root_germ(germ.clone())
}

impl RustFlow<AlgebraicKinematicSystem> {
    /// The numerical [kernel](AlgebraicKernel) of this system for at least
    /// `orders` epsilon orders, built once on up to `workers` threads (more than
    /// one requires a Symbolica licence) and shared by all later calls for as many
    /// orders or fewer; their results do not depend on how many it holds. The
    /// transports build it themselves, on one thread, when it is missing. A
    /// construction holds up only the calls that need its kernel. Other numbers of
    /// orders than 1 to 1024 are refused with [`Error::Limit`].
    pub fn kernel(
        &self,
        orders: usize,
        workers: usize,
        context: &RunContext,
    ) -> Result<Arc<AlgebraicKernel>> {
        self.kernel.get(orders, || {
            AlgebraicKernel::new(&self.system, orders, workers, context)
        })
    }

    /// Transport one supplied boundary to `destination` in a single numerical
    /// pass of the [algebraic kernel](AlgebraicKernel).
    ///
    /// The system need not be in canonical form. The contract is that of
    /// `transport_from` of a canonical flow: no second precision/order
    /// profile is performed, no bank is read or written, the straight segment
    /// must be real and free of singular points, and the returned evidence is
    /// the estimate of that one pass, including the uncertainty of `source`.
    /// `options.digits` must be reached by that estimate, otherwise
    /// [`Error::Accuracy`] is returned.
    ///
    /// The exact path-independent data are extracted on the first call (see
    /// [`Self::kernel`]); later calls restrict them exactly to their segment.
    pub fn transport_from(
        &self,
        source: &CachedBoundary,
        destination: &BTreeMap<Symbol, Atom>,
        germ: &RootGerm,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelTransport> {
        transport_with_kernel(
            &self.identity,
            source,
            range,
            options,
            context,
            "algebraic",
            || rooted_target(&self.identity, destination, germ),
            destination,
            crate::algebraic::ALGEBRAIC_KERNEL_PROVENANCE,
            |request, count| {
                self.kernel(count, 1, context)?
                    .transport(request, options, context)
            },
        )
    }

    /// Select the cheapest compatible boundary of a shared bank and transport
    /// it with [`Self::transport_from`], as `evaluate_single_pass` of a
    /// canonical flow does. The bank is only read.
    #[allow(clippy::too_many_arguments)] // Mirrors evaluate_to with a shared bank.
    pub fn evaluate_single_pass(
        &self,
        cache: &RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        germ: &RootGerm,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
    ) -> Result<KernelTransport> {
        options.validate()?;
        if self.identity.physical_continuation().is_some() {
            return Err(Error::Unsupported(
                "the algebraic kernel follows regular straight paths; prescribed identities require evaluate_prescribed_to".into(),
            ));
        }
        let target = rooted_target(&self.identity, destination, germ)?;
        single_pass_with_kernel(
            Connection::Algebraic(&self.system),
            &self.identity,
            cache,
            &target,
            range,
            options,
            context,
            policy,
            |source| self.transport_from(source, destination, germ, range, options, context),
        )
    }
}

impl RustFlow {
    /// The numerical [kernel](AlgebraicKernel) of this system, as
    /// [`RustFlow::<AlgebraicKinematicSystem>::kernel`] of an algebraic one.
    pub fn kernel(
        &self,
        orders: usize,
        workers: usize,
        context: &RunContext,
    ) -> Result<Arc<AlgebraicKernel>> {
        self.kernel.get(orders, || {
            AlgebraicKernel::new(
                &AlgebraicKinematicSystem {
                    epsilon: self.system.epsilon,
                    derivatives: self.system.derivatives.clone(),
                    roots: Vec::new(),
                },
                orders,
                workers,
                context,
            )
        })
    }

    /// Transport one supplied boundary to `destination` in a single numerical
    /// pass of the [algebraic kernel](AlgebraicKernel), as
    /// [`RustFlow::<AlgebraicKinematicSystem>::transport_from`] does for a
    /// system with registered roots.
    pub fn transport_from(
        &self,
        source: &CachedBoundary,
        destination: &BTreeMap<Symbol, Atom>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelTransport> {
        transport_with_kernel(
            &self.identity,
            source,
            range,
            options,
            context,
            "algebraic",
            || Ok(CachedPoint::Exact(destination.clone())),
            destination,
            crate::algebraic::ALGEBRAIC_KERNEL_PROVENANCE,
            |request, count| {
                self.kernel(count, 1, context)?
                    .transport(request, options, context)
            },
        )
    }

    /// Select the cheapest compatible boundary of a shared bank and transport
    /// it with [`Self::transport_from`]. The bank is only read.
    #[allow(clippy::too_many_arguments)] // Mirrors evaluate_to with a shared bank.
    pub fn evaluate_single_pass(
        &self,
        cache: &RustFlowCache,
        destination: &BTreeMap<Symbol, Atom>,
        range: EpsilonRange,
        options: &FlowOptions,
        context: &RunContext,
        policy: &dyn TransportCost,
    ) -> Result<KernelTransport> {
        options.validate()?;
        if self.identity.physical_continuation().is_some() {
            return Err(Error::Unsupported(
                "the algebraic kernel follows regular straight paths; prescribed identities require evaluate_prescribed_to".into(),
            ));
        }
        let target = CachedPoint::Exact(destination.clone());
        single_pass_with_kernel(
            Connection::Rational(&self.system),
            &self.identity,
            cache,
            &target,
            range,
            options,
            context,
            policy,
            |source| self.transport_from(source, destination, range, options, context),
        )
    }
}

/// Whether every restart coordinate of `point` is a real rational number, as
/// the canonical kernel requires of its straight segments. Numerical points
/// qualify through the exact values of their rounded real coordinates.
fn kernel_can_start_from(point: &CachedPoint) -> Result<bool> {
    Ok(point.restart_coordinates()?.values().all(|value| {
        let value = value.together().cancel();
        matches!(value.as_view(), AtomView::Num(n)
            if matches!(n.get_coeff_view().to_owned(),
                symbolica::coefficient::Coefficient::Complex(c) if c.im.is_zero()))
    }))
}

#[derive(Clone, Copy)]
enum Connection<'a> {
    Rational(&'a KinematicSystem),
    Algebraic(&'a AlgebraicKinematicSystem),
    Canonical(&'a CanonicalAlgebraicSystem),
}
impl Connection<'_> {
    fn pullback(&self, path: &KinematicPath, order: usize) -> Result<PulledConnection> {
        // The algebraic pullbacks enter `Stage::Pullback` themselves.
        Ok(match self {
            Self::Rational(system) => {
                let _stage = stage(Stage::Pullback);
                PulledConnection::Rational(EpsilonSystem::from_differential_system(
                    &system.pullback(path)?,
                    system.epsilon,
                    order,
                )?)
            }
            Self::Algebraic(system) => PulledConnection::Algebraic(system.pullback(path, order)?),
            Self::Canonical(system) => PulledConnection::Algebraic(system.pullback(path, order)?),
        })
    }
}
enum PulledConnection {
    Rational(EpsilonSystem),
    Algebraic(AlgebraicSystem),
}
impl PulledConnection {
    fn prepare(self, context: &RunContext) -> Result<PreparedConnection> {
        // A rational connection needs no preparation; the algebraic one
        // enters `Stage::ExactPreparation` itself.
        context.cancellation.check()?;
        Ok(match self {
            Self::Rational(system) => PreparedConnection::Rational(system),
            Self::Algebraic(system) => {
                PreparedConnection::Algebraic(Box::new(system.prepare_with_context(context)?))
            }
        })
    }
}
enum PreparedConnection {
    Rational(EpsilonSystem),
    Algebraic(Box<PreparedAlgebraicSystem>),
}
struct RefinedTransport {
    solution: EpsilonSolution,
    checkpoint_germs: BTreeMap<usize, RootGerm>,
    compiled: Option<CompiledConnection>,
}
impl PreparedConnection {
    fn compile(&self, p: Precision, context: &RunContext) -> Result<CompiledConnection> {
        // Both compilers enter `Stage::Compilation` themselves.
        context.cancellation.check()?;
        let compiled = match self {
            Self::Rational(system) => {
                CompiledConnection::Rational(system.compile(p, &Default::default())?)
            }
            Self::Algebraic(system) => {
                CompiledConnection::Algebraic(system.compile_with_context(p, context)?)
            }
        };
        context.cancellation.check()?;
        Ok(compiled)
    }
    fn transport(
        &self,
        source: &CachedBoundary,
        target: &CachedPoint,
        range: EpsilonRange,
        waypoints: &[Atom],
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<RefinedTransport> {
        match self {
            Self::Rational(system) => Ok(RefinedTransport {
                solution: transport_epsilon(
                    system,
                    |p| source.as_epsilon_boundary(&Atom::new(), range, p),
                    waypoints,
                    options,
                    context,
                    true,
                )?,
                checkpoint_germs: BTreeMap::new(),
                compiled: None,
            }),
            Self::Algebraic(system) => transport_algebraic_checked(
                system, source, target, range, waypoints, options, context,
            ),
        }
    }
}
enum CompiledConnection {
    Rational(crate::diffexp::CompiledEpsilonSystem),
    Algebraic(CompiledAlgebraicSystem),
}
impl CompiledConnection {
    fn poles(&self) -> &[crate::ComplexFloat] {
        match self {
            Self::Rational(c) => c.poles(),
            Self::Algebraic(c) => c.singularities(),
        }
    }
    fn singularity_polynomials(&self) -> &[Atom] {
        match self {
            Self::Rational(c) => c.singularity_polynomials(),
            Self::Algebraic(c) => c.singularity_polynomials(),
        }
    }
    fn epsilon_product_limit(&self) -> Option<usize> {
        match self {
            Self::Rational(c) => c.epsilon_product_limit(),
            Self::Algebraic(c) => c.epsilon_product_limit(),
        }
    }
    fn error_norm_integral_weighted(
        &self,
        start: &crate::ComplexFloat,
        end: &crate::ComplexFloat,
        weights: &[Float],
    ) -> Result<Float> {
        match self {
            Self::Rational(c) => c.error_norm_integral_weighted(start, end, weights),
            Self::Algebraic(c) => c.error_norm_integral_weighted(start, end, weights),
        }
    }
}

#[allow(clippy::too_many_arguments)] // Shared orchestration for both exact connection kinds.
fn evaluate_physical(
    system: Connection<'_>,
    identity: &BoundaryIdentity,
    cache: &mut RustFlowCache,
    target: CachedPoint,
    range: EpsilonRange,
    options: &FlowOptions,
    context: &RunContext,
    policy: &dyn TransportCost,
    mode: RouteMode<'_>,
) -> Result<PhysicalResult> {
    evaluate_physical_with(
        system,
        identity,
        cache,
        target,
        range,
        options,
        context,
        policy,
        mode,
        |result| Ok((result, Vec::new())),
    )
}

#[allow(clippy::too_many_arguments)]
fn evaluate_physical_with<T>(
    system: Connection<'_>,
    identity: &BoundaryIdentity,
    cache: &mut RustFlowCache,
    target: CachedPoint,
    range: EpsilonRange,
    options: &FlowOptions,
    context: &RunContext,
    policy: &dyn TransportCost,
    mode: RouteMode<'_>,
    mut complete: impl FnMut(
        PhysicalResult,
    ) -> Result<(T, Vec<crate::singular_endpoint::EndpointBoundary>)>,
) -> Result<T> {
    options.validate()?;
    if mode.is_prescribed() != identity.physical_continuation().is_some() {
        return Err(Error::InvalidInput("prescribed identities require evaluate_prescribed_to with explicit homotopy admission; ordinary identities require evaluate_to".into()));
    }
    context.cancellation.check()?;
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let query = BoundaryQuery::new(identity, &target, range, options.digits)?;
    // Reduction domains are enforced independently of the caller's sheet
    // policy. Reject unsafe sources before ranking, so another valid source
    // can be selected rather than failing after a nearest-source choice.
    let guarded_policy = GuardedCost {
        identity,
        policy,
        digits: options.digits,
        context,
        mode,
        system,
        range,
        planned: RefCell::new(BTreeMap::new()),
    };
    let mut excluded = std::collections::BTreeSet::new();
    let mut attempts = Vec::new();
    let mut last_accuracy = None;
    for _ in 0..options.max_boundary_attempts {
        context.cancellation.check()?;
        let selection = stage(Stage::SourceSelection);
        let selected = cache.best_excluding_with_germ_policy(
            &query,
            &guarded_policy,
            p,
            &excluded,
            mode.is_prescribed() || !identity.roots().is_empty(),
        )?;
        drop(selection);
        let Some((index, matched)) = selected else {
            return Err(if let Some(message) = last_accuracy {
                Error::Accuracy(format!(
                    "none of {} compatible cached boundaries reached the target accuracy; last attempt: {message}",
                    attempts.len()
                ))
            } else {
                Error::IncompleteReduction("no compatible cached physical boundary with the requested epsilon range, verified accuracy and regular reduction domain".into())
            });
        };
        let source = matched.boundary.clone();
        let mut diagnostic = BoundaryAttempt {
            starting_point: source.point.clone(),
            cost: matched.cost,
            source_verified_digits: source.accuracy.verified_digits(),
            outcome: BoundaryAttemptOutcome::Accepted,
        };
        excluded.insert(index);
        context.cancellation.check()?;
        match evaluate_from_source(
            system,
            identity,
            target.clone(),
            source,
            range,
            options,
            context,
            guarded_policy
                .planned
                .borrow()
                .get(&diagnostic.starting_point.key()?)
                .cloned(),
        )
        .and_then(|(mut result, pending)| {
            result.boundary_attempts = attempts.clone();
            result.boundary_attempts.push(diagnostic.clone());
            let (output, endpoints) = complete(result)?;
            context.cancellation.check()?;
            let _stage = stage(Stage::CacheAdmission);
            cache.insert_batch(pending, endpoints)?;
            Ok(output)
        }) {
            Ok(result) => return Ok(result),
            Err(error @ (Error::Accuracy(_) | Error::InsufficientPrecision { .. })) => {
                // A different cached boundary can avoid the conditioning that
                // exhausted this route's bounded precision retries. Preserve
                // the attempt cap and never commit its failed trajectory.
                let message = match error {
                    Error::Accuracy(message) => message,
                    error => error.to_string(),
                };
                diagnostic.outcome = BoundaryAttemptOutcome::AccuracyRejected {
                    message: message.clone(),
                };
                attempts.push(diagnostic);
                last_accuracy = Some(message);
            }
            Err(error) => return Err(error),
        }
    }
    Err(Error::Limit(format!(
        "physical boundary attempt budget {} exhausted after accuracy failures; last attempt: {}",
        options.max_boundary_attempts,
        last_accuracy.unwrap_or_default()
    )))
}

#[allow(clippy::too_many_arguments)] // One already selected source and the shared physical transport inputs.
fn evaluate_from_source(
    system: Connection<'_>,
    identity: &BoundaryIdentity,
    target: CachedPoint,
    source: CachedBoundary,
    range: EpsilonRange,
    options: &FlowOptions,
    context: &RunContext,
    supplied_route: Option<Rc<PreparedRoute>>,
) -> Result<(PhysicalResult, Vec<CachedBoundary>)> {
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let destination = target.restart_coordinates()?;
    let coordinates = source.point.rounded_coordinates_as_exact()?;
    let count = (i64::from(range.last) - i64::from(range.leading) + 1) as usize;
    if source.point.root_germ() == target.root_germ() && source.point.same_coordinates(&target)? {
        let mut boundary = source.clone();
        boundary.range = range;
        boundary.coefficients.truncate(count);
        boundary.accuracy = source.accuracy.reindexed(
            source.accuracy.comparison_errors()[..count].to_vec(),
            "compatible exact-coordinate cache hit",
        )?;
        return Ok((
            PhysicalResult {
                boundary,
                starting_point: source.point,
                transport: None,
                inserted_points: 0,
                boundary_attempts: Vec::new(),
            },
            Vec::new(),
        ));
    }
    let route = if let Some(route) = supplied_route {
        route
    } else {
        let path = KinematicPath::straight_line(
            identity.path_parameter("physical_path_parameter")?,
            &coordinates,
            &destination,
        )?;
        let admission = stage(Stage::PathAdmission);
        let admitted = identity.conditions_admit_straight_path_with_context(
            &source.point,
            &target,
            p,
            options.digits,
            context,
        )?;
        drop(admission);
        if !admitted {
            return Err(Error::Unsupported(
                "selected physical path leaves the reduction domain".into(),
            ));
        }
        let system = system.pullback(&path, count - 1)?.prepare(context)?;
        let prepared = system.compile(p, context)?;
        if prepared.poles().iter().any(|pole| {
            pole.re >= p.real(0)
                && pole.re <= p.real(1)
                && p.norm(&crate::ComplexFloat::new(p.real(0), pole.im.clone()))
                    <= p.tolerance(options.digits + 8)
        }) {
            return Err(Error::Unsupported("selected physical straight path meets a singularity; use explicit prescribed physical transport".into()));
        }
        Rc::new(PreparedRoute {
            physical: PhysicalRoute {
                path,
                waypoints: vec![Atom::one()],
                crossings: Vec::new(),
            },
            system,
        })
    };
    let path = &route.physical.path;
    let system = &route.system;
    let RefinedTransport {
        mut solution,
        checkpoint_germs,
        compiled,
    } = system.transport(
        &source,
        &target,
        range,
        &route.physical.waypoints,
        options,
        context,
    )?;
    let p = Precision {
        bits: solution.diagnostics.working_bits,
    };
    let prepared = match compiled {
        Some(compiled) => compiled,
        None => system.compile(p, context)?,
    };
    context.cancellation.check()?;
    // Retry only supplied-error admission; both proofs borrow this one centrally
    // refined trajectory, and commit their error/checkpoint candidate atomically.
    {
        let _stage = stage(Stage::UncertaintyAdmission);
        uncertainty::admit(&prepared, &source, &mut solution, options, context)?;
    }
    let _admission = stage(Stage::CacheAdmission);
    let evidence_cap = source
        .accuracy
        .verified_digits()
        .min((options.digits + options.guard_digits).saturating_sub(10))
        .min(
            solution
                .diagnostics
                .conditioning_digits
                .unwrap_or(options.digits),
        );
    solution.verified_digits = Some(strongest_evidence(
        p,
        &solution.coefficients,
        &solution.comparison_errors,
        options.digits,
        evidence_cap,
    ));
    let propagation_provenance = if solution.diagnostics.fundamental_boundary_charts > 0 {
        "; signed fundamental matrices with outward whole-chart inverse, differential-defect and rounding-jump bounds"
    } else {
        ""
    };
    let boundary = CachedBoundary {
        identity: identity.clone(),
        point: target,
        kind: PointKind::Physical,
        range,
        coefficients: solution.coefficients.clone(),
        accuracy: BoundaryAccuracy::from_solution(
            &solution,
            source.accuracy.verified_digits(),
            &format!(
                "independently refined physical transport including propagated cached input uncertainty{propagation_provenance}; source: {}",
                source.accuracy.provenance(),
            ),
        )?,
    };
    boundary.validate()?;
    let mut pending = RustFlowCache::trajectory_boundaries_with_germs(
        identity,
        path,
        &solution,
        |index| Ok(checkpoint_germs.get(&index).cloned()),
        |index, segment| {
            if segment.end.im != p.real(0) {
                return Ok(None);
            }
            let Some(checkpoint) = solution.checkpoints.iter().find(|c| c.segment == index) else {
                return Ok(None);
            };
            let checked = strongest_evidence(
                p,
                &checkpoint.coefficients,
                &checkpoint.comparison_errors,
                options.digits,
                evidence_cap,
            );
            let accuracy = BoundaryAccuracy::supplied(
                checked,
                p.bits,
                checkpoint.comparison_errors.clone(),
                &format!(
                    "independent precision/order check at trajectory endpoint, with propagated cached input uncertainty{propagation_provenance}; source: {}",
                    source.accuracy.provenance(),
                ),
            )?;
            Ok(Some((PointKind::Physical, accuracy)))
        },
    )?;
    let inserted = pending.len() + 1;
    pending.push(boundary.clone());
    Ok((
        PhysicalResult {
            boundary,
            starting_point: source.point,
            transport: Some(solution),
            inserted_points: inserted,
            boundary_attempts: Vec::new(),
        },
        pending,
    ))
}

pub(crate) fn errors_meet(
    p: Precision,
    values: &[Vec<crate::ComplexFloat>],
    errors: &[Vec<Float>],
    digits: u32,
) -> bool {
    // The tolerance is the same for every coefficient of one call.
    let tolerance = p.tolerance(digits);
    let one = p.real(1);
    values
        .iter()
        .flatten()
        .zip(errors.iter().flatten())
        .all(|(v, e)| {
            let norm = p.norm(v);
            let scale = if norm > one { norm } else { one.clone() };
            e.is_finite() && *e <= tolerance.clone() * scale
        })
}

// Stronger cache evidence requires explicitly passing tighter comparisons and
// propagated input errors. Arithmetic precision supplies only a conservative
// ceiling. Keep two decimal digits beyond any accuracy advertised to the bank.
pub(crate) fn strongest_evidence(
    p: Precision,
    values: &[Vec<crate::ComplexFloat>],
    errors: &[Vec<Float>],
    requested: u32,
    cap: u32,
) -> u32 {
    let mut checked = requested;
    for digits in requested.saturating_add(1)..=cap.saturating_sub(2) {
        if !errors_meet(p, values, errors, digits.saturating_add(2)) {
            break;
        }
        checked = digits;
    }
    checked
}

/// Compatibility name for the physical transport engine.
pub type PhysicalTransport = RustFlow;

struct GuardedCost<'a> {
    identity: &'a BoundaryIdentity,
    policy: &'a dyn TransportCost,
    digits: u32,
    context: &'a RunContext,
    mode: RouteMode<'a>,
    system: Connection<'a>,
    range: EpsilonRange,
    planned: RefCell<BTreeMap<String, Rc<PreparedRoute>>>,
}
impl TransportCost for GuardedCost<'_> {
    fn cost(
        &self,
        source: &CachedBoundary,
        target: &CachedPoint,
        p: Precision,
    ) -> Result<Option<Float>> {
        self.context.cancellation.check()?;
        match self.mode {
            RouteMode::Straight => {
                if !self.identity.conditions_admit_straight_path_with_context(
                    &source.point,
                    target,
                    p,
                    self.digits,
                    self.context,
                )? {
                    return Ok(None);
                }
            }
            RouteMode::Prescribed(admission) => {
                // A constant affine chart has no loop and cannot change sheet.
                // An exact compatible hit needs no homotopy admission, but the
                // caller's source policy still applies. Opposite sheets must
                // not let a zero distance outrank a valid source.
                if source.point.same_coordinates(target)? {
                    if source.point.root_germ() != target.root_germ() {
                        return Ok(None);
                    }
                    return self.policy.cost(source, target, p);
                }
                let route = prepare_prescribed_route(
                    self.system,
                    self.identity,
                    source,
                    target,
                    self.range,
                    p,
                    self.context,
                )?;
                if !admission.admit(source, target, &route.physical)? {
                    return Ok(None);
                }
                self.context.cancellation.check()?;
                self.planned
                    .borrow_mut()
                    .insert(source.point.key()?, Rc::new(route));
            }
        }
        self.policy.cost(source, target, p)
    }
    fn lower_bound(
        &self,
        source: &CachedBoundary,
        target: &CachedPoint,
        p: Precision,
    ) -> Result<Option<Float>> {
        self.context.cancellation.check()?;
        self.policy.lower_bound(source, target, p)
    }
    fn compare_tied_costs(
        &self,
        left: &CachedBoundary,
        right: &CachedBoundary,
        target: &CachedPoint,
        p: Precision,
    ) -> Result<std::cmp::Ordering> {
        self.context.cancellation.check()?;
        self.policy.compare_tied_costs(left, right, target, p)
    }
}

struct PreparedRoute {
    physical: PhysicalRoute,
    system: PreparedConnection,
}

#[allow(clippy::too_many_arguments)]
fn prepare_prescribed_route(
    system: Connection<'_>,
    identity: &BoundaryIdentity,
    source: &CachedBoundary,
    target: &CachedPoint,
    range: EpsilonRange,
    p: Precision,
    context: &RunContext,
) -> Result<PreparedRoute> {
    identity.validate_point(&source.point)?;
    identity.validate_point(target)?;
    let start = source.point.restart_coordinates()?;
    let finish = target.restart_coordinates()?;
    for value in start.values().chain(finish.values()) {
        crate::transport_cache::exact_real_rational(value)?;
    }
    let path = KinematicPath::straight_line(
        identity.path_parameter("prescribed_physical_path")?,
        &start,
        &finish,
    )?;
    let system = system
        .pullback(
            &path,
            (i64::from(range.last) - i64::from(range.leading)) as usize,
        )?
        .prepare(context)?;
    let compiled = system.compile(p, context)?;
    let mut polynomials = compiled.singularity_polynomials().to_vec();
    polynomials.extend(identity.prescribed_path_conditions(&path)?);
    let convention = identity
        .physical_continuation()
        .ok_or_else(|| Error::InvalidInput("missing prescribed identity".into()))?;
    let rules = path
        .coordinates
        .iter()
        .map(|(&s, a)| (Atom::var(s), a.clone()))
        .collect();
    let planner = crate::contour::PrescribedContour {
        variable: path.parameter,
        prescriptions: convention
            .prescriptions
            .iter()
            .map(|d| crate::contour::PolynomialPrescription {
                polynomial: crate::family::substitute(&d.polynomial, &rules)
                    .together()
                    .cancel(),
                prescription: d.prescription,
            })
            .collect(),
        unprescribed_side: convention.unprescribed_side,
    };
    let contour = planner.plan_with_context(p, &polynomials, &p.zero(), &p.i(1), context)?;
    let waypoints = contour
        .waypoints
        .iter()
        .map(|x| Atom::num(Complex::new(x.re.to_rational(), x.im.to_rational())))
        .collect();
    Ok(PreparedRoute {
        physical: PhysicalRoute {
            path,
            waypoints,
            crossings: contour.crossings,
        },
        system,
    })
}

struct BranchTrace {
    compiled: CompiledAlgebraicSystem,
    segments: Vec<crate::algebraic::BranchSegment>,
}
fn classify_germ(
    compiled: &CompiledAlgebraicSystem,
    state: &crate::algebraic::BranchState,
) -> Result<RootGerm> {
    let seeds = state
        .roots
        .iter()
        .map(|(s, _)| (*s, crate::algebraic::RootSeed::Principal))
        .collect();
    let principal = compiled.branch_state_at(&state.point, &seeds)?;
    let p = Precision {
        bits: state.point.re.as_raw().prec(),
    };
    if state.roots.len() != principal.roots.len() {
        return Err(Error::InvalidInput("root registry changed".into()));
    }
    let mut sheets = BTreeMap::new();
    for ((symbol, value), (expected_symbol, positive)) in state.roots.iter().zip(principal.roots) {
        if *symbol != expected_symbol || !p.finite(value) {
            return Err(Error::InvalidInput(
                "invalid transported root identity/value".into(),
            ));
        }
        let scale = p.norm(&positive);
        let plus = p.norm(&p.sub(value, &positive));
        let minus = p.norm(&p.add(value, &positive));
        let sheet = if plus * 4 < scale {
            RootSheet::Principal
        } else if minus * 4 < scale {
            RootSheet::Opposite
        } else {
            return Err(Error::Accuracy(
                "transported root sheet is ambiguous".into(),
            ));
        };
        sheets.insert(*symbol, sheet);
    }
    Ok(RootGerm { sheets })
}

#[allow(clippy::too_many_arguments)]
fn transport_algebraic_checked(
    system: &PreparedAlgebraicSystem,
    source: &CachedBoundary,
    target: &CachedPoint,
    range: EpsilonRange,
    waypoints: &[Atom],
    options: &FlowOptions,
    context: &RunContext,
) -> Result<RefinedTransport> {
    let seeds = source
        .point
        .root_germ()
        .map(RootGerm::seeds)
        .unwrap_or_default();
    let (solution, trace) = crate::diffexp::refine_epsilon_transport_with_metadata(
        options,
        context,
        true,
        |p, refined| {
            let compiled = system.compile_with_context(p, context)?;
            let points = waypoints
                .iter()
                .map(|a| p.eval(a, &Default::default()))
                .collect::<Result<Vec<_>>>()?;
            let boundary = source.as_epsilon_boundary(&Atom::new(), range, p)?;
            let coordinate_digits = crate::ode::conditioning::exact_waypoint_conditioning(
                p,
                &boundary.point,
                waypoints,
                &points,
                options.digits,
            )?;
            let mut result =
                compiled.transport(&boundary, &points, &seeds, refined, context, true)?;
            result.solution.diagnostics.conditioning_digits = Some(
                result
                    .solution
                    .diagnostics
                    .conditioning_digits
                    .map_or(coordinate_digits, |old| old.min(coordinate_digits)),
            );
            if !system.source().roots.is_empty()
                && Some(&classify_germ(&compiled, &result.branches)?) != target.root_germ()
            {
                return Err(Error::InvalidInput("planned continuation reaches a different root germ than requested; the route is not admitted to that destination sheet".into()));
            }
            Ok((
                result.solution,
                BranchTrace {
                    compiled,
                    segments: result.branch_segments,
                },
            ))
        },
        |old, old_trace, new, new_trace, index| {
            let state = &new_trace.segments[index].end;
            let germ = classify_germ(&new_trace.compiled, state)?;
            let point = &new.segments[index].end;
            let mut found = false;
            for (old_index, segment) in old_trace.segments.iter().enumerate() {
                if old.evaluate_segment(old_index, point).is_err() {
                    continue;
                }
                let branch = match old_trace.compiled.project_branch_segment(segment, point) {
                    Ok(branch) => branch,
                    Err(Error::Accuracy(_)) => return Ok(false),
                    Err(error) => return Err(error),
                };
                let old_germ = match classify_germ(&old_trace.compiled, &branch) {
                    Ok(germ) => germ,
                    Err(Error::Accuracy(_)) => return Ok(false),
                    Err(error) => return Err(error),
                };
                if old_germ != germ {
                    return Ok(false);
                }
                found = true;
            }
            Ok(found)
        },
    )?;
    let mut germs = BTreeMap::new();
    if !system.source().roots.is_empty() {
        for checkpoint in &solution.checkpoints {
            germs.insert(
                checkpoint.segment,
                classify_germ(&trace.compiled, &trace.segments[checkpoint.segment].end)?,
            );
        }
    }
    // Refinement returns the numerical object from its successful final
    // profile. It owns the same immutable exact source and working precision
    // as this solution, so uncertainty admission can use it directly.
    Ok(RefinedTransport {
        solution,
        checkpoint_germs: germs,
        compiled: Some(CompiledConnection::Algebraic(trace.compiled)),
    })
}

#[cfg(test)]
mod shared_kernel_tests {
    use super::*;
    use std::sync::mpsc::channel;
    use std::time::Duration;

    const LONG: Duration = Duration::from_secs(60);

    fn kernel(orders: usize) -> Result<AlgebraicKernel> {
        let x = symbol!("shared_kernel::x");
        AlgebraicKernel::new(
            &AlgebraicKinematicSystem {
                epsilon: symbol!("shared_kernel::eps"),
                derivatives: BTreeMap::from([(x, vec![vec![Atom::one() / Atom::var(x)]])]),
                roots: Vec::new(),
            },
            orders,
            1,
            &RunContext::default(),
        )
    }

    fn fails() -> Result<AlgebraicKernel> {
        Err(Error::Cancelled)
    }

    /// Kernels are built when no finished one holds enough orders, and a larger one
    /// replaces the smaller ones. A construction that fails leaves everything as it was.
    #[test]
    fn the_largest_kernel_serves_every_smaller_request() -> Result<()> {
        let shared = SharedKernel::default();
        let held = |shared: &SharedKernel| {
            let slots = shared.0.lock().unwrap();
            slots
                .iter()
                .filter_map(|(&orders, slot)| slot.kernel.get().map(|_| orders))
                .collect::<Vec<_>>()
        };
        assert!(matches!(shared.get(2, fails), Err(Error::Cancelled)));
        assert_eq!(shared.get(2, || kernel(2))?.orders(), 2);
        assert_eq!(shared.get(1, fails)?.orders(), 2);
        assert!(matches!(shared.get(4, fails), Err(Error::Cancelled)));
        assert_eq!(shared.get(2, fails)?.orders(), 2);
        assert_eq!(shared.get(4, || kernel(4))?.orders(), 4);
        assert_eq!(held(&shared), [4]);
        for orders in 1..=4 {
            assert_eq!(shared.get(orders, fails)?.orders(), 4);
        }
        Ok(())
    }

    /// A number of orders that no kernel holds is refused before any is built and after,
    /// by the kernel of a general flow and by that of an algebraic one, and leaves nothing
    /// behind.
    #[test]
    fn impossible_numbers_of_orders_are_refused() -> Result<()> {
        let refused = [0, 1025, usize::MAX];
        let unbuilt = || -> Result<AlgebraicKernel> { panic!("a kernel is built") };
        let shared = SharedKernel::default();
        for warm in [false, true] {
            if warm {
                shared.get(3, || kernel(3))?;
            }
            for orders in refused {
                assert!(matches!(shared.get(orders, unbuilt), Err(Error::Limit(_))));
            }
            assert_eq!(shared.0.lock().unwrap().len(), usize::from(warm));
        }

        let (x, r) = (symbol!("shared_kernel::x"), symbol!("shared_kernel::r"));
        let epsilon = symbol!("shared_kernel::eps");
        let basis = [Atom::var(symbol!("shared_kernel::f"))];
        let rooted = RustFlow::new_algebraic(
            AlgebraicKinematicSystem {
                epsilon,
                derivatives: BTreeMap::from([(x, vec![vec![Atom::one() / Atom::var(r)]])]),
                roots: vec![crate::algebraic::SquareRoot {
                    symbol: r,
                    radicand: Atom::var(x),
                }],
            },
            &basis,
            &Atom::one(),
            Prescription::PlusI0,
            "0 < x",
        )?;
        let rational = RustFlow::new(
            KinematicSystem {
                epsilon,
                derivatives: BTreeMap::from([(x, vec![vec![Atom::one() / Atom::var(x)]])]),
            },
            &basis,
            &Atom::one(),
            Prescription::PlusI0,
            "0 < x",
        )?;
        let context = RunContext::default();
        for warm in [false, true] {
            if warm {
                assert_eq!(rooted.kernel(1, 1, &context)?.orders(), 1);
                assert_eq!(rational.kernel(1, 1, &context)?.orders(), 1);
            }
            for orders in refused {
                let results = [
                    rooted.kernel(orders, 1, &context),
                    rational.kernel(orders, 1, &context),
                ];
                for result in results {
                    assert!(matches!(result, Err(Error::Limit(_))));
                }
            }
            for shared in [&rooted.kernel, &rational.kernel] {
                assert_eq!(shared.0.lock().unwrap().len(), usize::from(warm));
            }
        }
        Ok(())
    }

    /// While a construction runs, a finished kernel serves others, other
    /// constructions go on, and those who need the same kernel wait for it.
    #[test]
    fn a_construction_holds_up_only_those_who_need_its_kernel() -> Result<()> {
        if !LicenseManager::is_licensed() {
            return Ok(());
        }
        let shared = SharedKernel::default();
        shared.get(2, || kernel(2))?;
        std::thread::scope(|scope| {
            let (begun, wait_begun) = channel();
            let (proceed, wait_proceed) = channel();
            let shared = &shared;
            let slow = scope.spawn(move || {
                shared.get(3, || {
                    begun.send(()).unwrap();
                    wait_proceed.recv_timeout(LONG).expect("never released");
                    kernel(3)
                })
            });
            wait_begun.recv_timeout(LONG).unwrap();
            // The same number of orders: this caller waits and builds nothing.
            let waiting = scope.spawn(move || shared.get(3, fails));
            assert_eq!(shared.get(2, fails)?.orders(), 2);
            assert_eq!(shared.get(1, fails)?.orders(), 2);
            assert!(matches!(shared.get(5, fails), Err(Error::Cancelled)));
            assert!(!waiting.is_finished() && !slow.is_finished());
            proceed.send(()).unwrap();
            assert_eq!(slow.join().unwrap()?.orders(), 3);
            assert_eq!(waiting.join().unwrap()?.orders(), 3);
            assert_eq!(shared.get(1, fails)?.orders(), 3);
            Ok(())
        })
    }

    /// A smaller kernel that is finished after a larger one is not kept; its caller
    /// gets it.
    #[test]
    fn a_late_smaller_kernel_is_not_kept() -> Result<()> {
        if !LicenseManager::is_licensed() {
            return Ok(());
        }
        let shared = SharedKernel::default();
        std::thread::scope(|scope| {
            let (begun, wait_begun) = channel();
            let (proceed, wait_proceed) = channel();
            let shared = &shared;
            let slow = scope.spawn(move || {
                shared.get(2, || {
                    begun.send(()).unwrap();
                    wait_proceed.recv_timeout(LONG).expect("never released");
                    kernel(2)
                })
            });
            wait_begun.recv_timeout(LONG).unwrap();
            assert_eq!(shared.get(3, || kernel(3))?.orders(), 3);
            proceed.send(()).unwrap();
            assert_eq!(slow.join().unwrap()?.orders(), 2);
            assert_eq!(shared.get(1, fails)?.orders(), 3);
            assert_eq!(shared.0.lock().unwrap().len(), 1);
            Ok(())
        })
    }
}
