use crate::{Error, Result};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RecursionMode {
    Amf,
    Ft,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Prescription {
    PlusI0,
    MinusI0,
}

/// How supplied boundary uncertainty is propagated during physical transport.
/// This selects verification policy, not a different mathematical identity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BoundaryErrorStrategy {
    /// Keep successful scalar admission; retry its accuracy failures with the
    /// bounded signed proof without repeating central transport/refinement.
    #[default]
    Automatic,
    /// Use only the original scalar uncertainty estimate.
    ScalarNorm,
    /// Bounded signed fundamental matrices for ordinary rational systems;
    /// unsupported or inconclusive proofs retain the scalar-norm fallback.
    FundamentalMatrix,
}
impl BoundaryErrorStrategy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Automatic => "automatic",
            Self::ScalarNorm => "scalar_norm",
            Self::FundamentalMatrix => "fundamental_matrix",
        }
    }
}
impl std::str::FromStr for BoundaryErrorStrategy {
    type Err = Error;
    fn from_str(value: &str) -> Result<Self> {
        match value {
            "automatic" => Ok(Self::Automatic),
            "scalar_norm" => Ok(Self::ScalarNorm),
            "fundamental_matrix" => Ok(Self::FundamentalMatrix),
            _ => Err(Error::InvalidInput(
                "boundary_error_strategy must be automatic, scalar_norm or fundamental_matrix"
                    .into(),
            )),
        }
    }
}

/// Arithmetic for source-defect enclosures in rational Taylor charts.
/// Registered-root charts and Padé candidates retain their own arithmetic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ResidualArithmetic {
    #[default]
    Ball,
    /// Bounded native integer products, with conservative ball fallback.
    AdaptiveInteger,
}
impl ResidualArithmetic {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ball => "ball",
            Self::AdaptiveInteger => "adaptive_integer",
        }
    }
}
impl std::str::FromStr for ResidualArithmetic {
    type Err = Error;
    fn from_str(value: &str) -> Result<Self> {
        match value {
            "ball" => Ok(Self::Ball),
            "adaptive_integer" => Ok(Self::AdaptiveInteger),
            _ => Err(Error::InvalidInput(
                "residual_arithmetic must be ball or adaptive_integer".into(),
            )),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MassMode {
    /// All lines at one loop; one massive line (or the first line) at higher loops.
    Auto,
    All,
    /// Shift the smallest group of lines with an equal nonzero intrinsic mass.
    Mass,
    /// Shift a single line in a branch containing the most propagators.
    Propagator,
    /// Shift the branch containing the fewest propagators.
    Branch,
    /// Shift the smallest set of lines outside an independent (L-1)-branch span.
    Loop,
    /// Zero-based physical denominator slots in the evaluated family, excluding ISPs.
    /// Cut graph conversion preserves `GraphIntegral::propagator_edges()` order.
    Propagators(Vec<usize>),
}

impl MassMode {
    /// Decode native interface settings without silently overriding a named mode.
    /// Bounds and cut/ISP admission require the evaluated family and are checked
    /// by its deformation owner. `explicit` permits lossless option roundtrips.
    pub fn from_selection(name: Option<&str>, slots: Option<Vec<usize>>) -> Result<Self> {
        if let Some(slots) = slots {
            if name.is_some_and(|name| name != "explicit") {
                return Err(Error::InvalidInput(
                    "deformed_propagator_slots cannot be combined with a named mass_mode other than explicit".into(),
                ));
            }
            if slots.is_empty() {
                return Err(Error::InvalidInput(
                    "deformed_propagator_slots must be nonempty".into(),
                ));
            }
            return Ok(Self::Propagators(slots));
        }
        match name.unwrap_or("automatic") {
            "automatic" => Ok(Self::Auto),
            "all" => Ok(Self::All),
            "mass" => Ok(Self::Mass),
            "propagator" => Ok(Self::Propagator),
            "branch" => Ok(Self::Branch),
            "loop" => Ok(Self::Loop),
            "explicit" => Err(Error::InvalidInput(
                "explicit mass_mode requires deformed_propagator_slots".into(),
            )),
            _ => Err(Error::InvalidInput(
                "unknown auxiliary mass placement".into(),
            )),
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Self::Auto => "automatic",
            Self::All => "all",
            Self::Mass => "mass",
            Self::Propagator => "propagator",
            Self::Branch => "branch",
            Self::Loop => "loop",
            Self::Propagators(_) => "explicit",
        }
    }

    pub fn deformed_propagator_slots(&self) -> Option<&[usize]> {
        match self {
            Self::Propagators(slots) => Some(slots),
            _ => None,
        }
    }
}

/// Proposal policy for ordinary continuation. All policies use the same
/// candidate-specific differential-defect, conditioning, domain and branch checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StepSizeStrategy {
    /// Start each identity-coordinate Taylor chart at the largest step, within
    /// half the distance to the nearest singular point (not a guard root),
    /// whose retained Taylor tail meets 2^-16 of the tolerance; halve a
    /// rejected proposal as `Halving` does.
    /// Mapped-coordinate and Padé charts keep the halving proposals.
    #[default]
    Predicted,
    /// Halve the geometric proposal until every acceptance check passes.
    Halving,
    /// After a successful halving, test up to two larger steps in the same
    /// Taylor chart. Each extra predicate evaluation consumes the step budget.
    Bracketed,
}

/// How automatic Laurent fits choose their regulator grids.
///
/// Both designs certify the coefficients they report by two independent
/// determinations (disjoint nodes, a smaller radius, more digits and a
/// higher series order for the second), compared at the requested digits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EpsilonFitDesign {
    /// Fit the window `epsilon^-pole_depth..epsilon^last` (never deeper than
    /// the caller's proven bound) on two 8-node grids evaluated in one batch,
    /// with radius and precision sized from the requested digits. A union fit
    /// of both grids over every power from the proven bound checks that no
    /// omitted pole is relevant; omitted powers are reported as exact zeros
    /// with a bound. A failed check widens the window to a pole it detected,
    /// or otherwise shrinks the radius and raises the precision once; a
    /// second failure falls back to [`Self::Wide`].
    Narrow { pole_depth: u32 },
    /// Fit every power from the proven bound on one grid per sequential
    /// attempt (16 nodes at four loops, 20 at five; the design before the
    /// narrow window).
    Wide,
}
impl Default for EpsilonFitDesign {
    fn default() -> Self {
        Self::Narrow { pole_depth: 2 }
    }
}
impl EpsilonFitDesign {
    pub fn as_str(self) -> String {
        match self {
            Self::Narrow { pole_depth } => format!("narrow:{pole_depth}"),
            Self::Wide => "wide".into(),
        }
    }
}
impl std::str::FromStr for EpsilonFitDesign {
    type Err = Error;
    /// `wide`, `narrow` (default depth 2) or `narrow:<depth>`.
    fn from_str(value: &str) -> Result<Self> {
        let invalid = || {
            Error::InvalidInput(
                "epsilon_fit must be wide, narrow or narrow:<pole depth 1..64>".into(),
            )
        };
        let design = match value {
            "wide" => Self::Wide,
            "narrow" => Self::default(),
            _ => Self::Narrow {
                pole_depth: value
                    .strip_prefix("narrow:")
                    .and_then(|depth| depth.parse().ok())
                    .ok_or_else(invalid)?,
            },
        };
        design.validate().map_err(|_| invalid())?;
        Ok(design)
    }
}
impl EpsilonFitDesign {
    pub(crate) fn validate(self) -> Result<()> {
        if let Self::Narrow { pole_depth } = self
            && !(1..=64).contains(&pole_depth)
        {
            return Err(Error::InvalidInput(
                "narrow epsilon fit pole depth must be between 1 and 64".into(),
            ));
        }
        Ok(())
    }
}

/// Where the memory budget of a fit's heavy phases came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MemoryBudgetSource {
    /// [`FlowOptions::memory_budget`] of the request.
    Request,
    /// The environment variable `RUSTFLOW_MEMORY_BUDGET`.
    Environment,
    /// Neither: half the memory the process may use, at least 2 GiB and at
    /// most 20 GiB (2 GiB where it cannot be read; `docs/usage.md`).
    Default,
}
impl MemoryBudgetSource {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Request => "request",
            Self::Environment => "environment",
            Self::Default => "default",
        }
    }
}

/// The memory budget the heavy phases of a sampled fit shared, in bytes
/// (`0`: every phase admitted at once), and where it came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MemoryBudget {
    pub bytes: usize,
    pub source: MemoryBudgetSource,
}

/// A memory size: bytes, or a whole number with a binary `K`, `M` or `G`
/// suffix, which may be followed by `B` or `iB`; `off` is 0. Case is
/// ignored. The grammar of `RUSTFLOW_MEMORY_BUDGET` and of a CLI card's
/// `options.memory_budget` given as a string.
pub fn parse_memory_budget(text: &str) -> Option<usize> {
    let text = text.trim();
    if text.eq_ignore_ascii_case("off") {
        return Some(0);
    }
    let digits = text.find(|c: char| !c.is_ascii_digit()).unwrap_or(text.len());
    let (number, unit) = text.split_at(digits);
    let shift = match unit.trim().to_ascii_lowercase().as_str() {
        "" | "b" => 0,
        "k" | "kb" | "kib" => 10,
        "m" | "mb" | "mib" => 20,
        "g" | "gb" | "gib" => 30,
        _ => return None,
    };
    number.parse::<usize>().ok()?.checked_mul(1usize << shift)
}

/// Resource bounds for optional native rational-approximant trials. Unsupported
/// charts and failed candidates fall back to Taylor at the same proposed point.
#[derive(Debug, Clone)]
pub struct PadeOptions {
    pub degree: usize,
    pub max_common_degree: usize,
    pub max_input_bits: u64,
    pub max_coefficient_bits: u64,
    pub max_work: u64,
}
impl Default for PadeOptions {
    fn default() -> Self {
        Self {
            degree: 16,
            max_common_degree: 128,
            max_input_bits: 4096,
            max_coefficient_bits: 1_000_000,
            max_work: 100_000_000,
        }
    }
}

/// The debug form identifies archived samples (`sample_checkpoint` keys
/// bind it), so it is the derived form of every field except
/// [`Self::memory_budget`]; see the `Debug` implementation.
#[derive(Clone)]
pub struct FlowOptions {
    pub digits: u32,
    pub guard_digits: u32,
    /// Extra decimal digits of arithmetic precision for PreparedFlow::evaluate
    /// that do NOT raise any accuracy target (transport truncation and local
    /// error budgets stay derived from digits + guard_digits). Use it when the
    /// exact-source defect check reports InsufficientPrecision because the
    /// system amplifies rounding by more than the fixed gap between the
    /// working precision and the local budget. Recursive boundaries keep the
    /// same accuracy targets and the same extra digits at every level.
    pub arithmetic_guard_digits: u32,
    /// Additional decimal precision for automatic Laurent interpolation (minimum 32).
    /// Independent coefficient verification still uses the requested accuracy.
    pub interpolation_margin_digits: u32,
    /// Grid design of automatic Laurent fits; see [`EpsilonFitDesign`].
    pub epsilon_fit: EpsilonFitDesign,
    pub series_order: usize,
    pub pade: Option<PadeOptions>,
    pub residual_arithmetic: ResidualArithmetic,
    pub boundary_error_strategy: BoundaryErrorStrategy,
    /// Regular boundary-centered Taylor coordinates; physical paths remain unchanged.
    pub local_coordinate: crate::local_coordinates::LocalCoordinate,
    /// Maximum physical proposals per continuation call. A rejected Padé
    /// candidate may also try Taylor at the same proposal. Includes committed,
    /// rejected and successful superseded proposals.
    pub max_steps: usize,
    pub step_size_strategy: StepSizeStrategy,
    pub max_precision_attempts: usize,
    /// Maximum compatible source boundaries tried after physical transport accuracy failures.
    pub max_boundary_attempts: usize,
    pub workers: usize,
    pub dimension: i64,
    pub recursion: RecursionMode,
    pub mass_mode: MassMode,
    pub prescription: Prescription,
    /// Factor dimension dependence before numerical specialization. This takes
    /// precedence over sampled_reduction and retains symbolic epsilon in IBPs.
    pub refine_basis: bool,
    pub skip_reduction: bool,
    pub sampled_reduction: bool,
    pub cache_directory: Option<std::path::PathBuf>,
    /// Completed finite-epsilon samples, separate from verified boundary data.
    /// Only automatic integral projections use this checkpoint directory.
    pub sample_cache_directory: Option<std::path::PathBuf>,
    /// Optional shared disk cache for completed built-in recursive AMF boundary
    /// vectors. Child results have their own namespace, separate from fit nodes.
    pub recursive_cache_directory: Option<std::path::PathBuf>,
    /// False forces fresh numerical samples while retaining exact reductions.
    /// Successfully recomputed samples still replace their checkpoints.
    pub reuse_samples: bool,
    /// Memory budget in bytes of the heavy phases the sample workers of a
    /// sampled fit share (`docs/usage.md`); `Some(0)` admits every phase at
    /// once. `None` takes `RUSTFLOW_MEMORY_BUDGET`, or without it half the
    /// memory the process may use, at least 2 GiB and at most 20 GiB; a
    /// budget set here wins over the variable. It decides only when a
    /// phase runs, never a value, and it is left out of the debug form,
    /// which identifies archived samples. A fit's record names the budget
    /// it used ([`crate::EpsilonFitRecord::memory_budget`]).
    pub memory_budget: Option<usize>,
}
impl std::fmt::Debug for FlowOptions {
    /// The derived form without [`Self::memory_budget`]. The exhaustive
    /// pattern makes a new field a compile error here until it is listed.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self {
            digits,
            guard_digits,
            arithmetic_guard_digits,
            interpolation_margin_digits,
            epsilon_fit,
            series_order,
            pade,
            residual_arithmetic,
            boundary_error_strategy,
            local_coordinate,
            max_steps,
            step_size_strategy,
            max_precision_attempts,
            max_boundary_attempts,
            workers,
            dimension,
            recursion,
            mass_mode,
            prescription,
            refine_basis,
            skip_reduction,
            sampled_reduction,
            cache_directory,
            sample_cache_directory,
            recursive_cache_directory,
            reuse_samples,
            memory_budget: _,
        } = self;
        f.debug_struct("FlowOptions")
            .field("digits", digits)
            .field("guard_digits", guard_digits)
            .field("arithmetic_guard_digits", arithmetic_guard_digits)
            .field("interpolation_margin_digits", interpolation_margin_digits)
            .field("epsilon_fit", epsilon_fit)
            .field("series_order", series_order)
            .field("pade", pade)
            .field("residual_arithmetic", residual_arithmetic)
            .field("boundary_error_strategy", boundary_error_strategy)
            .field("local_coordinate", local_coordinate)
            .field("max_steps", max_steps)
            .field("step_size_strategy", step_size_strategy)
            .field("max_precision_attempts", max_precision_attempts)
            .field("max_boundary_attempts", max_boundary_attempts)
            .field("workers", workers)
            .field("dimension", dimension)
            .field("recursion", recursion)
            .field("mass_mode", mass_mode)
            .field("prescription", prescription)
            .field("refine_basis", refine_basis)
            .field("skip_reduction", skip_reduction)
            .field("sampled_reduction", sampled_reduction)
            .field("cache_directory", cache_directory)
            .field("sample_cache_directory", sample_cache_directory)
            .field("recursive_cache_directory", recursive_cache_directory)
            .field("reuse_samples", reuse_samples)
            .finish()
    }
}
impl Default for FlowOptions {
    fn default() -> Self {
        Self {
            digits: 20,
            guard_digits: 40,
            arithmetic_guard_digits: 0,
            interpolation_margin_digits: crate::epsilon::DEFAULT_INTERPOLATION_MARGIN_DIGITS,
            epsilon_fit: EpsilonFitDesign::default(),
            series_order: 80,
            pade: None,
            residual_arithmetic: ResidualArithmetic::Ball,
            boundary_error_strategy: BoundaryErrorStrategy::Automatic,
            local_coordinate: crate::local_coordinates::LocalCoordinate::Identity,
            max_steps: 1000,
            step_size_strategy: StepSizeStrategy::Predicted,
            max_precision_attempts: 3,
            max_boundary_attempts: 8,
            workers: 1,
            dimension: 4,
            recursion: RecursionMode::Amf,
            mass_mode: MassMode::Auto,
            prescription: Prescription::PlusI0,
            refine_basis: false,
            skip_reduction: false,
            sampled_reduction: true,
            cache_directory: None,
            sample_cache_directory: None,
            recursive_cache_directory: None,
            reuse_samples: true,
            memory_budget: None,
        }
    }
}
impl FlowOptions {
    /// An independent transport profile must change rational order as well as
    /// precision. Beyond the native degree cap the reference uses Taylor.
    pub(crate) fn refine_rational_order(&mut self, increment: usize) {
        if let Some(pade) = &mut self.pade {
            match pade
                .degree
                .checked_add(increment)
                .filter(|degree| *degree <= 32)
            {
                Some(degree) => pade.degree = degree,
                None => self.pade = None,
            }
        }
    }
    pub fn validate(&self) -> Result<()> {
        crate::epsilon::validate_interpolation_margin(self.interpolation_margin_digits)?;
        self.epsilon_fit.validate()?;
        if cfg!(feature = "wasm") && self.workers != 1 {
            return Err(Error::Unsupported(
                "the browser build supports exactly one worker".into(),
            ));
        }
        if let Some(pade) = &self.pade
            && (pade.degree == 0
                || pade.degree > 32
                || pade.max_common_degree == 0
                || pade.max_common_degree > 256
                || pade.max_input_bits == 0
                || pade.max_input_bits > 16384
                || pade.max_coefficient_bits < pade.max_input_bits
                || pade.max_coefficient_bits > 8_000_000
                || pade.max_work == 0)
        {
            return Err(Error::InvalidInput("Padé resource bounds require degree 1..32, common degree 1..256, input bits 1..16384, coefficient bits between input bits and 8000000, and positive work".into()));
        }
        if self.digits == 0
            || self.workers == 0
            || self.series_order < 8
            || self.max_steps == 0
            || self.max_precision_attempts == 0
            || self.max_boundary_attempts == 0
        {
            return Err(Error::InvalidInput(
                "positive digits, workers, limits and series_order >= 8 required".into(),
            ));
        }
        if self
            .digits
            .checked_add(self.guard_digits)
            .and_then(|v| v.checked_add(self.arithmetic_guard_digits))
            .is_none()
        {
            return Err(Error::InvalidInput("working precision overflow".into()));
        }
        if self.series_order > crate::series_limits::MAX_ORDER
            || self.max_precision_attempts > 16
            || self.workers > 256
        {
            return Err(Error::Limit(
                "limits are 200000 series terms, 16 refinement attempts, and 256 workers; numerical series allocations are admitted separately".into(),
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Default)]
pub struct CancellationToken(
    Arc<AtomicBool>,
    #[cfg(feature = "automatic")] Option<std::sync::Weak<crate::native::RayMemo>>,
    #[cfg(feature = "automatic")] Option<std::sync::Weak<crate::reduction::SymbolicDags>>,
);
impl std::fmt::Debug for CancellationToken {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("CancellationToken").field(&self.0).finish()
    }
}
impl CancellationToken {
    /// A token sharing `flag` (e.g. one set by a SIGTERM handler).
    pub fn from_flag(flag: Arc<AtomicBool>) -> Self {
        Self(
            flag,
            #[cfg(feature = "automatic")]
            None,
            #[cfg(feature = "automatic")]
            None,
        )
    }
    /// The shared flag of this token.
    pub fn flag(&self) -> Arc<AtomicBool> {
        self.0.clone()
    }
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }
    pub fn check(&self) -> Result<()> {
        if self.0.load(Ordering::Relaxed) {
            Err(Error::Cancelled)
        } else {
            Ok(())
        }
    }
}

#[derive(Clone, Debug)]
pub enum Progress {
    /// A coarse native-owner operation, useful before a long contraction or preparation.
    Stage {
        name: String,
    },
    Reduction {
        integrals: usize,
    },
    Substitution {
        rules: usize,
    },
    /// The actual dependency graph and selected exact substitution direction.
    /// Terminal counts include searched residuals as well as unsearched leaves.
    SubstitutionPlan {
        roots: usize,
        retained_nodes: usize,
        terminals: usize,
        minimum_lines: usize,
        backward: bool,
        weighted: bool,
    },
    ReductionFrontier {
        searched: usize,
        remaining: usize,
    },
    DifferentialClosure {
        round: usize,
        requested: usize,
        basis_size: usize,
        new_derivatives: usize,
    },
    SectorReduction {
        active_lines: usize,
        integrals: usize,
        visited: usize,
    },
    ParametricReduction {
        rays: usize,
        applied: usize,
        uncovered: usize,
        domains: usize,
        domain_applied: usize,
        elapsed_ms: u128,
    },
    SymmetryReduction {
        candidates: usize,
        automorphisms: usize,
        applied: usize,
        uncovered: usize,
        transport_failures: usize,
        search_limited: bool,
        elapsed_ms: u128,
    },
    SectorReduced {
        integrals: usize,
        seeds: usize,
        rows: usize,
        exact_trace_rows: usize,
        elapsed_ms: u128,
        exact_ms: u128,
    },
    BoundaryPlan {
        basis_size: usize,
        region_series: usize,
        coefficients: usize,
        max_half_order: usize,
    },
    Prepared {
        basis_size: usize,
        blocks: Vec<usize>,
    },
    Step {
        index: usize,
    },
    Sample {
        index: usize,
        total: usize,
    },
}

#[derive(Clone, Default)]
pub struct RunContext {
    pub cancellation: CancellationToken,
    pub progress: Option<Arc<dyn Fn(Progress) + Send + Sync>>,
}
impl RunContext {
    #[cfg(feature = "automatic")]
    pub(crate) fn with_native_ray_memo(&self, memo: &Arc<crate::native::RayMemo>) -> Self {
        Self {
            // Carry session state through the existing context forwarding, independently
            // of the shared cancellation flag. Context clones cannot extend its lifetime.
            cancellation: CancellationToken(
                self.cancellation.flag(),
                Some(Arc::downgrade(memo)),
                self.cancellation.2.clone(),
            ),
            progress: self.progress.clone(),
        }
    }

    #[cfg(feature = "automatic")]
    pub(crate) fn native_ray_memo(&self) -> Option<Arc<crate::native::RayMemo>> {
        self.cancellation.1.as_ref()?.upgrade()
    }

    /// Carry a fit-scoped table of shared symbolic-regulator reduction graphs.
    /// The caller owns the table; context clones cannot extend its lifetime.
    #[cfg(feature = "automatic")]
    pub(crate) fn with_symbolic_dags(&self, dags: &Arc<crate::reduction::SymbolicDags>) -> Self {
        Self {
            cancellation: CancellationToken(
                self.cancellation.flag(),
                self.cancellation.1.clone(),
                Some(Arc::downgrade(dags)),
            ),
            progress: self.progress.clone(),
        }
    }

    #[cfg(feature = "automatic")]
    pub(crate) fn symbolic_dags(&self) -> Option<Arc<crate::reduction::SymbolicDags>> {
        self.cancellation.2.as_ref()?.upgrade()
    }

    pub fn emit(&self, event: Progress) -> Result<()> {
        self.cancellation.check()?;
        if let Some(f) = &self.progress {
            #[cfg(feature = "automatic")]
            let _ = crate::native::probe_override_active();
            f(event);
            #[cfg(feature = "automatic")]
            let _ = crate::native::probe_override_active();
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::FlowOptions as Options;
    use super::*;

    /// The fields of [`Options`] without the memory budget, with the
    /// derived debug form that archived sample keys were made from. Its
    /// fields are only read by that debug form.
    #[derive(Debug)]
    #[allow(dead_code)]
    struct FlowOptions {
        digits: u32,
        guard_digits: u32,
        arithmetic_guard_digits: u32,
        interpolation_margin_digits: u32,
        epsilon_fit: EpsilonFitDesign,
        series_order: usize,
        pade: Option<PadeOptions>,
        residual_arithmetic: ResidualArithmetic,
        boundary_error_strategy: BoundaryErrorStrategy,
        local_coordinate: crate::local_coordinates::LocalCoordinate,
        max_steps: usize,
        step_size_strategy: StepSizeStrategy,
        max_precision_attempts: usize,
        max_boundary_attempts: usize,
        workers: usize,
        dimension: i64,
        recursion: RecursionMode,
        mass_mode: MassMode,
        prescription: Prescription,
        refine_basis: bool,
        skip_reduction: bool,
        sampled_reduction: bool,
        cache_directory: Option<std::path::PathBuf>,
        sample_cache_directory: Option<std::path::PathBuf>,
        recursive_cache_directory: Option<std::path::PathBuf>,
        reuse_samples: bool,
    }

    fn derived(o: &Options) -> FlowOptions {
        FlowOptions {
            digits: o.digits,
            guard_digits: o.guard_digits,
            arithmetic_guard_digits: o.arithmetic_guard_digits,
            interpolation_margin_digits: o.interpolation_margin_digits,
            epsilon_fit: o.epsilon_fit,
            series_order: o.series_order,
            pade: o.pade.clone(),
            residual_arithmetic: o.residual_arithmetic,
            boundary_error_strategy: o.boundary_error_strategy,
            local_coordinate: o.local_coordinate,
            max_steps: o.max_steps,
            step_size_strategy: o.step_size_strategy,
            max_precision_attempts: o.max_precision_attempts,
            max_boundary_attempts: o.max_boundary_attempts,
            workers: o.workers,
            dimension: o.dimension,
            recursion: o.recursion,
            mass_mode: o.mass_mode.clone(),
            prescription: o.prescription,
            refine_basis: o.refine_basis,
            skip_reduction: o.skip_reduction,
            sampled_reduction: o.sampled_reduction,
            cache_directory: o.cache_directory.clone(),
            sample_cache_directory: o.sample_cache_directory.clone(),
            recursive_cache_directory: o.recursive_cache_directory.clone(),
            reuse_samples: o.reuse_samples,
        }
    }

    #[test]
    fn the_debug_form_is_the_derived_form_without_the_memory_budget() {
        let varied = Options {
            digits: 30,
            epsilon_fit: EpsilonFitDesign::Wide,
            pade: Some(PadeOptions::default()),
            workers: 16,
            mass_mode: MassMode::Propagators(vec![2, 3]),
            cache_directory: Some("reductions".into()),
            memory_budget: Some(256 << 20),
            ..Default::default()
        };
        for options in [Options::default(), varied] {
            let mirror = derived(&options);
            assert_eq!(format!("{options:?}"), format!("{mirror:?}"));
            assert_eq!(format!("{options:#?}"), format!("{mirror:#?}"));
            // A budget changes neither form: archived samples stay found.
            for budget in [None, Some(0), Some(1 << 30)] {
                let budgeted = Options {
                    memory_budget: budget,
                    ..options.clone()
                };
                assert_eq!(format!("{budgeted:?}"), format!("{options:?}"));
            }
        }
        assert!(format!("{:?}", Options::default()).starts_with("FlowOptions { digits: 20,"));
        assert!(!format!("{:?}", Options::default()).contains("memory_budget"));
    }

    #[test]
    fn memory_sizes_parse_as_the_variable_does() {
        assert_eq!(parse_memory_budget("512M"), Some(512 << 20));
        assert_eq!(parse_memory_budget("off"), Some(0));
        assert_eq!(parse_memory_budget("1.5G"), None);
        assert_eq!(MemoryBudgetSource::Request.as_str(), "request");
    }
}
