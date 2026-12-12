//! Ray and generic-domain rules packed for retention in banks and session
//! tables.
//!
//! A RustRed search returns [`SectorRule`]s whose polynomials each own a
//! vector of 24-byte integers and a dense exponent vector with one `u16` per
//! coefficient variable, and whose candidates keep the seed sources of their
//! derivation. D186's `part0` installs 11,451 ray searches with 74,000 rules,
//! 708,000 RHS terms and 1.48 million polynomials of 4.9 million terms: 120 MB
//! of coefficients (86% of them at most 127 in absolute value, none beyond 64
//! bits), 117 MB of exponents for 12 variables of which a term has 0.95
//! nonzero on average, 91 MB of RHS terms and 59 MB of seed sources that no
//! lookup reads.
//!
//! [`RuleSet::pack`] keeps what [`super::apply`] reads: each rule's case,
//! target, dispatch policy, exception branches and RHS integrals, and every
//! polynomial as bytes: the index of its variable map in a table of the
//! set's distinct maps, and for each term a variable-length coefficient (or
//! the index of a wider one in a table of clones) and the variable indices
//! and values of its nonzero exponents. A polynomial decodes to one equal to
//! the original, coefficient for coefficient and exponent for exponent, in
//! an equal variable map: the first of the set's polynomials with that map
//! lends its context. A search's polynomials each carry their own copy of
//! the same map, so this also drops a context per polynomial. `apply`
//! decodes a polynomial where it would otherwise clone it and returns the
//! same result: Symbolica compares variable maps by value. A set whose
//! polynomials use more than 256 distinct maps, or a polynomial more than
//! 256 variables, stays as RustRed returned it.

use rustred::algebra::CoefficientPolynomial;
use rustred::solver::{Case, Integral, RuleDispatchPolicy, SectorRule};
use std::borrow::Cow;
use symbolica::prelude::Integer;

/// The rules of one search, packed when possible.
pub(in crate::native) struct RuleSet<const N: usize>(Repr<N>);

enum Repr<const N: usize> {
    Plain(Vec<SectorRule<N>>),
    Packed(Packed<N>),
}

pub(super) struct Packed<const N: usize> {
    heads: Box<[Head<N>]>,
    /// RHS integrals, rule by rule.
    rhs: Box<[Integral<N>]>,
    /// First polynomial and polynomial count of each exception branch, rule
    /// by rule.
    branches: Box<[(u32, u32)]>,
    /// End offset in `bytes` of each polynomial, rule by rule: the exception
    /// branches' polynomials, then each RHS term's numerator and denominator.
    ends: Box<[u32]>,
    bytes: Box<[u8]>,
    /// A zero polynomial in the context of the first polynomial with each
    /// distinct variable map, in order of first use.
    templates: Box<[CoefficientPolynomial]>,
    /// Coefficients beyond a machine integer, in order of use.
    wide: Box<[Integer]>,
}

pub(super) struct Head<const N: usize> {
    case: Case<N>,
    target: Integral<N>,
    dispatch_policy: RuleDispatchPolicy,
    rhs: u32,
    rhs_len: u32,
    branches: u32,
    branch_count: u32,
    /// Polynomial index of the first RHS numerator.
    rhs_polynomials: u32,
}

impl<const N: usize> From<Vec<SectorRule<N>>> for RuleSet<N> {
    /// The rules as they are, unpacked.
    fn from(rules: Vec<SectorRule<N>>) -> Self {
        Self(Repr::Plain(rules))
    }
}

impl<const N: usize> Default for RuleSet<N> {
    fn default() -> Self {
        Vec::new().into()
    }
}

impl<const N: usize> RuleSet<N> {
    /// `rules`, packed unless their polynomials use more than 256 variable
    /// maps or one has more than 256 variables.
    pub(in crate::native) fn pack(rules: Vec<SectorRule<N>>) -> Self {
        match Packed::new(&rules) {
            Some(packed) => Self(Repr::Packed(packed)),
            None => rules.into(),
        }
    }

    pub(in crate::native) fn len(&self) -> usize {
        match &self.0 {
            Repr::Plain(rules) => rules.len(),
            Repr::Packed(packed) => packed.heads.len(),
        }
    }

    pub(in crate::native) fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The rules in their order.
    pub(super) fn iter(&self) -> impl Iterator<Item = RuleRef<'_, N>> {
        (0..self.len()).map(|i| match &self.0 {
            Repr::Plain(rules) => RuleRef::Plain(&rules[i]),
            Repr::Packed(packed) => RuleRef::Packed(packed, &packed.heads[i]),
        })
    }

    /// The rules as RustRed returned them, if not packed.
    pub(super) fn plain(&self) -> Option<&Vec<SectorRule<N>>> {
        match &self.0 {
            Repr::Plain(rules) => Some(rules),
            Repr::Packed(_) => None,
        }
    }

    #[cfg(test)]
    pub(super) fn is_packed(&self) -> bool {
        matches!(self.0, Repr::Packed(_))
    }

    /// The variable maps and wide coefficients of a packed set.
    #[cfg(test)]
    pub(super) fn tables(&self) -> Option<(usize, usize)> {
        match &self.0 {
            Repr::Plain(_) => None,
            Repr::Packed(packed) => Some((packed.templates.len(), packed.wide.len())),
        }
    }

    /// Bytes retained by a packed set (`None` if not packed): its buffers
    /// with `allocation` bytes for each, `template` bytes for each template
    /// polynomial, `integer` bytes for each wide coefficient's own
    /// allocations and `chart` bytes for each affine case's private
    /// allocations (`usize::MAX` if a chart cannot be measured), saturating.
    pub(super) fn packed_bytes(
        &self,
        allocation: usize,
        template: impl Fn(&CoefficientPolynomial) -> usize,
        integer: impl Fn(&Integer) -> usize,
        chart: impl Fn(&rustred::solver::AffineCase<N>) -> Option<usize>,
    ) -> Option<usize> {
        let Repr::Packed(packed) = &self.0 else {
            return None;
        };
        let buffer = |len: usize, size: usize| {
            if len == 0 {
                0
            } else {
                len.saturating_mul(size).saturating_add(allocation)
            }
        };
        let mut bytes = size_of::<Self>()
            .saturating_add(buffer(packed.heads.len(), size_of::<Head<N>>()))
            .saturating_add(buffer(packed.rhs.len(), size_of::<Integral<N>>()))
            .saturating_add(buffer(packed.branches.len(), size_of::<(u32, u32)>()))
            .saturating_add(buffer(packed.ends.len(), size_of::<u32>()))
            .saturating_add(buffer(packed.bytes.len(), 1))
            .saturating_add(buffer(
                packed.templates.len(),
                size_of::<CoefficientPolynomial>(),
            ))
            .saturating_add(buffer(packed.wide.len(), size_of::<Integer>()));
        for t in &packed.templates {
            bytes = bytes.saturating_add(template(t));
        }
        for w in &packed.wide {
            bytes = bytes.saturating_add(integer(w));
        }
        for head in &packed.heads {
            if let Some(affine) = head.case.affine() {
                bytes = bytes.saturating_add(chart(affine).unwrap_or(usize::MAX));
            }
        }
        Some(bytes)
    }
}

impl<const N: usize> Packed<N> {
    fn new(rules: &[SectorRule<N>]) -> Option<Self> {
        let mut writer = Writer::default();
        let mut heads = Vec::with_capacity(rules.len());
        let mut rhs = Vec::new();
        let mut branches = Vec::new();
        for rule in rules {
            let first_branch = branches.len();
            for branch in &rule.exceptions.branches {
                branches.push((
                    u32::try_from(writer.ends.len()).ok()?,
                    u32::try_from(branch.len()).ok()?,
                ));
                for p in branch {
                    writer.push(p)?;
                }
            }
            let rhs_polynomials = writer.ends.len();
            let first_rhs = rhs.len();
            for term in &rule.candidate.rhs {
                rhs.push(term.integral);
                writer.push(&term.coefficient.numerator)?;
                writer.push(&term.coefficient.denominator)?;
            }
            heads.push(Head {
                case: rule.candidate.case.clone(),
                target: rule.candidate.target,
                dispatch_policy: rule.dispatch_policy,
                rhs: u32::try_from(first_rhs).ok()?,
                rhs_len: u32::try_from(rule.candidate.rhs.len()).ok()?,
                branches: u32::try_from(first_branch).ok()?,
                branch_count: u32::try_from(rule.exceptions.branches.len()).ok()?,
                rhs_polynomials: u32::try_from(rhs_polynomials).ok()?,
            });
        }
        u32::try_from(writer.bytes.len()).ok()?;
        Some(Self {
            heads: heads.into_boxed_slice(),
            rhs: rhs.into_boxed_slice(),
            branches: branches.into_boxed_slice(),
            ends: writer.ends.into_boxed_slice(),
            bytes: writer.bytes.into_boxed_slice(),
            templates: writer.templates.into_boxed_slice(),
            wide: writer.wide.into_boxed_slice(),
        })
    }

    /// Polynomial `k`, equal to the packed original, in an equal variable
    /// map.
    fn decode(&self, k: usize) -> CoefficientPolynomial {
        let start = k.checked_sub(1).map_or(0, |j| self.ends[j] as usize);
        let mut bytes = &self.bytes[start..self.ends[k] as usize];
        let template = &self.templates[usize::from(bytes[0])];
        bytes = &bytes[1..];
        let terms = read(&mut bytes) as usize;
        let variables = template.nvars();
        let mut p = template.zero_with_capacity(terms);
        for _ in 0..terms {
            let header = read(&mut bytes);
            let value = read(&mut bytes);
            p.coefficients.push(if header & 1 == 0 {
                Integer::Single(unzigzag(value))
            } else {
                self.wide[value as usize].clone()
            });
            let base = p.exponents.len();
            p.exponents.resize(base + variables, 0);
            for _ in 0..header >> 1 {
                let variable = usize::from(bytes[0]);
                bytes = &bytes[1..];
                p.exponents[base + variable] = read(&mut bytes) as u16;
            }
        }
        debug_assert!(bytes.is_empty());
        p
    }

    /// The polynomial indices of `head`'s rule: its exception branches',
    /// then its RHS numerators and denominators.
    fn polynomials(&self, head: &Head<N>) -> std::ops::Range<usize> {
        let end = head.rhs_polynomials as usize + 2 * head.rhs_len as usize;
        let start = if head.branch_count > 0 {
            self.branches[head.branches as usize].0 as usize
        } else {
            head.rhs_polynomials as usize
        };
        start..end
    }

    /// The variable map of polynomial `k`.
    fn variables(&self, k: usize) -> &[symbolica::poly::PolyVariable] {
        let start = k.checked_sub(1).map_or(0, |j| self.ends[j] as usize);
        self.templates[usize::from(self.bytes[start])]
            .variables()
            .as_slice()
    }
}

/// Encoder of one set's polynomials.
#[derive(Default)]
struct Writer {
    ends: Vec<u32>,
    bytes: Vec<u8>,
    templates: Vec<CoefficientPolynomial>,
    wide: Vec<Integer>,
}

impl Writer {
    /// Append `p`, or `None` if it does not pack: a 257th distinct variable
    /// map in the set, or more than 256 variables.
    fn push(&mut self, p: &CoefficientPolynomial) -> Option<()> {
        let variables = p.nvars();
        if variables > 256 || p.exponents.len() != p.coefficients.len() * variables {
            return None;
        }
        let map = match self
            .templates
            .iter()
            .position(|t| std::sync::Arc::ptr_eq(t.variables(), p.variables()))
            .or_else(|| {
                self.templates
                    .iter()
                    .position(|t| t.variables() == p.variables())
            }) {
            Some(map) => map,
            None if self.templates.len() < 256 => {
                self.templates.push(p.zero());
                self.templates.len() - 1
            }
            None => return None,
        };
        self.bytes.push(map as u8);
        write(&mut self.bytes, p.coefficients.len() as u64);
        for (i, coefficient) in p.coefficients.iter().enumerate() {
            // Not `exponents_iter`: it panics on an empty variable map.
            let exponents = &p.exponents[i * variables..(i + 1) * variables];
            let nonzero = exponents.iter().filter(|&&e| e != 0).count() as u64;
            if let Integer::Single(value) = coefficient {
                write(&mut self.bytes, nonzero << 1);
                write(&mut self.bytes, zigzag(*value));
            } else {
                write(&mut self.bytes, nonzero << 1 | 1);
                write(&mut self.bytes, self.wide.len() as u64);
                self.wide.push(coefficient.clone());
            }
            for (variable, &exponent) in exponents.iter().enumerate() {
                if exponent != 0 {
                    self.bytes.push(variable as u8);
                    write(&mut self.bytes, u64::from(exponent));
                }
            }
        }
        self.ends.push(u32::try_from(self.bytes.len()).ok()?);
        Some(())
    }
}

fn write(bytes: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        bytes.push(value as u8 | 0x80);
        value >>= 7;
    }
    bytes.push(value as u8);
}

fn read(bytes: &mut &[u8]) -> u64 {
    let mut value = 0u64;
    let mut shift = 0;
    loop {
        let byte = bytes[0];
        *bytes = &bytes[1..];
        value |= u64::from(byte & 0x7f) << shift;
        if byte < 0x80 {
            return value;
        }
        shift += 7;
    }
}

fn zigzag(value: i64) -> u64 {
    ((value << 1) ^ (value >> 63)) as u64
}

fn unzigzag(value: u64) -> i64 {
    (value >> 1) as i64 ^ -((value & 1) as i64)
}

/// One rule of a [`RuleSet`], as [`super::apply`] reads it.
#[derive(Clone, Copy)]
pub(super) enum RuleRef<'a, const N: usize> {
    Plain(&'a SectorRule<N>),
    Packed(&'a Packed<N>, &'a Head<N>),
}

impl<'a, const N: usize> From<&'a SectorRule<N>> for RuleRef<'a, N> {
    fn from(rule: &'a SectorRule<N>) -> Self {
        Self::Plain(rule)
    }
}

impl<'a, const N: usize> RuleRef<'a, N> {
    pub fn dispatch_policy(self) -> RuleDispatchPolicy {
        match self {
            Self::Plain(rule) => rule.dispatch_policy,
            Self::Packed(_, head) => head.dispatch_policy,
        }
    }

    pub fn case(self) -> &'a Case<N> {
        match self {
            Self::Plain(rule) => &rule.candidate.case,
            Self::Packed(_, head) => &head.case,
        }
    }

    pub fn target(self) -> Integral<N> {
        match self {
            Self::Plain(rule) => rule.candidate.target,
            Self::Packed(_, head) => head.target,
        }
    }

    /// Whether a polynomial of the rule's exception branches or RHS has a
    /// variable map other than `variables`.
    pub fn mismatches(self, variables: &[symbolica::poly::PolyVariable]) -> bool {
        match self {
            Self::Plain(rule) => rule
                .exceptions
                .branches
                .iter()
                .flatten()
                .chain(
                    rule.candidate
                        .rhs
                        .iter()
                        .flat_map(|t| [&t.coefficient.numerator, &t.coefficient.denominator]),
                )
                .any(|p| p.variables().as_slice() != variables),
            Self::Packed(packed, head) => packed
                .polynomials(head)
                .any(|k| packed.variables(k) != variables),
        }
    }

    pub fn branch_count(self) -> usize {
        match self {
            Self::Plain(rule) => rule.exceptions.branches.len(),
            Self::Packed(_, head) => head.branch_count as usize,
        }
    }

    /// The polynomials of exception branch `b`, in order.
    pub fn branch(self, b: usize) -> impl Iterator<Item = Cow<'a, CoefficientPolynomial>> {
        let (first, len) = match self {
            Self::Plain(rule) => (0, rule.exceptions.branches[b].len()),
            Self::Packed(packed, head) => {
                let (first, len) = packed.branches[head.branches as usize + b];
                (first as usize, len as usize)
            }
        };
        (0..len).map(move |i| match self {
            Self::Plain(rule) => Cow::Borrowed(&rule.exceptions.branches[b][i]),
            Self::Packed(packed, _) => Cow::Owned(packed.decode(first + i)),
        })
    }

    pub fn rhs_len(self) -> usize {
        match self {
            Self::Plain(rule) => rule.candidate.rhs.len(),
            Self::Packed(_, head) => head.rhs_len as usize,
        }
    }

    pub fn rhs_integral(self, j: usize) -> Integral<N> {
        match self {
            Self::Plain(rule) => rule.candidate.rhs[j].integral,
            Self::Packed(packed, head) => packed.rhs[head.rhs as usize + j],
        }
    }

    pub fn numerator(self, j: usize) -> Cow<'a, CoefficientPolynomial> {
        match self {
            Self::Plain(rule) => Cow::Borrowed(&rule.candidate.rhs[j].coefficient.numerator),
            Self::Packed(packed, head) => {
                Cow::Owned(packed.decode(head.rhs_polynomials as usize + 2 * j))
            }
        }
    }

    pub fn denominator(self, j: usize) -> Cow<'a, CoefficientPolynomial> {
        match self {
            Self::Plain(rule) => Cow::Borrowed(&rule.candidate.rhs[j].coefficient.denominator),
            Self::Packed(packed, head) => {
                Cow::Owned(packed.decode(head.rhs_polynomials as usize + 2 * j + 1))
            }
        }
    }
}
