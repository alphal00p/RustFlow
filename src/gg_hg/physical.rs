//! Physical root sheets, kinematic chambers and pinned fingerprints of the two
//! Higgs+jet canonical systems, available without loading a system.
//!
//! Coordinates are `s`, `t` and `b = mH^2 / mV^2` in units `mV^2 = 1`, and
//! `u = b - s - t`.
//!
//! **Root sheets.** A registered root is on the sheet opposite to the
//! principal square root exactly when its radicand is `threshold - x` for an
//! invariant `x` that exceeds the threshold, with thresholds `0` and `1` for
//! `s` and `t` and `0`, `1` and `4` for `b` and `u`; every other root is
//! principal. This is the `+i0` convention of the original solver's threshold
//! replacement, which [`super::HiggsJetFormFactors`] enforces on every boundary
//! it projects. For a negative radicand the principal root is `+i sqrt(|R|)`.
//!
//! **Chambers.** A straight real path that meets a zero of a radicand or a
//! letter cannot be transported. [`HiggsJetChamber`] records the signs of `s`,
//! `t`, `u` and of every radicand that is linear in the coordinates: `b` and
//! `4 - b` for both families, and for the nonplanar family also `s - b` and
//! `4 - b + s`, the radicands of its fifth and sixth root. It does not record
//! the other linear letters, `1 - s`, `1 - t`, `1 - b`, `t - b`, `s + t` and
//! `1 - b + s` of both families, `s - b` and `1 - b + t` of the planar family
//! and `1 - u` of the nonplanar one, nor any nonlinear surface, so two points
//! of one chamber can still lie on opposite sides of a letter. Equal chambers are
//! therefore necessary for a straight transport between two points, not
//! sufficient; the transport itself tests every singular surface exactly.
//!
//! The rules are derived from the authenticated `integral-systems.json`, read
//! through [`super::data::get`]: that file must be installed (or found in the
//! data directory) before the first call.
use super::PluginFamilyKind;
use crate::transport_cache::RootSheet;
use crate::{Error, Result};
use serde::Deserialize;
use std::cmp::Ordering;
use std::sync::OnceLock;
use symbolica::prelude::*;

/// Mathematical fingerprint of the planar system (48 masters), as returned by
/// [`super::HiggsJetIntegralSystem::mathematical_fingerprint`] for the
/// authenticated data of this build. It identifies the equations, the ordered
/// basis map, the normalization and the root-sheet convention, independently
/// of the build, backend and symbol namespace.
pub const PLANAR_MATHEMATICAL_FINGERPRINT: &str =
    "b77f8d97fadc07001ebf3cd87e68ed5338b40a4b0d58fb06a8636956fbd87dc8";

/// Mathematical fingerprint of the nonplanar system (61 masters); see
/// [`PLANAR_MATHEMATICAL_FINGERPRINT`].
pub const NONPLANAR_MATHEMATICAL_FINGERPRINT: &str =
    "ab5364501a91e2e7c0960f2f8b84fe14f039321153145e62e55c75ecc4521958";

/// One registered square root of a Higgs+jet canonical system.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct RegisteredRoot {
    /// Name of the root generator in the data, for example `root6`.
    pub name: String,
    /// Its radicand as written in the data, a polynomial in `s`, `t` and `b`.
    pub radicand: String,
}

/// Signs that label the real kinematic cell of a point of one family. The
/// other linear letters (`1 - s`, `1 - t`, `1 - b`, `t - b`, `s + t`,
/// `1 - b + s`; planar `s - b`, `1 - b + t`; nonplanar `1 - u`) and the
/// nonlinear surfaces are not recorded, so equal chambers are necessary for a
/// straight transport, not sufficient.
///
/// Every recorded sign is [`Ordering::Less`] or [`Ordering::Greater`]: a point
/// on one of these surfaces has no chamber. The two nonplanar signs are
/// `None` for the planar family.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct HiggsJetChamber {
    /// Family the point belongs to.
    pub family: PluginFamilyKind,
    /// Sign of `s`.
    pub s: Ordering,
    /// Sign of `t`.
    pub t: Ordering,
    /// Sign of `u = b - s - t`.
    pub u: Ordering,
    /// Sign of `b`, the radicand of `root2` up to its sign.
    pub b: Ordering,
    /// Sign of `4 - b`, the radicand of `root1`.
    pub four_minus_b: Ordering,
    /// Nonplanar family only: sign of `s - b`, the radicand of `root5`.
    pub s_minus_b: Option<Ordering>,
    /// Nonplanar family only: sign of `4 - b + s`, the radicand of `root6`.
    /// For a physical point below the threshold `b < 4` it is positive in the
    /// second crossing `(s, t, b)`, and in the crossings `(u, t, b)` and
    /// `(t, s, b)` it changes where `|u|` or `|t|` equals `4 mV^2 - mH^2`.
    pub four_minus_b_plus_s: Option<Ordering>,
}

impl HiggsJetChamber {
    /// Classify the exact point `(s, t, b)` of `family`.
    ///
    /// Fails with [`Error::Unsupported`] when the point lies on one of the
    /// surfaces that separate chambers.
    pub fn of(family: PluginFamilyKind, s: &Rational, t: &Rational, b: &Rational) -> Result<Self> {
        let sign = |name: &str, value: Rational| {
            let zero = Rational::zero();
            match value.cmp(&zero) {
                Ordering::Equal => Err(Error::Unsupported(format!(
                    "the Higgs-jet point (s, t, b) = ({s}, {t}, {b}) lies on the surface {name} = 0, which separates chambers"
                ))),
                ordering => Ok(ordering),
            }
        };
        let four = Rational::from(4);
        let nonplanar = family == PluginFamilyKind::Nonplanar;
        Ok(Self {
            family,
            s: sign("s", s.clone())?,
            t: sign("t", t.clone())?,
            u: sign("u = b - s - t", &(b - s) - t)?,
            b: sign("b", b.clone())?,
            four_minus_b: sign("4 - b", &four - b)?,
            s_minus_b: nonplanar.then(|| sign("s - b", s - b)).transpose()?,
            four_minus_b_plus_s: nonplanar
                .then(|| sign("4 - b + s", &(&four - b) + s))
                .transpose()?,
        })
    }
}

/// An invariant of the root-sheet rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Invariant {
    S,
    T,
    B,
    U,
}

impl Invariant {
    const ALL: [(Self, &'static [i64]); 4] = [
        (Self::S, &[0, 1]),
        (Self::T, &[0, 1]),
        (Self::B, &[0, 1, 4]),
        (Self::U, &[0, 1, 4]),
    ];

    fn value(self, s: &Rational, t: &Rational, b: &Rational) -> Rational {
        match self {
            Self::S => s.clone(),
            Self::T => t.clone(),
            Self::B => b.clone(),
            Self::U => &(b - s) - t,
        }
    }

    /// `threshold - x` as an exact polynomial in `(s, t, b)`.
    fn complement(self, threshold: i64) -> ExactPolynomial {
        let mut terms = vec![(Rational::from(threshold), [0, 0, 0])];
        let one = Rational::one();
        let minus = -Rational::one();
        match self {
            Self::S => terms.push((minus, [1, 0, 0])),
            Self::T => terms.push((minus, [0, 1, 0])),
            Self::B => terms.push((minus, [0, 0, 1])),
            Self::U => {
                terms.push((minus, [0, 0, 1]));
                terms.push((one.clone(), [1, 0, 0]));
                terms.push((one, [0, 1, 0]));
            }
        }
        ExactPolynomial::new(terms)
    }
}

/// A polynomial in `(s, t, b)` with exact rational coefficients, in a
/// canonical order without zero terms.
#[derive(Clone, Debug, PartialEq)]
struct ExactPolynomial(Vec<(Rational, [u16; 3])>);

impl ExactPolynomial {
    fn new(terms: Vec<(Rational, [u16; 3])>) -> Self {
        let mut merged = std::collections::BTreeMap::<[u16; 3], Rational>::new();
        for (coefficient, exponents) in terms {
            let entry = merged.entry(exponents).or_insert_with(Rational::zero);
            *entry = &*entry + &coefficient;
        }
        Self(
            merged
                .into_iter()
                .filter(|(_, c)| !c.is_zero())
                .map(|(e, c)| (c, e))
                .collect(),
        )
    }

    fn value(&self, point: [&Rational; 3]) -> Rational {
        let mut sum = Rational::zero();
        for (coefficient, exponents) in &self.0 {
            let mut term = coefficient.clone();
            for (x, &e) in point.iter().zip(exponents) {
                for _ in 0..e {
                    term = &term * *x;
                }
            }
            sum = &sum + &term;
        }
        sum
    }
}

/// The registered roots of one family with their exact radicands and the
/// invariant and threshold of the root-sheet rule, if any.
struct FamilyRules {
    roots: Vec<RegisteredRoot>,
    radicands: Vec<ExactPolynomial>,
    thresholds: Vec<Option<(Invariant, i64)>>,
}

#[derive(Deserialize)]
struct Systems {
    schema: String,
    systems: Vec<System>,
}
#[derive(Deserialize)]
struct System {
    family: String,
    coordinate_names: Vec<String>,
    roots: Vec<Root>,
}
#[derive(Deserialize)]
struct Root {
    name: String,
    radicand: String,
}

const RULES_NAMESPACE: &str = "symbolica_amflow_gg_hg_physical";

fn parse_polynomial(text: &str) -> Result<ExactPolynomial> {
    let atom = Atom::parse(text, RULES_NAMESPACE.to_owned(), Default::default())
        .map_err(|e| Error::InvalidInput(format!("Higgs-jet radicand `{text}`: {e}")))?;
    let polynomial: MultivariatePolynomial<symbolica::domains::rational::RationalField, u16> =
        atom.to_polynomial(&Q, None);
    let coordinates = ["s", "t", "b"].map(|name| {
        match Atom::parse(name, RULES_NAMESPACE.to_owned(), Default::default())
            .expect("coordinate name")
            .as_view()
        {
            AtomView::Var(v) => v.get_symbol(),
            _ => unreachable!("a coordinate name is a symbol"),
        }
    });
    let slots = polynomial
        .get_vars_ref()
        .iter()
        .map(|variable| match variable {
            PolyVariable::Symbol(symbol) => {
                let symbol: Symbol = symbol.clone();
                coordinates
                    .iter()
                    .position(|c| *c == symbol)
                    .ok_or_else(|| {
                        Error::InvalidInput(format!(
                            "Higgs-jet radicand `{text}` is not a polynomial in s, t and b"
                        ))
                    })
            }
            _ => Err(Error::InvalidInput(format!(
                "Higgs-jet radicand `{text}` is not a polynomial in s, t and b"
            ))),
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(ExactPolynomial::new(
        polynomial
            .into_iter()
            .map(|monomial| {
                let mut exponents = [0_u16; 3];
                for (&slot, &e) in slots.iter().zip(monomial.exponents) {
                    exponents[slot] += e;
                }
                (monomial.coefficient.clone(), exponents)
            })
            .collect(),
    ))
}

fn build(kind: PluginFamilyKind) -> Result<FamilyRules> {
    let document: Systems = serde_json::from_str(&super::data::get("integral-systems.json")?)
        .map_err(|e| Error::InvalidInput(format!("Higgs-jet system data: {e}")))?;
    if document.schema != "higgs-jet-integral-systems-v1" {
        return Err(Error::InvalidInput(
            "incompatible Higgs-jet system data".into(),
        ));
    }
    let system = document
        .systems
        .into_iter()
        .find(|s| s.family == kind.id())
        .ok_or_else(|| Error::InvalidInput("missing canonical system".into()))?;
    if system.coordinate_names != ["s", "t", "b"] {
        return Err(Error::InvalidInput(
            "Higgs-jet system coordinates must be s, t, b".into(),
        ));
    }
    let mut rules = FamilyRules {
        roots: Vec::new(),
        radicands: Vec::new(),
        thresholds: Vec::new(),
    };
    for root in system.roots {
        let radicand = parse_polynomial(&root.radicand)?;
        let mut threshold = None;
        for (invariant, thresholds) in Invariant::ALL {
            for &value in thresholds {
                if radicand == invariant.complement(value) {
                    threshold = Some((invariant, value));
                }
            }
        }
        rules.roots.push(RegisteredRoot {
            name: root.name,
            radicand: root.radicand,
        });
        rules.radicands.push(radicand);
        rules.thresholds.push(threshold);
    }
    Ok(rules)
}

/// The rules of `kind`, derived once from the authenticated system data. The
/// data cannot change after authentication, so the derived rules are cached;
/// a failure (for example data not yet installed) is not.
fn rules(kind: PluginFamilyKind) -> Result<&'static FamilyRules> {
    static RULES: [OnceLock<FamilyRules>; 2] = [OnceLock::new(), OnceLock::new()];
    let cell = &RULES[match kind {
        PluginFamilyKind::Planar => 0,
        PluginFamilyKind::Nonplanar => 1,
    }];
    if let Some(rules) = cell.get() {
        return Ok(rules);
    }
    let built = build(kind)?;
    Ok(cell.get_or_init(|| built))
}

impl PluginFamilyKind {
    /// The pinned mathematical fingerprint of this family's canonical system,
    /// [`PLANAR_MATHEMATICAL_FINGERPRINT`] or
    /// [`NONPLANAR_MATHEMATICAL_FINGERPRINT`].
    pub fn mathematical_fingerprint(self) -> &'static str {
        match self {
            Self::Planar => PLANAR_MATHEMATICAL_FINGERPRINT,
            Self::Nonplanar => NONPLANAR_MATHEMATICAL_FINGERPRINT,
        }
    }

    /// The registered square roots of this family's canonical system, in the
    /// order of its root generators, read from the authenticated data without
    /// loading the system. The data file `integral-systems.json` is read
    /// through [`crate::gg_hg::data::get`] and must be installed (or found in
    /// the data directory) before the first call.
    pub fn registered_roots(self) -> Result<Vec<RegisteredRoot>> {
        Ok(rules(self)?.roots.clone())
    }

    /// The physical root sheets of this family at the exact point `(s, t, b)`,
    /// in the order of [`Self::registered_roots`], with `u = b - s - t` and
    /// coordinates in units `mV^2 = 1`.
    ///
    /// A root is on the sheet opposite to the principal square root exactly
    /// when its radicand is `threshold - x` for an invariant `x` that exceeds
    /// the threshold, with thresholds `0` and `1` for `s` and `t` and `0`, `1`
    /// and `4` for `b` and `u`; every other root is principal (for a negative
    /// radicand the principal root is `+i sqrt(|R|)`). This is the `+i0`
    /// convention of the original solver's threshold replacement, which
    /// [`crate::gg_hg::HiggsJetFormFactors`] enforces on every boundary it
    /// projects.
    ///
    /// The rule is derived from `integral-systems.json`, read through
    /// [`crate::gg_hg::data::get`], which must be installed (or found in the
    /// data directory) before the first call. Fails with
    /// [`Error::Unsupported`] when a radicand vanishes at the point, where no
    /// sheet is defined.
    pub fn physical_root_sheets(
        self,
        s: &Rational,
        t: &Rational,
        b: &Rational,
    ) -> Result<Vec<RootSheet>> {
        let rules = rules(self)?;
        rules
            .roots
            .iter()
            .zip(&rules.radicands)
            .zip(&rules.thresholds)
            .map(|((root, radicand), threshold)| {
                if radicand.value([s, t, b]).is_zero() {
                    return Err(Error::Unsupported(format!(
                        "the Higgs-jet point (s, t, b) = ({s}, {t}, {b}) is a branch point of {} of the {} system",
                        root.name,
                        self.id()
                    )));
                }
                Ok(match threshold {
                    Some((invariant, value))
                        if invariant.value(s, t, b) > Rational::from(*value) =>
                    {
                        RootSheet::Opposite
                    }
                    _ => RootSheet::Principal,
                })
            })
            .collect()
    }

    /// The chamber of the exact point `(s, t, b)` of this family; see
    /// [`HiggsJetChamber::of`].
    pub fn chamber(self, s: &Rational, t: &Rational, b: &Rational) -> Result<HiggsJetChamber> {
        HiggsJetChamber::of(self, s, t, b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rules_follow_the_radicands_of_the_data() -> Result<()> {
        let r = |n: i64, d: i64| Rational::from((n, d));
        let planar = rules(PluginFamilyKind::Planar)?;
        assert_eq!(
            planar.thresholds,
            [Some((Invariant::B, 4)), Some((Invariant::B, 0))]
        );
        let nonplanar = rules(PluginFamilyKind::Nonplanar)?;
        assert_eq!(
            nonplanar.thresholds,
            [
                Some((Invariant::B, 4)),
                Some((Invariant::B, 0)),
                Some((Invariant::U, 0)),
                None,
                None,
                None,
                Some((Invariant::T, 0)),
                None
            ]
        );
        // root4^2 = b (4 - b) (b - s - t) + 4 s t, evaluated exactly.
        let (s, t, b) = (r(7, 3), r(-11, 5), r(9, 2));
        let expected = &(&(&b * &(&r(4, 1) - &b)) * &(&(&b - &s) - &t)) + &(&r(4, 1) * &(&s * &t));
        assert_eq!(nonplanar.radicands[3].value([&s, &t, &b]), expected);
        // Linear radicands of the chamber: 4 - b + s is root6, s - b root5.
        assert_eq!(
            nonplanar.radicands[5],
            ExactPolynomial::new(vec![
                (r(4, 1), [0, 0, 0]),
                (r(-1, 1), [0, 0, 1]),
                (r(1, 1), [1, 0, 0])
            ])
        );
        assert_eq!(
            nonplanar.radicands[4],
            ExactPolynomial::new(vec![(r(-1, 1), [0, 0, 1]), (r(1, 1), [1, 0, 0])])
        );
        // Every linear radicand is, up to its sign, one of the linear forms
        // whose signs the chamber records, and every such form beyond s, t
        // and u is a radicand.
        let form = |terms: &[(i64, [u16; 3])]| {
            ExactPolynomial::new(terms.iter().map(|&(c, e)| (r(c, 1), e)).collect())
        };
        let s_form = form(&[(1, [1, 0, 0])]);
        let t_form = form(&[(1, [0, 1, 0])]);
        let u_form = form(&[(1, [0, 0, 1]), (-1, [1, 0, 0]), (-1, [0, 1, 0])]);
        let b_form = form(&[(1, [0, 0, 1])]);
        let four_minus_b = form(&[(4, [0, 0, 0]), (-1, [0, 0, 1])]);
        let s_minus_b = form(&[(1, [1, 0, 0]), (-1, [0, 0, 1])]);
        let four_minus_b_plus_s = form(&[(4, [0, 0, 0]), (-1, [0, 0, 1]), (1, [1, 0, 0])]);
        let negated = |p: &ExactPolynomial| {
            ExactPolynomial::new(p.0.iter().map(|(c, e)| (-c.clone(), *e)).collect())
        };
        for (family, rules, chamber) in [
            (
                "planar",
                planar,
                vec![&s_form, &t_form, &u_form, &b_form, &four_minus_b],
            ),
            (
                "nonplanar",
                nonplanar,
                vec![
                    &s_form,
                    &t_form,
                    &u_form,
                    &b_form,
                    &four_minus_b,
                    &s_minus_b,
                    &four_minus_b_plus_s,
                ],
            ),
        ] {
            let linear = rules
                .radicands
                .iter()
                .filter(|p| p.0.iter().all(|(_, e)| e.iter().sum::<u16>() <= 1))
                .collect::<Vec<_>>();
            for radicand in &linear {
                assert!(
                    chamber
                        .iter()
                        .any(|f| *f == *radicand || **f == negated(radicand)),
                    "{family}: linear radicand {radicand:?} is not a chamber surface"
                );
            }
            for f in &chamber[3..] {
                assert!(
                    linear.iter().any(|p| *p == *f || **p == negated(f)),
                    "{family}: chamber surface {f:?} is not a radicand"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn linear_letters_beyond_the_chamber_are_the_documented_ones() {
        // The module documentation lists the linear letters that a chamber
        // does not record; this pins that list to the data.
        use crate::gg_hg::HiggsJetIntegralSystem;
        for (kind, expected) in [
            (
                PluginFamilyKind::Planar,
                &[
                    "-1+b", "-1+s", "-1+t", "-4+b", "1+s-b", "1+t-b", "b", "s", "s+t", "s+t-b",
                    "s-b", "t", "t-b",
                ][..],
            ),
            (
                PluginFamilyKind::Nonplanar,
                &[
                    "-1+b", "-1+s", "-1+t", "-4+b", "1+s+t-b", "1+s-b", "4+s-b", "b", "s", "s+t",
                    "s+t-b", "s-b", "t", "t-b",
                ][..],
            ),
        ] {
            let system = HiggsJetIntegralSystem::load(kind, "gg_hg_physical_letters").unwrap();
            let roots = system
                .roots()
                .iter()
                .map(|root| root.symbol)
                .collect::<Vec<_>>();
            let mut linear = std::collections::BTreeSet::new();
            for letter in system.canonical_system().letters() {
                let fraction = letter.to_rational_polynomial::<_, _, u16>(&Q, &Z, None);
                for part in [&fraction.numerator, &fraction.denominator] {
                    for (factor, _) in part.factor() {
                        let in_roots = factor.get_vars_ref().iter().zip(0..).any(|(v, i)| {
                            matches!(v, PolyVariable::Symbol(s) if roots.contains(s))
                                && factor.into_iter().any(|m| m.exponents[i] > 0)
                        });
                        let degree = factor
                            .into_iter()
                            .map(|m| m.exponents.iter().map(|&e| u32::from(e)).sum::<u32>())
                            .max()
                            .unwrap_or(0);
                        if degree == 1 && !in_roots {
                            // Canonical strings: Display may add terminal colours.
                            linear.insert(factor.to_expression().to_canonical_string());
                        }
                    }
                }
            }
            let expected = expected
                .iter()
                .map(|s| {
                    Atom::parse(s, "gg_hg_physical_letters".to_owned(), Default::default())
                        .unwrap()
                        .to_canonical_string()
                })
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(linear, expected, "{kind:?}");
        }
    }
}
