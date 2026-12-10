//! Exact exponent offsets for boundary planning and matching.
//!
//! Planning and matching compare every candidate power of a component with
//! every region power and every Frobenius exponent. The question asked is
//! always whether `scale·(a − b)` is an integer, read from
//! `(scale·(a − b)).together().cancel()`. Region powers and lifted Frobenius
//! exponents are affine, `c + Σ s_v·v` with rational `c` and `s_v`, and for
//! two such expressions that normal form is the integer `scale·(c_a − c_b)`
//! exactly when every slope agrees and the scaled difference of the constants
//! is an integer; otherwise it is a nonconstant expression or a fraction,
//! neither of which reads as an integer. [`Exponents`] answers affine pairs by
//! rational arithmetic and every other pair by the symbolic computation, so
//! its answers are those of the symbolic normal form for every input.
use super::ExponentOffsets;
use std::collections::HashMap;
use symbolica::prelude::*;

/// An exact affine expression `constant + Σ slope·symbol`. Slopes are
/// nonzero and sorted by symbol, so equal expressions compare equal.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Affine {
    constant: Rational,
    slopes: Vec<(Symbol, Rational)>,
}

impl Affine {
    fn constant(constant: Rational) -> Self {
        Self {
            constant,
            slopes: Vec::new(),
        }
    }

    /// Read an expression built from real rational numbers and symbols by
    /// sums and products with at most one nonconstant factor, or `None`.
    pub(super) fn parse(view: AtomView<'_>) -> Option<Self> {
        match view {
            AtomView::Num(n) => match n.get_coeff_view().to_owned() {
                Coefficient::Complex(c) if c.im.is_zero() => Some(Self::constant(c.re)),
                _ => None,
            },
            AtomView::Var(v) => Some(Self {
                constant: Rational::zero(),
                slopes: vec![(v.get_symbol(), Rational::one())],
            }),
            AtomView::Add(add) => {
                let mut sum = Self::constant(Rational::zero());
                for term in add.iter() {
                    sum.add_assign(&Self::parse(term)?);
                }
                Some(sum)
            }
            AtomView::Mul(mul) => {
                let mut factor = Rational::one();
                let mut affine: Option<Self> = None;
                for term in mul.iter() {
                    let term = Self::parse(term)?;
                    if term.slopes.is_empty() {
                        factor = &factor * &term.constant;
                    } else if affine.is_none() {
                        affine = Some(term);
                    } else {
                        return None;
                    }
                }
                Some(match affine {
                    Some(mut affine) => {
                        affine.scale(&factor);
                        affine
                    }
                    None => Self::constant(factor),
                })
            }
            _ => None,
        }
    }

    fn add_assign(&mut self, other: &Self) {
        self.constant = &self.constant + &other.constant;
        for (symbol, slope) in &other.slopes {
            match self.slopes.binary_search_by(|(s, _)| s.cmp(symbol)) {
                Ok(index) => {
                    let sum = &self.slopes[index].1 + slope;
                    if sum.is_zero() {
                        self.slopes.remove(index);
                    } else {
                        self.slopes[index].1 = sum;
                    }
                }
                Err(index) => {
                    if !slope.is_zero() {
                        self.slopes.insert(index, (*symbol, slope.clone()));
                    }
                }
            }
        }
    }

    fn scale(&mut self, factor: &Rational) {
        if factor.is_zero() {
            self.slopes.clear();
        }
        self.constant = &self.constant * factor;
        for (_, slope) in &mut self.slopes {
            *slope = &*slope * factor;
        }
    }

    /// `scale·(self − other)` if it is an integer.
    pub(super) fn offset(&self, other: &Self, scale: u8) -> Option<i128> {
        if self.slopes != other.slopes {
            return None;
        }
        let delta = &(&self.constant - &other.constant) * &Rational::from(i64::from(scale));
        if !delta.is_integer() {
            return None;
        }
        i128::try_from(delta.numerator()).ok()
    }
}

/// Interned exponents with their affine forms, the canonical shifted powers
/// `(e + k).together().cancel()` and the integer offsets between them. Local
/// to one plan or match, so its size is that of the exponents it reads.
#[derive(Default)]
pub(super) struct Exponents {
    ids: HashMap<Atom, usize>,
    atoms: Vec<Atom>,
    affine: Vec<Option<Affine>>,
    shifted: HashMap<(usize, usize), usize>,
    whole: ExponentOffsets<1>,
    half: ExponentOffsets<2>,
}

impl Exponents {
    /// The identity of `atom`, compared structurally like the atom itself.
    pub(super) fn id(&mut self, atom: &Atom) -> usize {
        if let Some(&id) = self.ids.get(atom) {
            return id;
        }
        let id = self.atoms.len();
        self.affine.push(Affine::parse(atom.as_view()));
        self.atoms.push(atom.clone());
        self.ids.insert(atom.clone(), id);
        id
    }

    pub(super) fn atom(&self, id: usize) -> &Atom {
        &self.atoms[id]
    }

    /// The identity of `(exponent + k).together().cancel()`, normalised once
    /// per exponent and order.
    pub(super) fn shifted(&mut self, exponent: usize, k: usize) -> usize {
        if let Some(&id) = self.shifted.get(&(exponent, k)) {
            return id;
        }
        let atom = (&self.atoms[exponent] + Atom::num(k as i64))
            .together()
            .cancel();
        let id = self.id(&atom);
        self.shifted.insert((exponent, k), id);
        id
    }

    /// `(SCALE·(a − b)).together().cancel()` read as an integer.
    fn get<const SCALE: u8>(&mut self, a: usize, b: usize) -> Option<i128> {
        if let (Some(x), Some(y)) = (&self.affine[a], &self.affine[b]) {
            return x.offset(y, SCALE);
        }
        if SCALE == 1 {
            self.whole.get(&self.atoms[a], &self.atoms[b])
        } else {
            debug_assert_eq!(SCALE, 2);
            self.half.get(&self.atoms[a], &self.atoms[b])
        }
    }

    /// The integer `a − b`, if it fits an `i64`.
    pub(super) fn signed(&mut self, a: usize, b: usize) -> Option<i64> {
        i64::try_from(self.get::<1>(a, b)?).ok()
    }

    /// The nonnegative integer `a − b`.
    pub(super) fn index(&mut self, a: usize, b: usize) -> Option<usize> {
        usize::try_from(self.get::<1>(a, b)?).ok()
    }

    /// The integer `2·(a − b)`, if it fits an `i64`.
    pub(super) fn half_signed(&mut self, a: usize, b: usize) -> Option<i64> {
        i64::try_from(self.get::<2>(a, b)?).ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The symbolic offset of the planner before affine arithmetic.
    fn symbolic(a: &Atom, b: &Atom, scale: u8) -> Option<i128> {
        let delta = a - b;
        let scaled = if scale == 1 {
            delta
        } else {
            Atom::num(scale as i64) * delta
        };
        scaled.together().cancel().to_string().parse().ok()
    }

    fn atoms() -> Vec<Atom> {
        let mut atoms = [
            "0",
            "1",
            "-3",
            "1/2",
            "-7/2",
            "5/3",
            "affine_e",
            "-affine_e",
            "2*affine_e",
            "1/2 - 2*affine_e",
            "3/2 + affine_e",
            "(3 + 2*affine_e)/2",
            "-3*affine_e + 1/2",
            "affine_e + affine_f",
            "affine_f + affine_e + 1",
            "2*(affine_e - 1/4)",
            "(affine_e^2 - 1)/(affine_e - 1)",
            "affine_e^2",
            "affine_e*affine_f",
            "1/affine_e",
            // No float: it is not affine (see the parse test), and its
            // symbolic offset has no exact normal form either.
            "9223372036854775808",
            "-9223372036854775809",
            "170141183460469231731687303715884105727",
            "340282366920938463463374607431768211456",
        ]
        .iter()
        .map(|s| parse!(s))
        .collect::<Vec<_>>();
        // Lifted Frobenius exponents and the shifted powers built from them.
        let e = Atom::var(symbol!("affine_e"));
        for base in [(-5, 2), (0, 1), (7, 2)] {
            for slope in [-3, 0, 2] {
                let lifted = Atom::num(base) + Atom::num(slope) * &e;
                for k in [0, 1, 4] {
                    atoms.push((&lifted + Atom::num(k)).together().cancel());
                }
                atoms.push(lifted);
            }
        }
        atoms
    }

    #[test]
    fn affine_offsets_equal_the_symbolic_normal_form() {
        let atoms = atoms();
        let mut exponents = Exponents::default();
        let ids = atoms.iter().map(|a| exponents.id(a)).collect::<Vec<_>>();
        let mut affine = 0;
        for (a, &x) in atoms.iter().zip(&ids) {
            for (b, &y) in atoms.iter().zip(&ids) {
                if exponents.affine[x].is_some() && exponents.affine[y].is_some() {
                    affine += 1;
                }
                for scale in [1, 2] {
                    let expected = symbolic(a, b, scale);
                    let actual = if scale == 1 {
                        exponents.get::<1>(x, y)
                    } else {
                        exponents.get::<2>(x, y)
                    };
                    assert_eq!(actual, expected, "{scale}·(({a}) − ({b}))");
                }
                assert_eq!(
                    exponents.signed(x, y),
                    symbolic(a, b, 1).and_then(|v| i64::try_from(v).ok())
                );
                assert_eq!(
                    exponents.index(x, y),
                    symbolic(a, b, 1).and_then(|v| usize::try_from(v).ok())
                );
                assert_eq!(
                    exponents.half_signed(x, y),
                    symbolic(a, b, 2).and_then(|v| i64::try_from(v).ok())
                );
            }
        }
        // Most pairs take the rational path; the rest keep the symbolic one.
        assert!(affine > atoms.len() * atoms.len() / 2);
    }

    #[test]
    fn parse_reads_only_affine_expressions() {
        let e = symbol!("affine_e");
        let f = symbol!("affine_f");
        let read = |s: &str| Affine::parse(parse!(s).as_view());
        assert_eq!(
            read("(3 + 2*affine_e)/2"),
            Some(Affine {
                constant: Rational::from((3, 2)),
                slopes: vec![(e, Rational::one())],
            })
        );
        let mut expected = Affine {
            constant: Rational::from(-1),
            slopes: vec![(e, Rational::from(2)), (f, Rational::from((-1, 3)))],
        };
        expected.slopes.sort_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(read("2*affine_e - affine_f/3 - 1"), Some(expected));
        assert_eq!(
            read("affine_e - affine_e + 2"),
            Some(Affine::constant(Rational::from(2)))
        );
        for nonaffine in [
            "affine_e^2",
            "affine_e*affine_f",
            "1/affine_e",
            "1.5",
            "sqrt(2)",
            "(affine_e^2 - 1)/(affine_e - 1)",
        ] {
            assert_eq!(read(nonaffine), None, "{nonaffine}");
        }
    }

    #[test]
    fn shifted_powers_are_the_normalised_sums() {
        let mut exponents = Exponents::default();
        for exponent in atoms() {
            let id = exponents.id(&exponent);
            for k in [0, 1, 3, 17] {
                let shifted = exponents.shifted(id, k);
                assert_eq!(
                    exponents.atom(shifted),
                    &(&exponent + Atom::num(k as i64)).together().cancel()
                );
                // Equal atoms share one identity.
                assert_eq!(exponents.id(&exponents.atom(shifted).clone()), shifted);
            }
        }
    }
}

#[cfg(test)]
#[path = "exponent_adversarial_tests.rs"]
mod adversarial_tests;
