//! Finite-field support of a raw build's search frontier.
//!
//! A raw symbolic build next searches the terminal integrals whose
//! coefficients in its targets do not vanish on the builder's regulator
//! fiber. The exact frontier expansion computes those coefficients as
//! rational functions only to read off which ones are nonzero, and the raw
//! graph keeps none of them. Here the same dependency graph is evaluated at
//! pseudo-random points modulo word primes instead, with the regulator pinned
//! to the image of its fiber value and pseudo-random root weights.
//!
//! A nonzero image proves a nonzero coefficient, so the support never
//! contains an integral the exact expansion would drop. A zero image can hide
//! a nonzero coefficient only if every evaluated prime divides it at its
//! point, which has negligible probability. Such an integral would merely not
//! be searched yet: every replay checks that each surviving leaf is a searched
//! integral and reports an unsearched one, and the family's graph is then
//! extended by an exact search. The support thus only steers which integrals
//! are searched; no reduction is ever accepted on its evidence.
use crate::{CancellationToken, Integral, Result, reduction::LinearCombination};
use ahash::HashMap;
use std::collections::{BTreeMap, BTreeSet};
use symbolica::{domains::finite_field::ToFiniteField, prelude::*};

const PRIMES: [u64; 3] = [2_147_483_647, 1_000_000_007, 1_000_000_009];
/// Images whose supports are united. Each must be regular at its point.
const IMAGES: usize = 2;
const MAX_POWER: u64 = 1 << 16;

type Residue = <Zp64 as Set>::Element;

/// Why an image is not available at a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Skip {
    /// A denominator vanishes at the point; another prime may be regular.
    Singular,
    /// The coefficients are not rational functions of plain symbols.
    Unsupported,
}

struct Point {
    field: Zp64,
    prime: u64,
    symbols: HashMap<Symbol, Residue>,
}

/// A pseudo-random nonzero residue, reproducible from its inputs.
fn draw(field: &Zp64, prime: u64, tag: &[u8], data: &[u8]) -> Residue {
    let mut hash = blake3::Hasher::new();
    hash.update(b"rustflow-raw-support-v1");
    hash.update(&prime.to_le_bytes());
    hash.update(tag);
    hash.update(data);
    let bytes = hash.finalize();
    let value = u64::from_le_bytes(bytes.as_bytes()[..8].try_into().unwrap());
    field.to_element(value % (prime - 1) + 1)
}

impl Point {
    fn new(prime: u64, pinned: (Symbol, &Rational)) -> std::result::Result<Self, Skip> {
        let field = Zp64::new(prime);
        let value = rational(&field, pinned.1)?;
        let mut symbols = HashMap::default();
        symbols.insert(pinned.0, value);
        Ok(Self {
            field,
            prime,
            symbols,
        })
    }

    fn coordinate(&mut self, symbol: Symbol) -> std::result::Result<Residue, Skip> {
        if let Some(value) = self.symbols.get(&symbol) {
            return Ok(*value);
        }
        if symbol.is_builtin() || symbol.get_evaluation_info().is_some() {
            return Err(Skip::Unsupported);
        }
        let value = draw(
            &self.field,
            self.prime,
            b"symbol",
            symbol.get_name().as_bytes(),
        );
        self.symbols.insert(symbol, value);
        Ok(value)
    }

    fn eval(&mut self, atom: AtomView<'_>) -> std::result::Result<Residue, Skip> {
        Ok(match atom {
            AtomView::Num(_) => rational(&self.field, &literal(atom)?)?,
            AtomView::Var(var) => self.coordinate(var.get_symbol())?,
            AtomView::Add(add) => {
                let mut sum = self.field.zero();
                for term in add.iter() {
                    let term = self.eval(term)?;
                    sum = self.field.add(&sum, &term);
                }
                sum
            }
            AtomView::Mul(mul) => {
                let mut product = self.field.one();
                for factor in mul.iter() {
                    let factor = self.eval(factor)?;
                    product = self.field.mul(&product, &factor);
                }
                product
            }
            AtomView::Pow(pow) => {
                let (base, exponent) = pow.get_base_exp();
                let exponent = literal(exponent)?;
                if !exponent.is_integer() {
                    return Err(Skip::Unsupported);
                }
                let exponent = exponent.numerator_ref().to_i64().ok_or(Skip::Unsupported)?;
                if exponent.unsigned_abs() > MAX_POWER {
                    return Err(Skip::Unsupported);
                }
                let mut base = self.eval(base)?;
                if exponent < 0 {
                    base = self.field.try_inv(&base).ok_or(Skip::Singular)?;
                }
                self.field.pow(&base, exponent.unsigned_abs())
            }
            AtomView::Fun(_) => return Err(Skip::Unsupported),
        })
    }
}

fn literal(atom: AtomView<'_>) -> std::result::Result<Rational, Skip> {
    if let AtomView::Num(num) = atom
        && let Coefficient::Complex(value) = num.get_coeff_view().to_owned()
        && value.im.is_zero()
    {
        return Ok(value.re);
    }
    Err(Skip::Unsupported)
}

fn rational(field: &Zp64, value: &Rational) -> std::result::Result<Residue, Skip> {
    let numerator = value.numerator_ref().to_finite_field(field);
    if value.is_integer() {
        return Ok(numerator);
    }
    let denominator = value.denominator_ref().to_finite_field(field);
    let inverse = field.try_inv(&denominator).ok_or(Skip::Singular)?;
    Ok(field.mul(&numerator, &inverse))
}

/// The retained terminals with a nonzero image of a random combination of
/// the roots' coefficients at one point.
fn image(
    rules: &BTreeMap<Integral, LinearCombination>,
    order: &[Integral],
    ids: &HashMap<&Integral, usize>,
    roots: &[Integral],
    point: &mut Point,
    cancellation: &CancellationToken,
) -> Result<std::result::Result<Vec<bool>, Skip>> {
    let field = point.field.clone();
    let mut row = vec![field.zero(); ids.len()];
    for (index, root) in roots.iter().enumerate() {
        if let Some(&id) = ids.get(root) {
            let weight = draw(&field, point.prime, b"root", &(index as u64).to_le_bytes());
            row[id] = field.add(&row[id], &weight);
        }
    }
    // `order` lists children before parents: visit parents first, pushing
    // each nonzero row entry through its rule into the retained children.
    let mut visited = 0usize;
    for node in order.iter().rev() {
        let Some(&id) = ids.get(node) else {
            continue;
        };
        if field.is_zero(&row[id]) {
            continue;
        }
        let Some(terms) = rules.get(node) else {
            continue;
        };
        let weight = row[id];
        for (child, coefficient) in terms {
            visited += 1;
            if visited & 1023 == 0 {
                cancellation.check()?;
            }
            let Some(&child) = ids.get(child) else {
                continue;
            };
            let value = match point.eval(coefficient.as_view()) {
                Ok(value) => value,
                Err(skip) => return Ok(Err(skip)),
            };
            let product = field.mul(&weight, &value);
            row[child] = field.add(&row[child], &product);
        }
    }
    Ok(Ok(row.iter().map(|value| !field.is_zero(value)).collect()))
}

/// The support of the roots' expansion over the retained terminals of
/// `order` (children before parents) on the fiber `pinned`, from the united
/// images at [`IMAGES`] regular points, or why it is not available.
pub(super) fn raw_support(
    rules: &BTreeMap<Integral, LinearCombination>,
    order: &[Integral],
    retained: &BTreeSet<Integral>,
    roots: &[Integral],
    pinned: (Symbol, &Rational),
    cancellation: &CancellationToken,
) -> Result<std::result::Result<BTreeSet<Integral>, Skip>> {
    let mut ids = HashMap::default();
    let mut nodes = Vec::new();
    for node in order {
        if retained.contains(node) && !ids.contains_key(node) {
            ids.insert(node, nodes.len());
            nodes.push(node);
        }
    }
    let mut nonzero = vec![false; nodes.len()];
    let mut images = 0;
    let mut skipped = Skip::Singular;
    for prime in PRIMES {
        cancellation.check()?;
        let mut point = match Point::new(prime, pinned) {
            Ok(point) => point,
            Err(skip) => {
                skipped = skip;
                continue;
            }
        };
        match image(rules, order, &ids, roots, &mut point, cancellation)? {
            Ok(witnessed) => {
                for (all, one) in nonzero.iter_mut().zip(witnessed) {
                    *all |= one;
                }
                images += 1;
                if images == IMAGES {
                    break;
                }
            }
            Err(Skip::Unsupported) => return Ok(Err(Skip::Unsupported)),
            Err(Skip::Singular) => skipped = Skip::Singular,
        }
    }
    if images < IMAGES {
        return Ok(Err(skipped));
    }
    Ok(Ok(nodes
        .into_iter()
        .zip(nonzero)
        .filter(|(node, nonzero)| *nonzero && !rules.contains_key(*node))
        .map(|(node, _)| node.clone())
        .collect()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(text: &str) -> Atom {
        Atom::parse(text, "raw_support", Default::default()).unwrap()
    }

    fn i(index: i16) -> Integral {
        Integral(vec![index])
    }

    fn plan(
        rules: &BTreeMap<Integral, LinearCombination>,
        roots: &[Integral],
    ) -> (Vec<Integral>, BTreeSet<Integral>) {
        // Children before parents, every node retained.
        let mut order = Vec::new();
        fn visit(
            node: &Integral,
            rules: &BTreeMap<Integral, LinearCombination>,
            order: &mut Vec<Integral>,
        ) {
            if order.contains(node) {
                return;
            }
            if let Some(terms) = rules.get(node) {
                for child in terms.keys() {
                    visit(child, rules, order);
                }
            }
            order.push(node.clone());
        }
        for root in roots {
            visit(root, rules, &mut order);
        }
        let retained = order.iter().cloned().collect();
        (order, retained)
    }

    #[test]
    fn modular_support_drops_exact_cancellations_and_keeps_fiber_zeros_out() {
        let eps = symbol!("raw_support::raw_support_eps");
        let rules = BTreeMap::from([
            // 1 -> 3 + x 4 ; 2 -> 3 - x 4 + (eps - 1/2) 5 ; 3 -> 6/(x - eps)
            (
                i(1),
                BTreeMap::from([(i(3), atom("1")), (i(4), atom("raw_support_x"))]),
            ),
            (
                i(2),
                BTreeMap::from([
                    (i(3), atom("1")),
                    (i(4), atom("-raw_support_x")),
                    (i(5), atom("raw_support_eps - 1/2")),
                ]),
            ),
            (
                i(3),
                BTreeMap::from([(i(6), atom("1/(raw_support_x - raw_support_eps)"))]),
            ),
            // 7 -> 4 - 4: the coefficient cancels exactly.
            (
                i(7),
                BTreeMap::from([(i(4), atom("raw_support_x - raw_support_x"))]),
            ),
        ]);
        let roots = [i(1), i(2), i(7)];
        let (order, retained) = plan(&rules, &roots);
        let half = Rational::from((1, 2));
        let support = raw_support(
            &rules,
            &order,
            &retained,
            &roots,
            (eps, &half),
            &CancellationToken::default(),
        )
        .unwrap()
        .unwrap();
        // 5 vanishes on the fiber eps = 1/2; 4 survives through 1 and 2.
        assert_eq!(support, BTreeSet::from([i(4), i(6)]));
        let three = Rational::from(3);
        let support = raw_support(
            &rules,
            &order,
            &retained,
            &roots,
            (eps, &three),
            &CancellationToken::default(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(support, BTreeSet::from([i(4), i(5), i(6)]));
    }

    #[test]
    fn modular_support_declines_functions_and_respects_retention() {
        let eps = symbol!("raw_support::raw_support_eps2");
        let rules = BTreeMap::from([(
            i(1),
            BTreeMap::from([(i(2), atom("raw_support_f(raw_support_eps2)"))]),
        )]);
        let roots = [i(1)];
        let (order, retained) = plan(&rules, &roots);
        let one = Rational::from(1);
        assert_eq!(
            raw_support(
                &rules,
                &order,
                &retained,
                &roots,
                (eps, &one),
                &CancellationToken::default()
            )
            .unwrap(),
            Err(Skip::Unsupported)
        );
        // A child outside the retained set is never part of the support.
        let rules =
            BTreeMap::from([(i(1), BTreeMap::from([(i(2), atom("1")), (i(3), atom("2"))]))]);
        let (order, mut retained) = plan(&rules, &roots);
        retained.remove(&i(3));
        let support = raw_support(
            &rules,
            &order,
            &retained,
            &roots,
            (eps, &one),
            &CancellationToken::default(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(support, BTreeSet::from([i(2)]));
    }
}
