//! Single-pass transport of general algebraic systems, with `A_0 != 0`.
//!
//! Every kernel result is compared with an exact solution, with the checked
//! interface or with another route, and the difference must lie within the
//! error the kernel itself reports.
#[path = "common/algebraic_kernel.rs"]
mod common;
use common::*;
use std::collections::BTreeMap;
use symbolica::domains::float::RealLike;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, CanonicalAlgebraicSystem, ConnectionSignature,
    KernelRequest, KernelSolution, PathPrescription, PreparedAlgebraicConnection, SideRule,
    SquareRoot,
};
use symbolica_amflow::kinematics::KinematicSystem;
use symbolica_amflow::transport_cache::*;
use symbolica_amflow::{
    ComplexFloat as C, Error, FlowOptions, Precision, Prescription, Result, RunContext, RustFlow,
};

/// `x^a (1 - x)^eps` for a rational exponent `a`.
fn power_and_logarithms(a: (i64, i64), x: (i64, i64), orders: usize) -> Vec<Vec<C>> {
    let x = ratio(x.0, x.1);
    let power = P.exp(&P.mul(&ratio(a.0, a.1), &P.log(&x)));
    let logarithm = P.log(&P.sub(&P.i(1), &x));
    let mut term = power;
    (0..orders)
        .map(|e| {
            if e > 0 {
                term = P.div(&P.mul(&term, &logarithm), &P.i(e as i64));
            }
            vec![term.clone()]
        })
        .collect()
}

#[test]
fn powers_and_logarithms_in_both_arithmetics() {
    let s = system(&[("x", &[&["5/(3*x) - eps/(1-x)"]])], &[]);
    let kernel = kernel(&s, 4);
    assert_eq!(kernel.coupled_blocks(), [1]);
    let exact = |x| power_and_logarithms((5, 3), x, 4);
    for (digits, guard, double) in [(16, 4, true), (20, 6, true), (30, 15, false)] {
        let solution = exact_case(
            &kernel,
            &point(&[("x", "1/10")]),
            &point(&[("x", "4/5")]),
            None,
            &exact((1, 10)),
            &exact((4, 5)),
            &options(digits, guard),
            "powers",
        );
        let diagnostics = &solution.diagnostics;
        assert!(diagnostics.steps > 4, "{diagnostics:?}");
        assert_eq!(diagnostics.working_bits == 106, double, "{diagnostics:?}");
        assert!(solution.verified_digits >= digits);
    }
    // The other direction, and a decreasing power: errors of the boundary
    // shrink with it.
    exact_case(
        &kernel,
        &point(&[("x", "4/5")]),
        &point(&[("x", "1/10")]),
        None,
        &exact((4, 5)),
        &exact((1, 10)),
        &options(16, 8),
        "powers backward",
    );
}

/// Complete elliptic integrals of the parameter `m` by the arithmetic-geometric
/// mean.
fn elliptic(m: (i64, i64)) -> (C, C) {
    let one = P.i(1);
    let mut a = one.clone();
    let mut b = P.pow(&P.sub(&one, &ratio(m.0, m.1)), &ratio(1, 2));
    let mut c = P.pow(&ratio(m.0, m.1), &ratio(1, 2));
    let mut sum = P.scale(&P.mul(&c, &c), 1, 2);
    let mut weight = ratio(1, 2);
    for _ in 0..12 {
        let next = P.scale(&P.add(&a, &b), 1, 2);
        c = P.scale(&P.sub(&a, &b), 1, 2);
        b = P.pow(&P.mul(&a, &b), &ratio(1, 2));
        a = next;
        weight = P.scale(&weight, 2, 1);
        sum = P.add(&sum, &P.mul(&weight, &P.mul(&c, &c)));
    }
    let pi = C::new(P.log(&P.i(-1)).im, P.real(0));
    let k = P.div(&pi, &P.scale(&a, 2, 1));
    let e = P.mul(&k, &P.sub(&one, &sum));
    (k, e)
}

/// `K`, `E` and the integral `2 (E - (1 - m) K)` of `K` at the next order.
fn elliptic_values(m: (i64, i64)) -> Vec<Vec<C>> {
    let (k, e) = elliptic(m);
    let integral = P.scale(
        &P.sub(&e, &P.mul(&P.sub(&P.i(1), &ratio(m.0, m.1)), &k)),
        2,
        1,
    );
    vec![
        vec![k.clone(), e.clone(), P.zero()],
        vec![P.zero(), P.zero(), integral],
    ]
}

#[test]
fn an_elliptic_block_and_its_integral() {
    let s = system(
        &[(
            "m",
            &[
                &["-1/(2*m)", "1/(2*m*(1-m))", "0"],
                &["-1/(2*m)", "1/(2*m)", "0"],
                &["eps", "0", "0"],
            ],
        )],
        &[],
    );
    let kernel = kernel(&s, 2);
    assert_eq!(kernel.coupled_blocks(), [2]);
    for (start, end) in [
        ((3, 10), (9, 10)),
        ((9, 10), (1, 1000)),
        ((1, 2), (999_999, 1_000_000)),
    ] {
        let text = |(n, d): (i64, i64)| format!("{n}/{d}");
        for (digits, guard) in [(16, 4), (16, 8), (30, 10)] {
            let solution = exact_case(
                &kernel,
                &point(&[("m", &text(start))]),
                &point(&[("m", &text(end))]),
                None,
                &elliptic_values(start),
                &elliptic_values(end),
                &options(digits, guard),
                &format!("elliptic {start:?} {end:?} {digits}+{guard}"),
            );
            assert_eq!(
                solution.diagnostics.working_bits == 106,
                digits + guard <= 27
            );
        }
    }
}

/// `exp(-1/x)`, with an irregular singular point at zero, and a solution
/// without any singular point, `exp(40 x)`.
#[test]
fn irregular_and_absent_singular_points() {
    let irregular = kernel(&system(&[("x", &[&["1/x^2"]])], &[]), 1);
    let value = |x: (i64, i64)| vec![vec![P.exp(&P.neg(&ratio(x.1, x.0)))]];
    for (start, end) in [((1, 2), (3, 1)), ((3, 1), (1, 20))] {
        for (digits, guard) in [(16, 4), (40, 10)] {
            exact_case(
                &irregular,
                &point(&[("x", &format!("{}/{}", start.0, start.1))]),
                &point(&[("x", &format!("{}/{}", end.0, end.1))]),
                None,
                &value(start),
                &value(end),
                &options(digits, guard),
                "irregular",
            );
        }
    }
    let entire = kernel(&system(&[("x", &[&["40+6*x"]])], &[]), 1);
    let value = |x: i64| {
        vec![vec![P.exp(&P.add(
            &P.scale(&P.i(40), x, 4),
            &P.scale(&P.i(3 * x * x), 1, 16),
        ))]]
    };
    for (start, end) in [(0, 4), (4, 1), (0, 1)] {
        // The defect of a long step is bounded with the growth of the whole
        // step: a few guard digits more.
        for (digits, guard) in [(16, 8), (30, 14)] {
            let solution = exact_case(
                &entire,
                &point(&[("x", &format!("{start}/4"))]),
                &point(&[("x", &format!("{end}/4"))]),
                None,
                &value(start),
                &value(end),
                &options(digits, guard),
                "entire",
            );
            assert!(
                solution.diagnostics.steps < 40,
                "{:?}",
                solution.diagnostics
            );
        }
    }
}

/// An error grows in a direction in which the solution vanishes: the bounds must
/// not rely on the solution's own Taylor series.
#[test]
fn errors_grow_where_the_solution_vanishes() {
    // Scalar growth, and growth inside a block whose entries cancel.
    let scalar = system(&[("x", &[&["30", "0"], &["eps/(x-9)", "-1/x"]])], &[]);
    let coupled = system(
        // Eigenvalues +-5 from entries of 1000.
        &[("x", &[&["1000", "-999975/1000"], &["1000", "-1000"]])],
        &[],
    );
    for (name, s, orders) in [("scalar", &scalar, 2), ("coupled", &coupled, 1)] {
        let kernel = kernel(s, orders);
        let zero = vec![vec![P.zero(); 2]; orders];
        let mut one = zero.clone();
        one[0][1] = P.i(1);
        for values in [&zero, &one] {
            let errors = vec![vec![Float::with_val(64, 1e-30); 2]; orders];
            let start = point(&[("x", "1")]);
            let end = point(&[("x", "5/4")]);
            let request =
                |values: &'_ [Vec<C>], errors: &'_ [Vec<Float>]| -> Result<KernelSolution> {
                    kernel.transport(
                        &KernelRequest::new(&start, &end, None, values, errors, 28)
                            .with_complete_errors(true),
                        &options(4, 22),
                        &RunContext::default(),
                    )
                };
            let reference = request(values, &errors).unwrap();
            for direction in 0..2 {
                let mut moved = values.clone();
                moved[0][direction] = P.add(&moved[0][direction], &real("1e-30"));
                let other = kernel
                    .transport(
                        &KernelRequest::new(&start, &end, None, &moved, &zero_errors(&moved), 200)
                            .with_complete_errors(true),
                        &options(60, 40),
                        &RunContext::default(),
                    )
                    .unwrap();
                for e in 0..orders {
                    for i in 0..2 {
                        let difference = P
                            .norm(&P.sub(&reference.coefficients[e][i], &other.coefficients[e][i]));
                        assert!(
                            difference <= reference.errors[e][i],
                            "{name}: direction {direction} order {e} component {i}: {difference} {}",
                            reference.errors[e][i]
                        );
                    }
                }
            }
            // The growth itself is exp(7.5) for the scalar.
            if name == "scalar" {
                let error = reference.errors[0][0].to_f64();
                assert!(error >= 1e-30 * 7.5_f64.exp() && error < 1e-30 * 9.0_f64.exp());
            }
        }
    }
}

#[test]
fn roots_on_both_sheets_and_gaussian_radicands() {
    // y = x + r, r^2 = x^2 - 1, and the inverse power r^-3 of the root.
    let s = system(
        &[("x", &[&["1/r", "0"], &["eps*(x+1)/r^3", "-x/r^2"]])],
        &[("r", "x^2-1")],
    );
    let kernel_of = kernel(&s, 1);
    for sheet in [RootSheet::Principal, RootSheet::Opposite] {
        let sign = if sheet == RootSheet::Principal { 1 } else { -1 };
        let values = |x: (i64, i64)| {
            let x = ratio(x.0, x.1);
            let r = P.scale(
                &P.pow(&P.sub(&P.mul(&x, &x), &P.i(1)), &ratio(1, 2)),
                sign,
                1,
            );
            vec![vec![P.add(&x, &r), P.div(&P.i(1), &r)]]
        };
        for (start, end) in [((5, 4), (13, 5)), ((13, 5), (1001, 1000))] {
            for (digits, guard) in [(16, 4), (30, 10)] {
                exact_case(
                    &kernel_of,
                    &point(&[("x", &format!("{}/{}", start.0, start.1))]),
                    &point(&[("x", &format!("{}/{}", end.0, end.1))]),
                    Some(&germ(&[("r", sheet)])),
                    &values(start),
                    &values(end),
                    &options(digits, guard),
                    "both sheets",
                );
            }
        }
    }
    // Between the branch points the root is imaginary: y = exp(i arcsin ...),
    // here y = x + i sqrt(1 - x^2).
    let values = |x: (i64, i64)| {
        let x = ratio(x.0, x.1);
        let r = P.pow(&P.sub(&P.i(1), &P.mul(&x, &x)), &ratio(1, 2));
        vec![vec![
            P.add(&x, &P.mul(&P.complex(0, 1), &r)),
            P.div(&P.i(1), &P.mul(&P.complex(0, 1), &r)),
        ]]
    };
    exact_case(
        &kernel_of,
        &point(&[("x", "-1/2")]),
        &point(&[("x", "3/4")]),
        Some(&germ(&[("r", RootSheet::Principal)])),
        &values((-1, 2)),
        &values((3, 4)),
        &options(16, 6),
        "imaginary root",
    );
    // y = exp(r), r^2 = x + i/3, and a denominator in two roots.
    let gaussian = system(
        &[("x", &[&["1/(2*r)", "0"], &["0", "(1/(2*r)+1/(2*w))/(r+w)"]])],
        &[("r", "x+𝑖/3"), ("w", "x+2")],
    );
    let kernel = kernel(&gaussian, 1);
    let values = |x: (i64, i64)| {
        let r = P.pow(&C::new(ratio(x.0, x.1).re, ratio(1, 3).re), &ratio(1, 2));
        let w = P.pow(&ratio(x.0 + 2 * x.1, x.1), &ratio(1, 2));
        vec![vec![P.exp(&r), P.add(&r, &w)]]
    };
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    for (digits, guard) in [(16, 6), (30, 10)] {
        // The radicand of r turns from the second to the first quadrant.
        exact_case(
            &kernel,
            &point(&[("x", "-1")]),
            &point(&[("x", "2")]),
            Some(&sheets),
            &values((-1, 1)),
            &values((2, 1)),
            &options(digits, guard),
            "Gaussian radicand",
        );
    }
}

/// A gauge transform of a diagonal system: `Y = T Z` with
/// `Z_j = prod_k L_k^(a_jk + eps b_jk)` and a product `T` of elementary matrices
/// with rational or algebraic entries. The connection couples all components at
/// `A_0`, and its solution is known.
struct Gauge {
    system: AlgebraicKinematicSystem,
    /// Numerator and denominator of the radicand of the root.
    radicand: Option<(Atom, Atom)>,
    transformation: Vec<Vec<Atom>>,
    letters: Vec<Atom>,
    powers: Vec<Vec<Rational>>,
    rates: Vec<Vec<Rational>>,
    size: usize,
}

impl Gauge {
    fn new(random: &mut Random, with_roots: bool) -> Self {
        let size = random.integer(2, 3) as usize;
        let (x, y) = (atom("x"), atom("y"));
        let mut letters = Vec::new();
        for _ in 0..random.integer(1, 3) {
            letters.push(match random.below(3) {
                0 => {
                    &x * Atom::num(random.nonzero(3))
                        + &y * Atom::num(random.integer(-2, 2))
                        + Atom::num(random.nonzero(5))
                }
                1 => &x * &x + &y * Atom::num(random.nonzero(3)) + Atom::num(random.nonzero(7)),
                _ => &x * &y + Atom::num(random.nonzero(4)),
            });
        }
        let radicand = with_roots.then(|| {
            let i = atom("𝑖");
            let constant = Atom::num(random.nonzero(5));
            let one = Atom::one();
            match random.below(7) {
                0 => (&x + Atom::num(random.nonzero(6)), one),
                1 => (
                    &x * &x + &y * Atom::num(random.nonzero(4)) + constant,
                    Atom::num(random.integer(1, 4)),
                ),
                2 => (&x + &y * Atom::num(random.nonzero(2)), &x + Atom::num(11)),
                3 => (
                    &x + &y * Atom::num(random.integer(-2, 2)) + i * constant,
                    one,
                ),
                4 => (
                    &x * &x + i * &y * Atom::num(random.nonzero(4)) + constant,
                    Atom::num(random.integer(1, 4)),
                ),
                5 => (
                    &x * &y + i * (&x + constant) + Atom::num(random.integer(-3, 3)),
                    &x + Atom::num(13),
                ),
                // Turns through the negative real axis.
                _ => (
                    i * (&x + constant / Atom::num(3)) - &x * &x - Atom::num((1, 2)),
                    one,
                ),
            }
        });
        let roots = radicand
            .iter()
            .map(|(numerator, denominator)| SquareRoot {
                symbol: symbol("r"),
                radicand: numerator / denominator,
            })
            .collect::<Vec<_>>();
        let powers = (0..size)
            .map(|_| {
                letters
                    .iter()
                    .map(|_| {
                        Rational::from((random.integer(-4, 4), [1, 2, 3][random.below(3) as usize]))
                    })
                    .collect()
            })
            .collect::<Vec<Vec<Rational>>>();
        let rates = (0..size)
            .map(|_| {
                letters
                    .iter()
                    .map(|_| Rational::from((random.integer(-3, 3), random.integer(1, 2))))
                    .collect()
            })
            .collect::<Vec<Vec<Rational>>>();
        // A product of elementary matrices 1 + f E_ij.
        let mut t = (0..size)
            .map(|i| {
                (0..size)
                    .map(|j| if i == j { Atom::one() } else { Atom::new() })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for _ in 0..size + 1 {
            let i = random.below(size as u64) as usize;
            let j = (i + 1 + random.below(size as u64 - 1) as usize) % size;
            let mut f = match random.below(4) {
                0 => Atom::num(random.nonzero(9)) / (&x + Atom::num(random.nonzero(9))),
                1 => &x * Atom::num(random.nonzero(4)) + &y,
                2 => Atom::num(random.nonzero(5)) / (&y * &y + Atom::num(random.integer(1, 5))),
                _ => Atom::num(Rational::from((random.nonzero(20), 7))),
            };
            if with_roots && random.below(2) == 0 {
                let r = atom("r");
                f *= match random.below(3) {
                    0 => r,
                    1 => Atom::one() / r,
                    _ => Atom::one() / (r + Atom::num(random.integer(8, 12))),
                };
            }
            // Row operation from the left: row i += f row j.
            let added = t[j].iter().map(|a| a * &f).collect::<Vec<_>>();
            for (target, a) in t[i].iter_mut().zip(added) {
                *target = (&*target + a).together().cancel();
            }
        }
        let inverse = inverse(&t);
        let total = |a: &Atom, v: &Atom| {
            let variable = match v.as_view() {
                AtomView::Var(v) => v.get_symbol(),
                _ => unreachable!(),
            };
            let mut derivative = a.derivative(variable);
            for root in &roots {
                derivative += a.derivative(root.symbol) * root.radicand.derivative(variable)
                    / (Atom::var(root.symbol) * Atom::num(2));
            }
            derivative
        };
        let eps = atom("eps");
        let derivatives = [("x", &x), ("y", &y)]
            .into_iter()
            .map(|(name, v)| {
                let matrix = (0..size)
                    .map(|i| {
                        (0..size)
                            .map(|j| {
                                // dT T^-1 + T D T^-1
                                let mut entry = Atom::new();
                                for k in 0..size {
                                    let mut rate = Atom::new();
                                    for (l, letter) in letters.iter().enumerate() {
                                        let dlog = total(letter, v) / letter;
                                        rate += dlog
                                            * (Atom::num(powers[k][l].clone())
                                                + &eps * Atom::num(rates[k][l].clone()));
                                    }
                                    entry +=
                                        (total(&t[i][k], v) + &t[i][k] * rate) * &inverse[k][j];
                                }
                                let expanded = entry.together().cancel();
                                // Zero up to the root relation, if at all.
                                if expanded.is_zero() {
                                    Atom::new()
                                } else {
                                    expanded
                                }
                            })
                            .collect()
                    })
                    .collect();
                (symbol(name), matrix)
            })
            .collect();
        Self {
            system: AlgebraicKinematicSystem {
                epsilon: symbol("eps"),
                derivatives,
                roots,
            },
            radicand,
            transformation: t,
            letters,
            powers,
            rates,
            size,
        }
    }

    /// The value of the root at the start on its principal sheet, its
    /// continuation to the end of a straight segment, and the principal root
    /// there; `None` where the radicand vanishes.
    fn continued_root(
        &self,
        start: &[(Symbol, Rational)],
        end: &[(Symbol, Rational)],
    ) -> Option<(C, C, C)> {
        let (numerator, denominator) = self.radicand.as_ref()?;
        let at = |polynomial: &Atom, fraction: &Rational| {
            let mut map = ahash::HashMap::default();
            for ((symbol, a), (_, b)) in start.iter().zip(end) {
                let value = a + &(&(b - a) * fraction);
                map.insert(Atom::var(*symbol), P.rational(&value));
            }
            P.eval(polynomial, &map).ok()
        };
        let (zero, one) = (Rational::zero(), Rational::one());
        // The factors l - z of the restrictions, one by one.
        let mut ratio_of_roots = P.i(1);
        for (polynomial, power) in [(numerator, 1), (denominator, -1)] {
            let c0 = at(polynomial, &zero)?;
            let half = at(polynomial, &Rational::from((1, 2)))?;
            let last = at(polynomial, &one)?;
            let c2 = P.scale(&P.sub(&P.add(&c0, &last), &P.scale(&half, 2, 1)), 2, 1);
            let c1 = P.sub(&P.sub(&last, &c0), &c2);
            let small = |c: &C| P.norm(c).to_f64() < 1e-100;
            let zeros = if !small(&c2) {
                let discriminant = P.sub(&P.mul(&c1, &c1), &P.scale(&P.mul(&c0, &c2), 4, 1));
                let root = P.pow(&discriminant, &ratio(1, 2));
                [P.sub(&root, &c1), P.neg(&P.add(&root, &c1))]
                    .map(|x| P.div(&x, &P.scale(&c2, 2, 1)))
                    .to_vec()
            } else if !small(&c1) {
                vec![P.neg(&P.div(&c0, &c1))]
            } else {
                Vec::new()
            };
            for zero in zeros {
                // (l - z) / (0 - z) runs from 1 to 1 - 1/z without turning
                // around the origin.
                if small(&zero) {
                    return None;
                }
                let end = P.sub(&P.i(1), &P.div(&P.i(1), &zero));
                if small(&end) {
                    return None;
                }
                let factor = P.pow(&end, &ratio(1, 2));
                ratio_of_roots = if power > 0 {
                    P.mul(&ratio_of_roots, &factor)
                } else {
                    P.div(&ratio_of_roots, &factor)
                };
            }
        }
        let principal = |fraction: &Rational| {
            let value = P.div(&at(numerator, fraction)?, &at(denominator, fraction)?);
            (!P.norm(&value).is_zero()).then(|| P.pow(&value, &ratio(1, 2)))
        };
        let first = principal(&zero)?;
        let last = P.mul(&first, &ratio_of_roots);
        Some((first, last, principal(&one)?))
    }

    /// The solution at a point with the value of the root there; `None` at a
    /// pole or a zero of a letter. The letters keep their signs on an admitted
    /// path, so that the logarithms of their moduli are a solution.
    fn solution(
        &self,
        at: &[(Symbol, Rational)],
        root: Option<&C>,
        orders: usize,
    ) -> Option<Vec<Vec<C>>> {
        let mut map = ahash::HashMap::default();
        for (symbol, value) in at {
            map.insert(Atom::var(*symbol), P.rational(value));
        }
        if let Some(root) = root {
            map.insert(atom("r"), root.clone());
        }
        let logarithms = self
            .letters
            .iter()
            .map(|letter| {
                let norm = P.norm(&P.eval(letter, &map).ok()?);
                (!norm.is_zero()).then(|| P.log(&C::new(norm, P.real(0))))
            })
            .collect::<Option<Vec<_>>>()?;
        let mut z = vec![Vec::new(); self.size];
        for (j, z) in z.iter_mut().enumerate() {
            let combine = |weights: &[Rational]| {
                weights
                    .iter()
                    .zip(&logarithms)
                    .fold(P.zero(), |sum, (w, l)| {
                        P.add(&sum, &P.mul(&P.rational(w), l))
                    })
            };
            let exponent = combine(&self.powers[j]);
            let rate = combine(&self.rates[j]);
            let mut term = P.exp(&exponent);
            for e in 0..orders {
                if e > 0 {
                    term = P.div(&P.mul(&term, &rate), &P.i(e as i64));
                }
                z.push(term.clone());
            }
        }
        let t = self
            .transformation
            .iter()
            .map(|row| {
                row.iter()
                    .map(|a| P.eval(a, &map).ok())
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?;
        let values = (0..orders)
            .map(|e| {
                (0..self.size)
                    .map(|i| {
                        (0..self.size)
                            .fold(P.zero(), |sum, j| P.add(&sum, &P.mul(&t[i][j], &z[j][e])))
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        values
            .iter()
            .flatten()
            .all(|value| P.finite(value))
            .then_some(values)
    }
}

/// Inverse of a matrix of determinant one by cofactors.
fn inverse(matrix: &[Vec<Atom>]) -> Vec<Vec<Atom>> {
    let n = matrix.len();
    let minor = |i: usize, j: usize| -> Vec<Vec<Atom>> {
        (0..n)
            .filter(|&a| a != i)
            .map(|a| {
                (0..n)
                    .filter(|&b| b != j)
                    .map(|b| matrix[a][b].clone())
                    .collect()
            })
            .collect()
    };
    fn determinant(m: &[Vec<Atom>]) -> Atom {
        match m.len() {
            0 => Atom::one(),
            1 => m[0][0].clone(),
            _ => &m[0][0] * &m[1][1] - &m[0][1] * &m[1][0],
        }
    }
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let value = determinant(&minor(j, i));
                    if (i + j) % 2 == 1 { -value } else { value }
                })
                .collect()
        })
        .collect()
}

/// Random gauge transforms with exact references: every completed transport lies
/// within its reported errors, and within the errors of its boundary moved to
/// the limit. Set `RUSTFLOW_ALGEBRAIC_CASES` for more cases.
#[test]
fn random_gauge_transformed_systems_lie_within_their_errors() {
    let cases = cases(40);
    let mut random = Random(0x005E_ED0F_A16E_B2A1);
    let (mut completed, mut refused, mut largest) = (0, 0, 0.0_f64);
    let (mut inaccurate, mut turned) = (0, 0);
    for case in 0..cases {
        let with_roots = case % 2 == 1;
        let gauge = Gauge::new(&mut random, with_roots);
        let coordinate =
            |random: &mut Random| Rational::from((random.integer(-40, 60), random.integer(3, 11)));
        let start = [
            (symbol("x"), coordinate(&mut random)),
            (symbol("y"), coordinate(&mut random)),
        ];
        let fraction = Rational::from((random.integer(1, 40), random.integer(10, 60)));
        let end = [0, 1].map(|k| {
            let target = coordinate(&mut random);
            (
                start[k].0,
                &start[k].1 + &(&(&target - &start[k].1) * &fraction),
            )
        });
        let coordinates = |at: &[(Symbol, Rational)]| {
            at.iter()
                .map(|(s, v)| (*s, Atom::num(v.clone())))
                .collect::<BTreeMap<_, _>>()
        };
        let orders = 3;
        let kernel = match AlgebraicKernel::new(&gauge.system, orders, 1, &RunContext::default()) {
            Ok(kernel) => kernel,
            Err(error) => panic!("case {case}: {error}"),
        };
        let sheet = if random.below(2) == 0 {
            RootSheet::Principal
        } else {
            RootSheet::Opposite
        };
        let sheets = with_roots.then(|| germ(&[("r", sheet)]));
        let root = if with_roots {
            let Some((first, last, principal)) = gauge.continued_root(&start, &end) else {
                refused += 1;
                continue;
            };
            let (first, last) = if sheet == RootSheet::Principal {
                (first, last)
            } else {
                (P.neg(&first), P.neg(&last))
            };
            let near = P.norm(&P.sub(&last, &principal)) < P.norm(&P.add(&last, &principal));
            let end_sheet = if near {
                RootSheet::Principal
            } else {
                RootSheet::Opposite
            };
            Some((first, last, germ(&[("r", end_sheet)])))
        } else {
            None
        };
        let (Some(at_start), Some(at_end)) = (
            gauge.solution(&start, root.as_ref().map(|r| &r.0), orders),
            gauge.solution(&end, root.as_ref().map(|r| &r.1), orders),
        ) else {
            refused += 1;
            continue;
        };
        let end_sheets = root.map(|(_, _, sheets)| sheets);
        let (a, b) = (coordinates(&start), coordinates(&end));
        for (digits, guard) in [(16, 4), (20, 6), (30, 10)] {
            let errors = zero_errors(&at_start);
            let request = KernelRequest::new(&a, &b, sheets.as_ref(), &at_start, &errors, 200)
                .with_complete_errors(true);
            match kernel.transport(&request, &options(digits, guard), &RunContext::default()) {
                Ok(solution) => {
                    completed += 1;
                    assert_eq!(solution.germ, end_sheets, "case {case}");
                    turned += usize::from(solution.germ != sheets);
                    largest = largest.max(check(
                        &solution,
                        &at_end,
                        &format!("case {case} {digits}+{guard}"),
                    ));
                }
                // A path through a singular point, decided exactly.
                Err(Error::Unsupported(_) | Error::InvalidInput(_)) => {
                    refused += 1;
                    break;
                }
                Err(Error::Accuracy(_) | Error::InsufficientPrecision { .. }) => inaccurate += 1,
                Err(error) => panic!("case {case} {digits}+{guard}: {error}"),
            }
            // The boundary moved by its errors.
            let size = 10.0_f64.powi(-(digits as i32) - 8);
            let mut moved = at_start.clone();
            let mut errors = zero_errors(&at_start);
            for (row, errors) in moved.iter_mut().zip(&mut errors) {
                for (value, error) in row.iter_mut().zip(errors) {
                    let norm = P.norm(value).to_f64().max(1.0);
                    let angle = random.below(1 << 20) as f64;
                    *error = Float::with_val(64, size * norm * 1.000_001);
                    *value = C::new(
                        value.re.clone() + Float::with_val(P.bits, size * norm * angle.cos()),
                        value.im.clone() + Float::with_val(P.bits, size * norm * angle.sin()),
                    );
                }
            }
            let request = KernelRequest::new(&a, &b, sheets.as_ref(), &moved, &errors, 200)
                .with_complete_errors(true);
            if let Ok(solution) = kernel.transport(
                &request,
                &options(digits - 8, guard + 8),
                &RunContext::default(),
            ) {
                completed += 1;
                largest = largest.max(check(
                    &solution,
                    &at_end,
                    &format!("moved case {case} {digits}+{guard}"),
                ));
            }
        }
    }
    println!(
        "{completed} completed, {turned} of them with a root on another sheet at the end, {refused} refused, {inaccurate} without the requested accuracy; largest true error over reported error {largest:.6}"
    );
    assert!(completed > cases, "{completed} of {cases}");
}

// ---------------------------------------------------------------------------
// Higgs+jet systems: the one-loop masters and an elliptic two-loop sector
// ---------------------------------------------------------------------------

/// A system of `fixtures/qcd-hj` with its records, see the README there.
struct Fixture {
    document: serde_json::Value,
    system: AlgebraicKinematicSystem,
    orders: usize,
}

impl Fixture {
    fn load(name: &str) -> Self {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("fixtures/qcd-hj")
            .join(format!("{name}.json"));
        Self::parse(&std::fs::read_to_string(path).unwrap())
    }

    fn parse(text: &str) -> Self {
        let document: serde_json::Value = serde_json::from_str(text).unwrap();
        let n = document["masters"].as_array().unwrap().len();
        let eps = Atom::var(symbol("eps"));
        let derivatives = document["variables"]
            .as_array()
            .unwrap()
            .iter()
            .map(|variable| {
                let name = variable.as_str().unwrap();
                let mut matrix = vec![vec![Atom::new(); n]; n];
                for (k, entries) in document["matrices"][name]
                    .as_array()
                    .unwrap()
                    .iter()
                    .enumerate()
                {
                    for entry in entries.as_array().unwrap() {
                        let index = |i: usize| entry[i].as_u64().unwrap() as usize;
                        let value = atom(entry[2].as_str().unwrap());
                        matrix[index(0)][index(1)] += value * eps.pow(Atom::num(k as i64));
                    }
                }
                (symbol(name), matrix)
            })
            .collect();
        let roots = document["roots"]
            .as_array()
            .unwrap()
            .iter()
            .map(|root| SquareRoot {
                symbol: symbol(root[0].as_str().unwrap()),
                radicand: atom(root[1].as_str().unwrap()),
            })
            .collect();
        Self {
            document,
            system: AlgebraicKinematicSystem {
                epsilon: symbol("eps"),
                derivatives,
                roots,
            },
            orders: 6,
        }
    }

    fn record(&self, name: &str) -> (BTreeMap<Symbol, Atom>, Vec<Vec<C>>) {
        let record = &self.document["records"][name];
        let point = record["point"]
            .as_object()
            .unwrap_or_else(|| panic!("no record {name}"))
            .iter()
            .map(|(variable, value)| (symbol(variable), atom(value.as_str().unwrap())))
            .collect();
        let values = record["values"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|value| {
                        P.parse(value[0].as_str().unwrap(), value[1].as_str().unwrap())
                            .unwrap()
                    })
                    .collect()
            })
            .collect();
        (point, values)
    }

    /// The physical sheet of every root: the principal one (`+i0`).
    fn germ(&self) -> RootGerm {
        RootGerm {
            sheets: self
                .system
                .roots
                .iter()
                .map(|root| (root.symbol, RootSheet::Principal))
                .collect(),
        }
    }

    /// One pass of the general route at `digits` requested digits.
    fn general(
        &self,
        prepared: &symbolica_amflow::algebraic::PreparedAlgebraicSystem,
        values: &[Vec<C>],
        digits: u32,
    ) -> Result<Vec<Vec<C>>> {
        let options = FlowOptions {
            digits,
            guard_digits: 15,
            series_order: 70,
            ..Default::default()
        };
        let p = Precision::decimal(digits + 15)?;
        let seeds = self
            .system
            .roots
            .iter()
            .map(|root| {
                (
                    root.symbol,
                    symbolica_amflow::algebraic::RootSeed::Principal,
                )
            })
            .collect();
        let boundary = symbolica_amflow::diffexp::EpsilonBoundary {
            point: p.zero(),
            leading: 0,
            coefficients: values
                .iter()
                .map(|row| row.iter().map(|value| p.round(value)).collect())
                .collect(),
        };
        Ok(prepared
            .compile(p)?
            .transport(
                &boundary,
                &[p.i(1)],
                &seeds,
                &options,
                &RunContext::default(),
                false,
            )?
            .solution
            .coefficients)
    }
}

/// Largest difference of two tables, relative to `max(1, |b|)`.
fn distance(a: &[Vec<C>], b: &[Vec<C>]) -> f64 {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(a, b)| P.norm(&P.sub(a, b)).to_f64() / P.norm(b).to_f64().max(1.0))
        .fold(0.0, f64::max)
}

/// Transport between records with the kernel in both arithmetics, against the
/// general route and against the stored record at the destination.
fn record_case(
    fixture: &Fixture,
    kernel: &AlgebraicKernel,
    source: &str,
    target: &str,
    general: bool,
    stored: f64,
) {
    let (start, values) = fixture.record(source);
    let (end, expected) = fixture.record(target);
    let germ = fixture.germ();
    // Boundaries of 70 digits: the numerical zeros among the coefficients, far
    // below the double-double domain, lie below their errors.
    let errors = zero_errors(&values);
    let run = |digits, guard| {
        kernel
            .transport(
                &KernelRequest::new(&start, &end, Some(&germ), &values, &errors, 70),
                &options(digits, guard),
                &RunContext::default(),
            )
            .unwrap_or_else(|error| panic!("{source} -> {target} {digits}+{guard}: {error}"))
    };
    let precise = run(30, 10);
    assert_eq!(precise.diagnostics.working_bits, 188);
    // The grid is consistent with its own neighbours to `stored` digits.
    let difference = distance(&precise.coefficients, &expected);
    assert!(
        difference < 10.0_f64.powf(-stored),
        "{source} -> {target}: {difference:e} from the stored record"
    );
    for (digits, guard) in [(16, 4), (16, 8), (20, 5)] {
        let double = run(digits, guard);
        assert_eq!(double.diagnostics.working_bits, 106, "{source} -> {target}");
        for (e, row) in double.coefficients.iter().enumerate() {
            for (i, value) in row.iter().enumerate() {
                let allowed = double.errors[e][i].clone() + &precise.errors[e][i];
                let difference = P.norm(&P.sub(value, &precise.coefficients[e][i]));
                assert!(
                    difference <= allowed,
                    "{source} -> {target} {digits}+{guard}: order {e} component {i}: {difference} {allowed}"
                );
            }
        }
    }
    if general {
        let connection = fixture
            .system
            .prepare_connection(fixture.orders - 1, 1, &RunContext::default())
            .unwrap();
        let prepared = connection
            .prepare_segment(
                symbol("path_parameter"),
                &start,
                &end,
                fixture.orders - 1,
                &RunContext::default(),
            )
            .unwrap();
        let reference = fixture.general(&prepared, &values, 30).unwrap();
        let difference = distance(&precise.coefficients, &reference);
        assert!(
            difference < 1e-28,
            "{source} -> {target}: {difference:e} from the general route"
        );
    }
}

#[test]
fn one_loop_higgs_jet_masters_match_the_general_route_and_the_grid() {
    let fixture = Fixture::load("one-loop");
    let kernel = kernel(&fixture.system, fixture.orders);
    // An epsilon form: no block grows on its own.
    assert_eq!(kernel.coupled_blocks(), [0_usize; 0]);
    for (source, target, stored) in [
        // Bulk, in the energy and in the angle.
        ("top-999-6", "top-1002-6", 40.0),
        ("top-999-6", "top-999-7", 29.0),
        ("bottom-999-6", "bottom-1002-6", 40.0),
        ("bottom-999-6", "bottom-999-7", 28.0),
        // Next to the threshold s = 4 m^2, on both sides.
        ("top-342-10", "top-345-10", 28.0),
        ("top-348-10", "top-351-10", 28.0),
        // The collinear and soft corner.
        ("top-129-21", "top-132-21", 28.0),
        ("top-129-21", "top-129-20", 28.0),
        ("bottom-129-21", "bottom-132-21", 28.0),
        // 30 TeV at a small angle.
        ("bottom-30069-0", "bottom-30099-0", 28.0),
    ] {
        record_case(&fixture, &kernel, source, target, true, stored);
    }
}

#[test]
fn an_elliptic_two_loop_sector_matches_the_general_route_and_the_grid() {
    let fixture = Fixture::load("elliptic-sector");
    let kernel = kernel(&fixture.system, fixture.orders);
    assert_eq!(kernel.dimension(), 42);
    // One elliptic block and one component with its own A_0.
    assert_eq!(kernel.coupled_blocks(), [2, 1]);
    record_case(&fixture, &kernel, "top-999-6", "top-1002-6", true, 28.0);
    for (source, target, stored) in [
        ("top-999-6", "top-999-7", 25.0),
        ("bottom-999-6", "bottom-1002-6", 28.0),
        ("bottom-999-6", "bottom-999-7", 28.0),
        ("top-342-10", "top-345-10", 25.0),
        ("top-348-10", "top-351-10", 25.0),
        ("top-129-21", "top-132-21", 23.0),
        ("top-129-21", "top-129-20", 23.0),
        ("bottom-129-21", "bottom-132-21", 25.0),
        ("bottom-30069-0", "bottom-30099-0", 25.0),
    ] {
        record_case(&fixture, &kernel, source, target, false, stored);
    }
}

#[test]
#[ignore = "general-route references of the elliptic sector, minutes; run in release mode"]
fn the_elliptic_sector_matches_the_general_route_everywhere() {
    let fixture = Fixture::load("elliptic-sector");
    let kernel = kernel(&fixture.system, fixture.orders);
    for (source, target) in [
        ("top-999-6", "top-999-7"),
        ("bottom-999-6", "bottom-1002-6"),
        ("bottom-999-6", "bottom-999-7"),
        ("top-342-10", "top-345-10"),
        ("top-348-10", "top-351-10"),
        ("top-129-21", "top-132-21"),
        ("bottom-129-21", "bottom-132-21"),
        ("bottom-30069-0", "bottom-30099-0"),
    ] {
        record_case(&fixture, &kernel, source, target, true, 20.0);
    }
}

/// The complete two-loop system, which is too large for this repository: a file
/// in the format of `fixtures/qcd-hj` in `RUSTFLOW_QCD_HJ_SYSTEM` and a directory
/// of records in the same format in `RUSTFLOW_QCD_HJ_RECORDS`. Neighbouring records,
/// including the threshold, the collinear edge and the soft corner, at the accuracy
/// for binary64 and at that of the records.
#[test]
#[ignore = "needs the complete two-loop system and its records; run in release mode"]
fn the_complete_two_loop_system_reproduces_its_records() {
    let (Ok(system), Ok(records)) = (
        std::env::var("RUSTFLOW_QCD_HJ_SYSTEM"),
        std::env::var("RUSTFLOW_QCD_HJ_RECORDS"),
    ) else {
        panic!("set RUSTFLOW_QCD_HJ_SYSTEM and RUSTFLOW_QCD_HJ_RECORDS");
    };
    let mut fixture = Fixture::parse(&std::fs::read_to_string(system).unwrap());
    let pairs = [
        ("top-999-6", "top-1002-6", 30.0),
        ("top-999-6", "top-999-7", 28.0),
        ("top-999-0", "top-1002-0", 28.0),
        ("top-342-10", "top-345-10", 25.0),
        ("top-348-10", "top-351-10", 25.0),
        ("top-129-21", "top-132-21", 23.0),
        ("top-129-21", "top-129-20", 21.0),
        ("top-450-0", "top-453-0", 25.0),
        ("top-9099-0", "top-9399-0", 22.0),
        ("bottom-999-6", "bottom-1002-6", 28.0),
        ("bottom-999-6", "bottom-999-7", 26.0),
        ("bottom-129-21", "bottom-132-21", 24.0),
        ("bottom-30069-0", "bottom-30099-0", 22.0),
    ];
    let mut read = serde_json::Map::new();
    for name in pairs.iter().flat_map(|pair| [pair.0, pair.1]) {
        let path = std::path::Path::new(&records).join(format!("2l-{name}.json"));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        read.insert(name.into(), serde_json::from_str(&text).unwrap());
    }
    fixture.document["records"] = read.into();
    let workers = if LicenseManager::is_licensed() { 8 } else { 1 };
    let clock = std::time::Instant::now();
    let kernel = AlgebraicKernel::new(
        &fixture.system,
        fixture.orders,
        workers,
        &RunContext::default(),
    )
    .unwrap();
    println!("kernel in {:.1?} on {workers} threads", clock.elapsed());
    for (source, target, stored) in pairs {
        let (start, values) = fixture.record(source);
        let (end, expected) = fixture.record(target);
        let germ = fixture.germ();
        let errors = zero_errors(&values);
        let request = KernelRequest::new(&start, &end, Some(&germ), &values, &errors, 70);
        let run = |digits, guard| {
            let clock = std::time::Instant::now();
            let solution = kernel
                .transport(&request, &options(digits, guard), &RunContext::default())
                .unwrap_or_else(|error| panic!("{source} -> {target} {digits}+{guard}: {error}"));
            (solution, clock.elapsed())
        };
        let (precise, slow) = run(30, 10);
        let (double, fast) = run(16, 4);
        let difference = distance(&precise.coefficients, &expected);
        println!(
            "{source} -> {target}: 16+4 {fast:.2?}, {} charts, {} bits; 30+10 {slow:.2?}; {:.1} digits from the record",
            double.diagnostics.steps,
            double.diagnostics.working_bits,
            -difference.log10(),
        );
        assert!(
            difference < 10.0_f64.powf(-stored),
            "{source} -> {target}: {difference:e}"
        );
        for (e, row) in double.coefficients.iter().enumerate() {
            for (i, value) in row.iter().enumerate() {
                let allowed = double.errors[e][i].clone() + &precise.errors[e][i];
                let difference = P.norm(&P.sub(value, &precise.coefficients[e][i]));
                assert!(
                    difference <= allowed,
                    "{source} -> {target}: order {e} component {i}"
                );
            }
        }
    }
}

/// The prepared segment and the pullback of the general route are the same
/// system.
#[test]
fn a_prepared_segment_is_the_prepared_pullback() {
    let fixture = Fixture::load("one-loop");
    let (start, values) = fixture.record("top-999-6");
    let (end, _) = fixture.record("top-1002-6");
    let context = RunContext::default();
    let parameter = symbol("path_parameter");
    let order = fixture.orders - 1;
    let segment = fixture
        .system
        .prepare_connection(order, 1, &context)
        .unwrap()
        .prepare_segment(parameter, &start, &end, order, &context)
        .unwrap();
    let path = symbolica_amflow::kinematics::KinematicPath::straight_line(parameter, &start, &end)
        .unwrap();
    let pulled = fixture
        .system
        .pullback(&path, order)
        .unwrap()
        .prepare()
        .unwrap();
    for (a, b) in segment.source().roots.iter().zip(&pulled.source().roots) {
        assert_eq!(a.symbol, b.symbol);
        assert!((&a.radicand - &b.radicand).together().cancel().is_zero());
    }
    // The entries agree under the root relations, on every sheet: at points of
    // the segment with the roots of all signs.
    let mut random = Random(77);
    for l in [(1, 3), (4, 7)] {
        let mut map = ahash::HashMap::default();
        map.insert(Atom::var(parameter), ratio(l.0, l.1));
        for root in &pulled.source().roots {
            let value = P.eval(&root.radicand, &map).unwrap();
            let value = P.pow(&value, &ratio(1, 2));
            let value = if random.below(2) == 0 {
                value
            } else {
                P.neg(&value)
            };
            map.insert(Atom::var(root.symbol), value);
        }
        let mut compared = 0;
        for (a, b) in segment
            .source()
            .system
            .matrices
            .iter()
            .flatten()
            .flatten()
            .zip(pulled.source().system.matrices.iter().flatten().flatten())
        {
            if a.is_zero() && b.is_zero() {
                continue;
            }
            compared += 1;
            let (a, b) = (P.eval(a, &map).unwrap(), P.eval(b, &map).unwrap());
            assert!(P.close(&a, &b, 150), "{a} {b}");
        }
        assert_eq!(compared, 36);
    }
    let p = Precision::decimal(60).unwrap();
    let (a, b) = (segment.compile(p).unwrap(), pulled.compile(p).unwrap());
    // Every pole of one is a pole of the other.
    for (a, b) in [(&a, &b), (&b, &a)] {
        for pole in a.singularities() {
            assert!(
                b.singularities()
                    .iter()
                    .any(|other| { p.norm(&p.sub(pole, other)) < p.tolerance(20) * p.norm(pole) }),
                "{pole}"
            );
        }
    }
    let a = fixture.general(&segment, &values, 40).unwrap();
    let b = fixture.general(&pulled, &values, 40).unwrap();
    assert!(distance(&a, &b) < 1e-40);
}

// ---------------------------------------------------------------------------
// Stored connections
// ---------------------------------------------------------------------------

/// The connection read back from its bytes, which it writes again unchanged.
fn stored(prepared: &PreparedAlgebraicConnection, key: &[u8]) -> PreparedAlgebraicConnection {
    let bytes = prepared.to_bytes(key).unwrap();
    let read = PreparedAlgebraicConnection::from_bytes(&bytes, &prepared.signature(), key).unwrap();
    assert_eq!(read.to_bytes(key).unwrap(), bytes);
    read
}

/// The restrictions of two connections to one segment are the same system.
fn same_segment(
    a: &PreparedAlgebraicConnection,
    b: &PreparedAlgebraicConnection,
    start: &BTreeMap<Symbol, Atom>,
    end: &BTreeMap<Symbol, Atom>,
    order: usize,
) {
    let segment = |connection: &PreparedAlgebraicConnection| {
        connection
            .prepare_segment(
                symbol("path_parameter"),
                start,
                end,
                order,
                &RunContext::default(),
            )
            .unwrap()
    };
    let (a, b) = (segment(a), segment(b));
    let (a, b) = (a.source(), b.source());
    assert_eq!(a.system.matrices, b.system.matrices);
    assert_eq!(a.nonzero_conditions, b.nonzero_conditions);
    assert_eq!(a.roots.len(), b.roots.len());
    for (a, b) in a.roots.iter().zip(&b.roots) {
        assert_eq!((a.symbol, &a.radicand), (b.symbol, &b.radicand));
    }
}

/// A connection read back from its bytes gives the transports of the one that
/// was written, to the last bit, with their errors and diagnostics: along real
/// segments, along a path through a complex point, across a real singular locus
/// on the side of a prescription, and in the general route. The system has a real
/// and a complex radicand, inverse powers of both and five epsilon orders.
#[test]
fn a_stored_connection_transports_as_the_prepared_one() {
    let s = system(
        &[(
            "x",
            &[
                &["1/(x+3)+eps/(x+eps)", "eps^2/(w*(x+9))", "eps^3*w/(x^2+2)"],
                &["eps*r/(x+5)", "-1/(2*(x+5))+eps^4/w^3", "1/r+eps^3/(x+1/7)"],
                &["eps^2*r*w", "eps", "x/(x^2+x+1)+eps/(1-eps*x)^2"],
            ],
        )],
        &[("r", "x+2"), ("w", "x+𝑖/3")],
    );
    let order = 5;
    let context = RunContext::default();
    let prepared = s.prepare_connection(order, 1, &context).unwrap();
    assert_eq!(prepared.signature(), s.connection_signature(order));
    let read = stored(&prepared, b"held orders");
    let kernels = [
        AlgebraicKernel::from_prepared(&prepared),
        AlgebraicKernel::from_prepared(&read),
    ];
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let start = (0..3)
        .map(|e| (0..3).map(|i| ratio(1 + e + 3 * i, 7 - i)).collect())
        .collect::<Vec<Vec<C>>>();
    let errors = zero_errors(&start);
    for (from, to, through) in [
        ("1/3", "1/2", None),
        ("5", "1/50", None),
        ("1/3", "7", Some("2+𝑖/2")),
    ] {
        let waypoints = through
            .map(|x| vec![point(&[("x", x)])])
            .unwrap_or_default();
        for (digits, guard) in [(16, 4), (30, 10)] {
            let run = |kernel: &AlgebraicKernel| {
                kernel
                    .transport_path(
                        &KernelRequest::new(
                            &point(&[("x", from)]),
                            &point(&[("x", to)]),
                            Some(&sheets),
                            &start,
                            &errors,
                            60,
                        ),
                        &waypoints,
                        &options(digits, guard),
                        &context,
                    )
                    .unwrap()
            };
            let what = format!("{from} -> {to} through {through:?}, {digits}+{guard}");
            identical(&run(&kernels[0]), &run(&kernels[1]), &what);
        }
        same_segment(
            &prepared,
            &read,
            &point(&[("x", from)]),
            &point(&[("x", to)]),
            order,
        );
    }
    // y = exp(r), r^2 = x - 1 from x = 0 to x = 2 with x + i0.
    let s = system(&[("x", &[&["1/(2*r)"]])], &[("r", "x-1")]);
    let prepared = s.prepare_connection(0, 1, &context).unwrap();
    let read = stored(&prepared, b"");
    let start = vec![vec![P.exp(&P.complex(0, 1))]];
    let errors = zero_errors(&start);
    let prescription = PathPrescription::new(vec![SideRule::Direction(
        symbolica_amflow::algebraic::ImaginaryDirection {
            constant: [(symbol("x"), Rational::one())].into_iter().collect(),
            scaling: BTreeMap::new(),
        },
    )]);
    let run = |prepared: &PreparedAlgebraicConnection| {
        let (solution, plan) = AlgebraicKernel::from_prepared(prepared)
            .transport_prescribed(
                &KernelRequest::new(
                    &point(&[("x", "0")]),
                    &point(&[("x", "2")]),
                    Some(&germ(&[("r", RootSheet::Principal)])),
                    &start,
                    &errors,
                    200,
                ),
                &prescription,
                None,
                &options(16, 4),
                &context,
            )
            .unwrap();
        assert_eq!(plan.crossings.len(), 1);
        (solution, format!("{plan:?}"))
    };
    let (a, b) = (run(&prepared), run(&read));
    identical(&a.0, &b.0, "prescribed crossing");
    assert_eq!(a.1, b.1);
}

/// The same for the one-loop Higgs+jet masters between records, and a kernel
/// built directly gives them too.
#[test]
fn a_stored_higgs_jet_connection_transports_as_the_prepared_one() {
    let fixture = Fixture::load("one-loop");
    let order = fixture.orders - 1;
    let context = RunContext::default();
    let prepared = fixture
        .system
        .prepare_connection(order, 1, &context)
        .unwrap();
    let read = stored(&prepared, b"one-loop");
    let kernels = [
        AlgebraicKernel::from_prepared(&read),
        AlgebraicKernel::from_prepared(&prepared),
        kernel(&fixture.system, fixture.orders),
    ];
    for (source, target) in [("top-999-6", "top-1002-6"), ("top-129-21", "top-132-21")] {
        let (start, values) = fixture.record(source);
        let (end, _) = fixture.record(target);
        let errors = zero_errors(&values);
        let germ = fixture.germ();
        let request = KernelRequest::new(&start, &end, Some(&germ), &values, &errors, 70);
        for (digits, guard) in [(16, 4), (30, 10)] {
            let run = |kernel: &AlgebraicKernel| {
                kernel
                    .transport(&request, &options(digits, guard), &context)
                    .unwrap()
            };
            let solution = run(&kernels[0]);
            for kernel in &kernels[1..] {
                identical(&solution, &run(kernel), &format!("{source} -> {target}"));
            }
        }
        same_segment(&prepared, &read, &start, &end, order);
    }
}

/// Bytes that are not those of a connection of this system with this key, or not
/// all of them, are refused with a cache error, and never panic.
#[test]
fn stored_connections_refuse_what_they_must() {
    let s = system(
        &[("x", &[&["1/r", "0"], &["eps*(x+1)/r^3", "-x/r^2"]])],
        &[("r", "x^2-1")],
    );
    let signature = s.connection_signature(1);
    let key = b"key";
    let bytes = s
        .prepare_connection(1, 1, &RunContext::default())
        .unwrap()
        .to_bytes(key)
        .unwrap();
    let refused = |bytes: &[u8], signature: &ConnectionSignature, key: &[u8]| {
        match PreparedAlgebraicConnection::from_bytes(bytes, signature, key) {
            Err(Error::Cache(message)) => message,
            Err(error) => panic!("another error: {error}"),
            Ok(_) => panic!("accepted"),
        }
    };
    assert!(PreparedAlgebraicConnection::from_bytes(&bytes, &signature, key).is_ok());
    let reason = |bytes: &[u8], what: &str| {
        let message = refused(bytes, &signature, key);
        assert!(message.contains(what), "{what}: {message}");
    };
    // Other files and other versions.
    reason(&[], "not a stored RustFlow connection");
    reason(
        b"{\"system\": \"qcd-2l\"}",
        "not a stored RustFlow connection",
    );
    let mut other = bytes.clone();
    other[20..24].copy_from_slice(&2_u32.to_le_bytes());
    reason(&other, "format version 2");
    assert_eq!(PreparedAlgebraicConnection::FORMAT_VERSION, 1);
    // the source digest that the bytes name and a reader requires
    let digest = PreparedAlgebraicConnection::SOURCE_DIGEST.as_bytes();
    assert!(digest.len() == 64 && digest.iter().all(u8::is_ascii_hexdigit));
    assert!(bytes.windows(digest.len()).any(|window| window == digest));
    // A flipped bit in every byte of the hash and the data, every truncation and an
    // extension.
    for index in 24..bytes.len() {
        let mut damaged = bytes.clone();
        damaged[index] ^= 1 << (index % 8);
        reason(&damaged, "checksum mismatch");
    }
    for length in 0..bytes.len() {
        refused(&bytes[..length], &signature, key);
    }
    let mut extended = bytes.clone();
    extended.push(0);
    reason(&extended, "checksum mismatch");
    // Another key, and the connection of another system.
    for other in [&b""[..], b"kez", b"key "] {
        assert!(refused(&bytes, &signature, other).contains("another key"));
    }
    let changes: [fn(&mut ConnectionSignature); 9] = [
        |s| s.order += 1,
        |s| s.order -= 1,
        |s| s.dimension += 1,
        |s| s.epsilon = symbol("delta"),
        |s| s.roots.clear(),
        |s| s.roots.push(symbol("q")),
        |s| s.roots.push(s.roots[0]),
        |s| s.variables.push(symbol("x")),
        |s| s.variables = vec![symbolica::symbol!("stored_elsewhere::x")],
    ];
    for change in changes {
        let mut other = signature.clone();
        change(&mut other);
        let message = refused(&bytes, &other, key);
        assert!(message.contains("another system"), "{message}");
    }
}

/// A system in two variables whose symbols this process defines in the order
/// `names`, which decides the order of the variables of its connection.
fn defined_in_order(names: [&str; 2]) -> AlgebraicKinematicSystem {
    for name in names {
        symbol(name);
    }
    system(
        &[
            (
                "stored_order_u",
                &[
                    &[
                        "1/(stored_order_u+3)+eps/(stored_order_u+stored_order_v)",
                        "eps/(stored_order_r*(stored_order_u+9))",
                    ],
                    &[
                        "eps*stored_order_r/(stored_order_u+5)",
                        "-1/(2*(stored_order_u+5))",
                    ],
                ],
            ),
            (
                "stored_order_v",
                &[
                    &["1/(stored_order_v+2)", "0"],
                    &[
                        "eps*stored_order_v/stored_order_r",
                        "1/(stored_order_u^2+stored_order_v^2+1)",
                    ],
                ],
            ),
        ],
        &[("stored_order_r", "stored_order_u+2*stored_order_v")],
    )
}

/// A transport with the kernel of `prepared`, as text that holds every bit of its
/// values, errors and diagnostics.
fn transported_text(prepared: &PreparedAlgebraicConnection) -> String {
    let kernel = AlgebraicKernel::from_prepared(prepared);
    let start = (0..3)
        .map(|e| (0..2).map(|i| ratio(1 + e + 2 * i, 7)).collect())
        .collect::<Vec<Vec<C>>>();
    let errors = zero_errors(&start);
    let sheets = germ(&[("stored_order_r", RootSheet::Principal)]);
    [(16, 4), (30, 10)]
        .into_iter()
        .map(|(digits, guard)| {
            let solution = kernel
                .transport(
                    &KernelRequest::new(
                        &point(&[("stored_order_u", "1"), ("stored_order_v", "1")]),
                        &point(&[("stored_order_u", "2"), ("stored_order_v", "3/2")]),
                        Some(&sheets),
                        &start,
                        &errors,
                        60,
                    ),
                    &options(digits, guard),
                    &RunContext::default(),
                )
                .unwrap();
            format!(
                "{:?} {:?} {:?} {:?} {:?}",
                solution.coefficients,
                solution.errors,
                solution.transport_errors,
                solution.germ,
                solution.diagnostics
            )
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// A connection written by a process that defined the symbols of its variables in
/// the other order: Symbolica orders symbols as they were defined, in each process
/// apart. The reader matches the variables by name and keeps the writer's order,
/// writes the writer's bytes again, and its kernel transports as the writer's did,
/// bit for bit. The writer is this test run again in a child process, which
/// `RUSTFLOW_STORED_ORDER_WRITER` names a directory to.
#[test]
fn a_connection_whose_writer_defined_its_variables_in_another_order_is_read() {
    let test = "a_connection_whose_writer_defined_its_variables_in_another_order_is_read";
    let key = b"stored order";
    if let Some(directory) = std::env::var_os("RUSTFLOW_STORED_ORDER_WRITER") {
        let directory = std::path::PathBuf::from(directory);
        let system = defined_in_order(["stored_order_v", "stored_order_u"]);
        let prepared = system
            .prepare_connection(2, 1, &RunContext::default())
            .unwrap();
        std::fs::write(
            directory.join("connection.bin"),
            prepared.to_bytes(key).unwrap(),
        )
        .unwrap();
        std::fs::write(
            directory.join("transports.txt"),
            transported_text(&prepared),
        )
        .unwrap();
        return;
    }
    let directory =
        std::env::temp_dir().join(format!("rustflow-stored-order-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let system = defined_in_order(["stored_order_u", "stored_order_v"]);
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", test, "--nocapture", "--test-threads", "1"])
        .env("RUSTFLOW_STORED_ORDER_WRITER", &directory)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "the writer failed: {}",
        String::from_utf8_lossy(&output.stdout)
    );
    let bytes = std::fs::read(directory.join("connection.bin")).unwrap();
    let written = std::fs::read_to_string(directory.join("transports.txt")).unwrap();
    std::fs::remove_dir_all(&directory).unwrap();
    let signature = system.connection_signature(2);
    let read = PreparedAlgebraicConnection::from_bytes(&bytes, &signature, key).unwrap();
    // the writer's order, which is not this process's
    let mut writers = signature.variables.clone();
    writers.reverse();
    assert_eq!(read.signature().variables, writers);
    assert_eq!(read.to_bytes(key).unwrap(), bytes);
    assert_eq!(transported_text(&read), written);
    // a connection prepared here has this process's order, and other bytes
    let own = system
        .prepare_connection(2, 1, &RunContext::default())
        .unwrap();
    assert_eq!(own.signature().variables, signature.variables);
    assert_ne!(own.to_bytes(key).unwrap(), bytes);
}

/// The complete two-loop system (see the test above): its connection's size, the
/// time to write and read it, and the transports of both kernels, to the last bit.
#[test]
#[ignore = "needs the complete two-loop system and its records; run in release mode"]
fn the_complete_two_loop_connection_is_stored_and_read() {
    let (Ok(system), Ok(records)) = (
        std::env::var("RUSTFLOW_QCD_HJ_SYSTEM"),
        std::env::var("RUSTFLOW_QCD_HJ_RECORDS"),
    ) else {
        panic!("set RUSTFLOW_QCD_HJ_SYSTEM and RUSTFLOW_QCD_HJ_RECORDS");
    };
    let text = std::fs::read_to_string(system).unwrap();
    let clock = std::time::Instant::now();
    let mut fixture = Fixture::parse(&text);
    println!("system parsed in {:.2?}", clock.elapsed());
    let pairs = [
        ("top-999-6", "top-1002-6"),
        ("bottom-129-21", "bottom-132-21"),
    ];
    let mut read = serde_json::Map::new();
    for name in pairs.iter().flat_map(|pair| [pair.0, pair.1]) {
        let path = std::path::Path::new(&records).join(format!("2l-{name}.json"));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        read.insert(name.into(), serde_json::from_str(&text).unwrap());
    }
    fixture.document["records"] = read.into();
    let order = fixture.orders - 1;
    let workers = if LicenseManager::is_licensed() { 8 } else { 1 };
    let context = RunContext::default();
    let clock = std::time::Instant::now();
    let prepared = fixture
        .system
        .prepare_connection(order, workers, &context)
        .unwrap();
    println!(
        "connection prepared in {:.1?} on {workers} threads",
        clock.elapsed()
    );
    let key = b"qcd-2l";
    let clock = std::time::Instant::now();
    let bytes = prepared.to_bytes(key).unwrap();
    println!(
        "written in {:.2?}: {} bytes ({:.2} MB)",
        clock.elapsed(),
        bytes.len(),
        bytes.len() as f64 / 1e6
    );
    let signature = fixture.system.connection_signature(order);
    let clock = std::time::Instant::now();
    let read_back = PreparedAlgebraicConnection::from_bytes(&bytes, &signature, key).unwrap();
    println!("read in {:.2?}", clock.elapsed());
    let clock = std::time::Instant::now();
    let kernels = [
        AlgebraicKernel::from_prepared(&read_back),
        AlgebraicKernel::from_prepared(&prepared),
    ];
    println!("two kernels made in {:.3?}", clock.elapsed());
    assert_eq!(read_back.to_bytes(key).unwrap(), bytes);
    for (source, target) in pairs {
        let (start, values) = fixture.record(source);
        let (end, _) = fixture.record(target);
        let errors = zero_errors(&values);
        let germ = fixture.germ();
        let request = KernelRequest::new(&start, &end, Some(&germ), &values, &errors, 70);
        for (digits, guard) in [(16, 4), (30, 10)] {
            let run = |kernel: &AlgebraicKernel| {
                kernel
                    .transport(&request, &options(digits, guard), &context)
                    .unwrap()
            };
            identical(
                &run(&kernels[0]),
                &run(&kernels[1]),
                &format!("{source} -> {target}, {digits}+{guard}"),
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Flows, banks and evidence
// ---------------------------------------------------------------------------

/// `y = (x + r, 1/r)` with `r^2 = x^2 - 1` and `z = log(x + r)` at the next
/// epsilon order.
fn root_flow() -> RustFlow<AlgebraicKinematicSystem> {
    RustFlow::new_algebraic(
        system(
            &[(
                "x",
                &[
                    &["1/r", "0", "0"],
                    &["0", "-x/r^2", "0"],
                    &["0", "eps", "0"],
                ],
            )],
            &[("r", "x^2-1")],
        ),
        &[atom("f(1)"), atom("f(2)"), atom("f(3)")],
        &Atom::one(),
        Prescription::PlusI0,
        "real x beyond the branch points",
    )
    .unwrap()
}

fn root_values(x: (i64, i64)) -> Vec<Vec<C>> {
    let x = ratio(x.0, x.1);
    let r = P.pow(&P.sub(&P.mul(&x, &x), &P.i(1)), &ratio(1, 2));
    let sum = P.add(&x, &r);
    vec![
        vec![sum.clone(), P.div(&P.i(1), &r), P.zero()],
        vec![P.zero(), P.zero(), P.log(&sum)],
    ]
}

fn boundary<S>(
    flow: &RustFlow<S>,
    at: CachedPoint,
    values: Vec<Vec<C>>,
    digits: u32,
) -> CachedBoundary {
    let errors = values
        .iter()
        .map(|row| {
            row.iter()
                .map(|value| {
                    let norm = P.norm(value).to_f64().max(1.0);
                    Float::with_val(64, 0.5 * norm * 10.0_f64.powi(-(digits as i32)))
                })
                .collect()
        })
        .collect();
    CachedBoundary {
        identity: flow.identity().clone(),
        point: at,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, values.len() as i32 - 1).unwrap(),
        coefficients: values,
        accuracy: BoundaryAccuracy::supplied(digits, P.bits, errors, "exact values of the test")
            .unwrap(),
    }
}

fn root_boundary(
    flow: &RustFlow<AlgebraicKinematicSystem>,
    x: (i64, i64),
    digits: u32,
) -> CachedBoundary {
    let at = CachedPoint::Exact(point(&[("x", &format!("{}/{}", x.0, x.1))]))
        .with_root_germ(germ(&[("r", RootSheet::Principal)]))
        .unwrap();
    boundary(flow, at, root_values(x), digits)
}

fn covered(result: &CachedBoundary, exact: &[Vec<C>]) {
    for (e, row) in result.coefficients.iter().enumerate() {
        for (i, value) in row.iter().enumerate() {
            let difference = P.norm(&P.sub(value, &exact[e][i]));
            let error = &result.accuracy.comparison_errors()[e][i];
            assert!(
                difference <= *error,
                "order {e} component {i}: {difference} {error}"
            );
            let norm = P.norm(&exact[e][i]);
            let scale = if norm > P.real(1) { norm } else { P.real(1) };
            assert!(difference <= P.tolerance(result.accuracy.verified_digits()) * scale);
        }
    }
}

#[test]
fn a_flow_transports_records_its_evidence_and_refuses_what_it_must() -> Result<()> {
    let flow = root_flow();
    let context = RunContext::default();
    let range = EpsilonRange::new(0, 1)?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let source = root_boundary(&flow, (3, 2), 30);
    let destination = point(&[("x", "17/4")]);
    let result = flow.transport_from(
        &source,
        &destination,
        &sheets,
        range,
        &options(16, 6),
        &context,
    )?;
    covered(&result.boundary, &root_values((17, 4)));
    assert!(result.boundary.accuracy.is_kernel_estimate());
    assert_eq!(result.boundary.accuracy.kernel_hops(), 1);
    assert!(result.boundary.accuracy.provenance().starts_with(
        "single numerical pass of the algebraic kernel (kernel hop 1 from the origin)"
    ));
    assert_eq!(result.diagnostics.as_ref().unwrap().working_bits, 106);
    assert!(result.boundary.accuracy.verified_digits() >= 16);
    for (transport, total) in result.transport_errors.iter().flatten().zip(
        result
            .boundary
            .accuracy
            .comparison_errors()
            .iter()
            .flatten(),
    ) {
        assert!(transport <= total);
    }
    // A chain of hops, without the floor of supplied evidence after the first.
    let mut hop = source.clone();
    for (index, x) in [(2, 1), (9, 4), (3, 1), (17, 4)].into_iter().enumerate() {
        let next = flow.transport_from(
            &hop,
            &point(&[("x", &format!("{}/{}", x.0, x.1))]),
            &sheets,
            range,
            &options(16, 6),
            &context,
        )?;
        covered(&next.boundary, &root_values(x));
        assert_eq!(next.boundary.accuracy.kernel_hops(), index as u32 + 1);
        hop = next.boundary;
    }
    // Its own point, unchanged.
    let hit = flow.transport_from(
        &hop,
        &destination,
        &sheets,
        range,
        &options(16, 6),
        &context,
    )?;
    assert!(hit.diagnostics.is_none());
    assert_eq!(hit.boundary.coefficients, hop.coefficients);
    // The checked interface agrees within both estimates.
    let mut bank = RustFlowCache::default();
    bank.insert(source.clone())?;
    let checked = flow.evaluate_to(
        &mut bank,
        &destination,
        &sheets,
        range,
        &options(20, 20),
        &context,
        &policy(),
    )?;
    for ((a, b), (ea, eb)) in result
        .boundary
        .coefficients
        .iter()
        .flatten()
        .zip(checked.boundary.coefficients.iter().flatten())
        .zip(
            result
                .boundary
                .accuracy
                .comparison_errors()
                .iter()
                .flatten()
                .zip(
                    checked
                        .boundary
                        .accuracy
                        .comparison_errors()
                        .iter()
                        .flatten(),
                ),
        )
    {
        assert!(P.norm(&P.sub(a, b)) <= ea.clone() + eb);
    }
    // Refusals.
    let refused = |source: &CachedBoundary, x: &str, sheets: &RootGerm, o: &FlowOptions| {
        flow.transport_from(source, &point(&[("x", x)]), sheets, range, o, &context)
            .unwrap_err()
    };
    let opposite = germ(&[("r", RootSheet::Opposite)]);
    let o = options(16, 6);
    assert!(matches!(
        refused(&source, "17/4", &opposite, &o),
        Error::InvalidInput(_)
    ));
    assert!(matches!(
        refused(&source, "17/4", &germ(&[("w", RootSheet::Principal)]), &o),
        Error::InvalidInput(_)
    ));
    // Through the branch point at one, into it, and beyond the accuracy of
    // the boundary.
    assert!(matches!(
        refused(&source, "-2", &sheets, &o),
        Error::Unsupported(_)
    ));
    assert!(matches!(
        refused(&source, "1", &sheets, &o),
        Error::Unsupported(_)
    ));
    assert!(matches!(
        refused(&root_boundary(&flow, (3, 2), 12), "17/4", &sheets, &o),
        Error::Accuracy(_)
    ));
    let mut foreign = source.clone();
    foreign.identity = RustFlow::new_algebraic(
        system(&[("x", &[&["2/r"]])], &[("r", "x^2-1")]),
        &[atom("f(1)")],
        &Atom::one(),
        Prescription::PlusI0,
        "another",
    )?
    .identity()
    .clone();
    assert!(matches!(
        refused(&foreign, "17/4", &sheets, &o),
        Error::InvalidInput(_)
    ));
    let cancelled = RunContext::default();
    cancelled.cancellation.cancel();
    assert!(matches!(
        flow.transport_from(&source, &destination, &sheets, range, &o, &cancelled),
        Err(Error::Cancelled)
    ));
    let mut coarse = source.clone();
    coarse.coefficients[0][0] = Precision { bits: 60 }.round(&coarse.coefficients[0][0]);
    assert!(matches!(
        refused(&coarse, "17/4", &sheets, &o),
        Error::InvalidInput(_)
    ));
    // A condition of the caller on the path.
    let conditional = RustFlow::with_algebraic_conditions(
        flow.system().clone(),
        &[atom("f(1)"), atom("f(2)"), atom("f(3)")],
        &Atom::one(),
        Prescription::PlusI0,
        "real x beyond the branch points",
        &[atom("x-2")],
    )?;
    let source = {
        let mut source = source.clone();
        source.identity = conditional.identity().clone();
        source
    };
    assert!(matches!(
        conditional.transport_from(&source, &destination, &sheets, range, &o, &context),
        Err(Error::Unsupported(_))
    ));
    conditional.transport_from(
        &source,
        &point(&[("x", "7/4")]),
        &sheets,
        range,
        &o,
        &context,
    )?;
    Ok(())
}

#[test]
fn rational_flows_select_sources_and_rebuild_for_more_orders() -> Result<()> {
    let flow = RustFlow::new(
        KinematicSystem {
            epsilon: symbol("eps"),
            derivatives: system(
                &[(
                    "m",
                    &[
                        &["-1/(2*m)", "1/(2*m*(1-m))", "0"],
                        &["-1/(2*m)", "1/(2*m)", "0"],
                        &["eps", "0", "0"],
                    ],
                )],
                &[],
            )
            .derivatives,
        },
        &[atom("f(1)"), atom("f(2)"), atom("f(3)")],
        &Atom::one(),
        Prescription::PlusI0,
        "0 < m < 1",
    )?;
    let context = RunContext::default();
    let at = |m: (i64, i64)| CachedPoint::Exact(point(&[("m", &format!("{}/{}", m.0, m.1))]));
    // First only the leading order, then both: the kernel is rebuilt.
    let narrow = EpsilonRange::new(0, 0)?;
    let source = boundary(&flow, at((1, 5)), elliptic_values((1, 5)), 30);
    let result = flow.transport_from(
        &source,
        &point(&[("m", "3/5")]),
        narrow,
        &options(16, 6),
        &context,
    )?;
    covered(&result.boundary, &elliptic_values((3, 5))[..1]);
    assert_eq!(flow.kernel(1, 1, &context)?.orders(), 1);
    let range = EpsilonRange::new(0, 1)?;
    let result = flow.transport_from(
        &source,
        &point(&[("m", "3/5")]),
        range,
        &options(16, 6),
        &context,
    )?;
    covered(&result.boundary, &elliptic_values((3, 5)));
    assert_eq!(flow.kernel(1, 1, &context)?.orders(), 2);
    // The nearest source of the bank is not accurate enough, the next one is.
    let mut bank = RustFlowCache::default();
    bank.insert(source)?;
    let mut poor = boundary(&flow, at((11, 20)), elliptic_values((11, 20)), 16);
    for value in poor.coefficients.iter_mut().flatten() {
        // Within its claimed digits, not to more.
        *value = P.mul(value, &real("1.00000000000000001"));
    }
    bank.insert(poor)?;
    let result = flow.evaluate_single_pass(
        &bank,
        &point(&[("m", "3/5")]),
        range,
        &options(16, 6),
        &context,
        &policy(),
    )?;
    assert_eq!(result.boundary_attempts.len(), 2);
    assert!(matches!(
        result.boundary_attempts[0].outcome,
        symbolica_amflow::physical_transport::BoundaryAttemptOutcome::AccuracyRejected { .. }
    ));
    covered(&result.boundary, &elliptic_values((3, 5)));
    Ok(())
}

/// Both kernels refuse singular paths exactly, each in its own words.
#[test]
fn refusals_name_the_connection() {
    let canonical = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("x"), symbol("y")],
        &[atom("x-y")],
        &[vec![vec![Atom::one()]]],
        Vec::new(),
    )
    .unwrap();
    let general = kernel(
        &system(&[("x", &[&["eps/(x-y)"]]), ("y", &[&["-eps/(x-y)"]])], &[]),
        1,
    );
    let start = vec![vec![P.i(1)]];
    let errors = zero_errors(&start);
    let o = options(16, 4);
    let context = RunContext::default();
    let at = |x: &str, y: &str| point(&[("x", x), ("y", y)]);
    let refusals = |from: &BTreeMap<Symbol, Atom>, to: &BTreeMap<Symbol, Atom>| {
        let request = KernelRequest::new(from, to, None, &start, &errors, 60);
        let canonical = canonical.kernel().unwrap();
        [
            canonical.transport(&request, &o, &context).unwrap_err(),
            general.transport(&request, &o, &context).unwrap_err(),
        ]
    };
    let names = ["canonical connection", "connection"];
    for (error, name) in refusals(&at("1", "0"), &at("-1", "0")).iter().zip(names) {
        let expected = format!(
            "straight path meets a singular point of the {name}; use explicit prescribed physical transport"
        );
        assert!(
            matches!(error, Error::Unsupported(text) if *text == expected),
            "{error}"
        );
    }
    for (error, name) in refusals(&at("1", "1"), &at("2", "2")).iter().zip(names) {
        let expected =
            format!("straight path lies identically on a singular surface of the {name}");
        assert!(
            matches!(error, Error::InvalidInput(text) if *text == expected),
            "{error}"
        );
    }
}

/// Two solutions that agree to the last bit, with their errors and diagnostics.
fn identical(a: &KernelSolution, b: &KernelSolution, what: &str) {
    assert_eq!(a.coefficients, b.coefficients, "{what}");
    assert_eq!(a.errors, b.errors, "{what}");
    assert_eq!(a.transport_errors, b.transport_errors, "{what}");
    assert_eq!(a.germ, b.germ, "{what}");
    assert_eq!(a.verified_digits, b.verified_digits, "{what}");
    assert_eq!(a.working_bits, b.working_bits, "{what}");
    assert_eq!(
        format!("{:?}", a.diagnostics),
        format!("{:?}", b.diagnostics),
        "{what}"
    );
}

/// The epsilon orders that a kernel holds beyond those of a request do not change
/// its result. The higher orders of this system couple other components, with
/// other poles, roots and powers, and an inverse power of a root with a complex
/// radicand gives them a factor that the lower orders and the domain lack.
#[test]
fn held_epsilon_orders_do_not_change_a_result() {
    let s = system(
        &[(
            "x",
            &[
                &["1/(x+3)+eps/(x+eps)", "eps^2/(w*(x+9))", "eps^3*w/(x^2+2)"],
                &["eps*r/(x+5)", "-1/(2*(x+5))+eps^4/w^3", "1/r+eps^3/(x+1/7)"],
                &["eps^2*r*w", "eps", "x/(x^2+x+1)+eps/(1-eps*x)^2"],
            ],
        )],
        &[("r", "x+2"), ("w", "x+𝑖/3")],
    );
    let sheets = germ(&[("r", RootSheet::Principal), ("w", RootSheet::Principal)]);
    let kernels = (1..=6).map(|orders| kernel(&s, orders)).collect::<Vec<_>>();
    // The norm of w^2 comes with the first inverse power of w, at order 2.
    let factors = kernels
        .iter()
        .map(AlgebraicKernel::factor_count)
        .collect::<Vec<_>>();
    assert_eq!(factors[0], factors[1]);
    assert!(factors[5] > factors[1]);
    for (from, to) in [("1/3", "1/2"), ("1/3", "7"), ("5", "1/50")] {
        for (digits, guard) in [(16, 4), (30, 10)] {
            for count in 1..=4 {
                let start = (0..count)
                    .map(|e| (0..3).map(|i| ratio(1 + e + 3 * i, 7 - i)).collect())
                    .collect::<Vec<Vec<C>>>();
                let errors = zero_errors(&start);
                let run = |kernel: &AlgebraicKernel| {
                    kernel
                        .transport(
                            &KernelRequest::new(
                                &point(&[("x", from)]),
                                &point(&[("x", to)]),
                                Some(&sheets),
                                &start,
                                &errors,
                                60,
                            ),
                            &options(digits, guard),
                            &RunContext::default(),
                        )
                        .unwrap()
                };
                let exact = run(&kernels[count as usize - 1]);
                for kernel in &kernels[count as usize..] {
                    let what = format!(
                        "{from} -> {to}, {digits}+{guard}, {count} of {} orders",
                        kernel.orders()
                    );
                    identical(&exact, &run(kernel), &what);
                }
            }
        }
    }
}

/// The same for systems of a fixture, whose components couple in every order.
#[test]
fn held_epsilon_orders_do_not_change_a_transport_between_records() {
    for (name, source, target) in [
        ("one-loop", "top-129-21", "top-132-21"),
        ("elliptic-sector", "bottom-999-6", "bottom-1002-6"),
    ] {
        let fixture = Fixture::load(name);
        let (start, values) = fixture.record(source);
        let (end, _) = fixture.record(target);
        let sheets = fixture.germ();
        for count in [1, 3] {
            let values = &values[..count];
            let errors = zero_errors(values);
            let [least, all] = [count, fixture.orders].map(|orders| {
                kernel(&fixture.system, orders)
                    .transport(
                        &KernelRequest::new(&start, &end, Some(&sheets), values, &errors, 70),
                        &options(16, 6),
                        &RunContext::default(),
                    )
                    .unwrap()
            });
            identical(&least, &all, &format!("{name}, {count} orders"));
        }
    }
}

/// A flow keeps the kernel with the most epsilon orders that a call needed. What it
/// reports for other calls does not depend on that. In this system an oscillating
/// coupling cancels along the path, which the signed propagators see, and the ring
/// of couplings at the second epsilon order is too large for those.
#[test]
fn a_flow_reports_the_same_before_and_after_other_calls() -> Result<()> {
    let n = 240;
    let mut matrix = vec![vec![Atom::new(); n]; n];
    matrix[0][0] = atom("1/(x+2)");
    matrix[1][0] = atom("1000*(1-2*x)/(x+2)");
    matrix[2][1] = atom("eps/(x+3)");
    for (row, entries) in matrix.iter_mut().enumerate() {
        entries[(row + 1) % n] += atom("eps^2");
    }
    let basis = (0..n).map(|i| atom(&format!("f({i})"))).collect::<Vec<_>>();
    let new = || {
        RustFlow::new(
            KinematicSystem {
                epsilon: symbol("eps"),
                derivatives: BTreeMap::from([(symbol("x"), matrix.clone())]),
            },
            &basis,
            &Atom::one(),
            Prescription::PlusI0,
            "x > -2",
        )
    };
    let context = RunContext::default();
    let o = options(16, 8);
    let narrow = EpsilonRange::new(0, 1)?;
    let wide = EpsilonRange::new(0, 2)?;
    let values = (0..3)
        .map(|e| {
            (0..n as i64)
                .map(|i| if i < 3 { ratio(1 + e, 1 + i) } else { P.zero() })
                .collect()
        })
        .collect::<Vec<Vec<C>>>();
    let destination = point(&[("x", "1")]);
    let transport = |flow: &RustFlow, range: EpsilonRange| {
        let at = CachedPoint::Exact(point(&[("x", "0")]));
        let source = boundary(flow, at, values.clone(), 22);
        flow.transport_from(&source, &destination, range, &o, &context)
    };
    let reports = |result: &symbolica_amflow::physical_transport::KernelTransport| {
        let accuracy = &result.boundary.accuracy;
        (
            result.boundary.coefficients.clone(),
            accuracy.comparison_errors().to_vec(),
            result.transport_errors.clone(),
            (
                accuracy.verified_digits(),
                accuracy.working_bits(),
                accuracy.provenance().to_string(),
            ),
            format!("{:?}", result.diagnostics),
        )
    };
    let first = new()?;
    let before = transport(&first, narrow)?;
    // y_1 = y_1(0) + 500 (x - x^2) y_0(0): its error is that of y_1(0).
    let largest = before.boundary.accuracy.comparison_errors()[0][1].to_f64();
    assert!(largest < 1e-21, "{largest:e}");
    assert_eq!(first.kernel(1, 1, &context)?.orders(), 2);
    transport(&first, wide)?;
    assert_eq!(first.kernel(1, 1, &context)?.orders(), 3);
    let after = transport(&first, narrow)?;
    assert_eq!(reports(&before), reports(&after));
    // A flow that needed three orders first.
    let second = new()?;
    transport(&second, wide)?;
    let other = transport(&second, narrow)?;
    assert_eq!(reports(&before), reports(&other));
    Ok(())
}

/// A pole that cancels in an entry, or lies on another sheet, stays outside the
/// domain, as for the checked interface.
#[test]
fn removable_poles_stay_outside_the_domain() -> Result<()> {
    let context = RunContext::default();
    let range = EpsilonRange::new(0, 0)?;
    let o = options(16, 6);
    let at = |x: (i64, i64)| point(&[("x", &format!("{}/{}", x.0, x.1))]);
    // (x^2 - 1) / ((x - 1) (x - 5)) = (x + 1) / (x - 5)
    let flow = RustFlow::new(
        KinematicSystem {
            epsilon: symbol("eps"),
            derivatives: system(&[("x", &[&["(x^2-1)/((x-1)*(x-5))"]])], &[]).derivatives,
        },
        &[atom("g(1)")],
        &Atom::one(),
        Prescription::PlusI0,
        "x < 1 or 1 < x < 5",
    )?;
    let value = |x: (i64, i64)| {
        let x = ratio(x.0, x.1);
        let logarithm = P.log(&P.sub(&P.i(5), &x));
        vec![vec![P.exp(&P.add(&x, &P.scale(&logarithm, 6, 1)))]]
    };
    let source = boundary(&flow, CachedPoint::Exact(at((1, 2))), value((1, 2)), 40);
    let mut bank = RustFlowCache::default();
    bank.insert(source.clone())?;
    for (end, regular) in [((3, 4), true), ((3, 2), false)] {
        let single = flow.transport_from(&source, &at(end), range, &o, &context);
        let checked = flow.evaluate_to(
            &mut bank,
            &at(end),
            range,
            &options(20, 20),
            &context,
            &policy(),
        );
        assert_eq!(single.is_ok(), regular, "{end:?}");
        assert_eq!(checked.is_ok(), regular, "{end:?}");
        if let Ok(single) = single {
            covered(&single.boundary, &value(end));
        }
    }
    // 1 / (r + 1) is regular at x = 1 on the principal sheet alone.
    let flow = RustFlow::new_algebraic(
        system(&[("x", &[&["1/(r+1)"]])], &[("r", "x")]),
        &[atom("g(2)")],
        &Atom::one(),
        Prescription::PlusI0,
        "x > 1 or 0 < x < 1",
    )?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let value = |x: (i64, i64)| {
        // y' = y / (1 + r): y = exp(2 r - 2 log(1 + r))
        let r = P.pow(&ratio(x.0, x.1), &ratio(1, 2));
        let logarithm = P.log(&P.add(&P.i(1), &r));
        vec![vec![P.exp(&P.scale(&P.sub(&r, &logarithm), 2, 1))]]
    };
    let start = CachedPoint::Exact(at((1, 2))).with_root_germ(sheets.clone())?;
    let source = boundary(&flow, start, value((1, 2)), 40);
    let mut bank = RustFlowCache::default();
    bank.insert(source.clone())?;
    for (end, regular) in [((3, 4), true), ((3, 2), false)] {
        let single = flow.transport_from(&source, &at(end), &sheets, range, &o, &context);
        let checked = flow.evaluate_to(
            &mut bank,
            &at(end),
            &sheets,
            range,
            &options(20, 20),
            &context,
            &policy(),
        );
        assert_eq!(single.is_ok(), regular, "{end:?}");
        assert_eq!(checked.is_ok(), regular, "{end:?}");
        if let Ok(single) = single {
            covered(&single.boundary, &value(end));
        }
    }
    Ok(())
}

/// Any number of threads can use one flow: the results are the sequential ones.
#[test]
fn concurrent_transports_are_bitwise_the_sequential_ones() -> Result<()> {
    let flow = root_flow();
    let context = RunContext::default();
    let range = EpsilonRange::new(0, 1)?;
    let sheets = germ(&[("r", RootSheet::Principal)]);
    let source = root_boundary(&flow, (3, 2), 30);
    let destinations = (0..12)
        .map(|k| point(&[("x", &format!("{}/7", 11 + 3 * k))]))
        .collect::<Vec<_>>();
    let run = |destination: &BTreeMap<Symbol, Atom>| {
        flow.transport_from(
            &source,
            destination,
            &sheets,
            range,
            &options(16, 6),
            &context,
        )
        .unwrap()
        .boundary
    };
    let sequential = destinations.iter().map(run).collect::<Vec<_>>();
    if !LicenseManager::is_licensed() {
        return Ok(());
    }
    let concurrent = std::thread::scope(|scope| {
        let threads = destinations
            .iter()
            .map(|destination| scope.spawn(move || run(destination)))
            .collect::<Vec<_>>();
        threads
            .into_iter()
            .map(|thread| thread.join().unwrap())
            .collect::<Vec<_>>()
    });
    for (a, b) in sequential.iter().zip(&concurrent) {
        assert_eq!(a.coefficients, b.coefficients);
        assert_eq!(
            a.accuracy.comparison_errors(),
            b.accuracy.comparison_errors()
        );
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// The double-double domain
// ---------------------------------------------------------------------------

/// `y_1 = c (1 + x)^2 + ...`: constants, boundary values and entries across the
/// binary64 range. Double-double arithmetic is used only inside its domain, and
/// every completed transport lies within its reported errors.
#[test]
fn extreme_constants_and_boundaries_stay_within_their_errors() {
    let ten = |k: i32| P.powi(&P.i(10), i64::from(k));
    let mut double = 0;
    let mut precise = 0;
    for constant in [-330, -305, -200, -121, -119, -30, 0, 30, 119, 121, 200, 300] {
        // y_0' = 2/(1+x) y_0, y_1' = c/(1+x) y_0 (+ eps log).
        let coefficient = format!("10^({constant})/(1+x)");
        let s = system(
            &[("x", &[&["2/(1+x)", "0"], &[&coefficient, "eps/(1+x)"]])],
            &[],
        );
        let kernel = kernel(&s, 2);
        for magnitude in [-300, -121, -100, 0, 100, 121, 300] {
            // y_0 = a (1 + x)^2 and y_1 at order zero c a ((1 + x)^2 - 4) / 2.
            let a = P.scale(&ten(magnitude), 1, 3);
            let values = |u: i64| {
                // At x = u - 1.
                let square = P.mul(&a, &P.i(u * u));
                let c = P.mul(&a, &ten(constant));
                let first = P.scale(&P.mul(&c, &P.i(u * u - 4)), 1, 2);
                // y_1^(1)' = y_1^(0) / (1 + x): the integral of
                // c a (w^2 - 4) / (2 w) from w = 2.
                let w = P.i(u);
                let logarithm = P.log(&P.scale(&w, 1, 2));
                let second = P.mul(
                    &c,
                    &P.sub(&P.scale(&P.i(u * u - 4), 1, 4), &P.scale(&logarithm, 2, 1)),
                );
                vec![vec![square, first], vec![P.zero(), second]]
            };
            let start = point(&[("x", "1")]);
            let end = point(&[("x", "4")]);
            let (at_start, at_end) = (values(2), values(5));
            for (digits, guard) in [(16, 4), (30, 10)] {
                for complete in [true, false] {
                    let errors = zero_errors(&at_start);
                    let request = KernelRequest::new(&start, &end, None, &at_start, &errors, 60)
                        .with_complete_errors(complete);
                    match kernel.transport(
                        &request,
                        &options(digits, guard),
                        &RunContext::default(),
                    ) {
                        Ok(solution) => {
                            let what =
                                format!("10^{constant} times 10^{magnitude} {digits}+{guard}");
                            check(&solution, &at_end, &what);
                            let bits = solution.diagnostics.working_bits;
                            if bits == 106 {
                                double += 1;
                                // Constants and boundaries inside the domain.
                                assert!(constant.abs() <= 120 && magnitude <= 120, "{what}");
                            } else {
                                precise += 1;
                            }
                        }
                        Err(
                            Error::Accuracy(_)
                            | Error::Numerical(_)
                            | Error::InsufficientPrecision { .. },
                        ) => {}
                        Err(error) => panic!("{error}"),
                    }
                }
            }
        }
    }
    assert!(double > 10 && precise > 50, "{double} {precise}");
}

/// Zero, NaN and negative errors, wrong dimensions and too many orders.
#[test]
fn invalid_requests_are_rejected() {
    let s = system(&[("x", &[&["1/x"]])], &[]);
    let kernel = kernel(&s, 2);
    let start = point(&[("x", "1")]);
    let end = point(&[("x", "2")]);
    let verified = std::cell::Cell::new(40);
    let run = |values: &[Vec<C>], errors: &[Vec<Float>], o: &FlowOptions| {
        kernel.transport(
            &KernelRequest::new(&start, &end, None, values, errors, verified.get()),
            o,
            &RunContext::default(),
        )
    };
    let o = options(16, 4);
    let one = vec![vec![P.i(1)]];
    let zero = vec![vec![Float::with_val(64, 0)]];
    run(&one, &zero, &o).unwrap();
    for error in [f64::NAN, f64::INFINITY, -1e-300] {
        assert!(matches!(
            run(&one, &[vec![Float::with_val(64, error)]], &o),
            Err(Error::InvalidInput(_))
        ));
    }
    let nan = vec![vec![C::new(Float::with_val(100, f64::NAN), P.real(0))]];
    assert!(matches!(run(&nan, &zero, &o), Err(Error::InvalidInput(_))));
    assert!(matches!(run(&[], &[], &o), Err(Error::InvalidInput(_))));
    assert!(matches!(
        run(&[vec![P.i(1), P.i(1)]], &zero, &o),
        Err(Error::InvalidInput(_))
    ));
    let three = vec![vec![P.i(1)]; 3];
    assert!(matches!(
        run(
            &three,
            &[zero[0].clone(), zero[0].clone(), zero[0].clone()],
            &o
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        run(&one, &zero, &options(50, 4)),
        Err(Error::Accuracy(_))
    ));
    verified.set(400);
    assert!(matches!(
        run(&one, &zero, &options(250, 100)),
        Err(Error::Unsupported(_))
    ));
    // Wrong points. Complex ones are points like any other (tests/algebraic_complex_paths.rs);
    // a coordinate that is not a number is not.
    for wrong in [
        point(&[("y", "1")]),
        point(&[("x", "1"), ("y", "1")]),
        point(&[("x", "1+a")]),
    ] {
        assert!(
            kernel
                .transport(
                    &KernelRequest::new(&wrong, &end, None, &one, &zero, 40),
                    &o,
                    &RunContext::default(),
                )
                .is_err()
        );
    }
    // A germ where no root is registered.
    assert!(matches!(
        kernel.transport(
            &KernelRequest::new(&start, &end, Some(&germ(&[])), &one, &zero, 40),
            &o,
            &RunContext::default(),
        ),
        Err(Error::InvalidInput(_))
    ));
    // The step budget.
    let few = FlowOptions {
        max_steps: 1,
        ..options(16, 4)
    };
    let far = point(&[("x", "1000")]);
    assert!(matches!(
        kernel.transport(
            &KernelRequest::new(&start, &far, None, &one, &zero, 40),
            &few,
            &RunContext::default(),
        ),
        Err(Error::Limit(_))
    ));
}

// ---------------------------------------------------------------------------
// Canonical systems and the unequal-mass banana
// ---------------------------------------------------------------------------

/// The mixed QCD-electroweak Higgs+jet families, given as the derivatives of
/// their letters: the canonical kernel is a special case.
#[test]
fn canonical_systems_agree_with_the_canonical_kernel() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("../fixtures/gg-hg/full-systems.json")).unwrap();
    let p = Precision::decimal(140).unwrap();
    let context = RunContext::default();
    let list = |value: &serde_json::Value| value.as_array().unwrap().clone();
    let text = |value: &serde_json::Value| value.as_str().unwrap().to_owned();
    let epsilon = symbol("eps");
    let variables = ["s", "t", "b"].map(symbol);
    for family in list(&fixture["systems"]) {
        let n = family["dimension"].as_u64().unwrap() as usize;
        let letters = list(&family["letters"])
            .iter()
            .map(|a| atom(&text(a)))
            .collect::<Vec<_>>();
        let mut matrices = vec![vec![vec![Atom::new(); n]; n]; letters.len()];
        for row in list(&family["matrix_entries"]) {
            let letter = row["letter"].as_u64().unwrap() as usize - 1;
            for entry in list(&row["entries"]) {
                let [i, j] = [0, 1].map(|k| entry[k].as_u64().unwrap() as usize - 1);
                matrices[letter][i][j] = atom(&text(&entry[2]));
            }
        }
        let roots = list(&family["roots"])
            .iter()
            .map(|root| SquareRoot {
                symbol: symbol(&text(&root["name"])),
                radicand: atom(&text(&root["radicand"])),
            })
            .collect::<Vec<_>>();
        let canonical =
            CanonicalAlgebraicSystem::new(epsilon, &variables, &letters, &matrices, roots.clone())
                .unwrap()
                .kernel()
                .unwrap();
        let mut derivatives = BTreeMap::new();
        for variable in variables {
            let mut output = vec![vec![Atom::new(); n]; n];
            for (letter, matrix) in letters.iter().zip(&matrices) {
                let mut derivative = letter.derivative(variable);
                for root in &roots {
                    derivative += letter.derivative(root.symbol)
                        * root.radicand.derivative(variable)
                        / (Atom::var(root.symbol) * Atom::num(2));
                }
                let dlog = (derivative / letter).together().cancel();
                for (row, source) in output.iter_mut().zip(matrix) {
                    for (entry, coefficient) in row.iter_mut().zip(source) {
                        if !coefficient.is_zero() {
                            *entry += Atom::var(epsilon) * coefficient * &dlog;
                        }
                    }
                }
            }
            derivatives.insert(variable, output);
        }
        let kernel = AlgebraicKernel::new(
            &AlgebraicKinematicSystem {
                epsilon,
                derivatives,
                roots,
            },
            5,
            1,
            &context,
        )
        .unwrap();
        assert!(kernel.coupled_blocks().is_empty());
        let cases = list(&fixture["cases"])
            .into_iter()
            .filter(|case| case["family"] == family["family"])
            .collect::<Vec<_>>();
        let coordinates = |case: &serde_json::Value, name: &str| -> BTreeMap<Symbol, Atom> {
            variables
                .iter()
                .zip(list(&case[name]))
                .map(|(&symbol, value)| (symbol, atom(&text(&value))))
                .collect()
        };
        let numbers = |value: &serde_json::Value| -> Vec<Vec<C>> {
            list(value)
                .iter()
                .map(|row| {
                    list(row)
                        .iter()
                        .map(|z| p.parse(&text(&z["real"]), &text(&z["imaginary"])).unwrap())
                        .collect()
                })
                .collect()
        };
        let mut transports = 0;
        for (number, case) in cases.iter().enumerate() {
            let start = coordinates(case, "start");
            let sheets = RootGerm {
                sheets: list(&family["roots"])
                    .iter()
                    .zip(list(&case["source_root_germs"]))
                    .map(|(root, sheet)| {
                        let sheet = match sheet.as_str().unwrap() {
                            "principal" => RootSheet::Principal,
                            _ => RootSheet::Opposite,
                        };
                        (symbol(&text(&root["name"])), sheet)
                    })
                    .collect(),
            };
            let sheets = (!sheets.sheets.is_empty()).then_some(&sheets);
            let values = numbers(&case["source_values"]);
            let errors = list(&case["source_errors"])
                .iter()
                .map(|row| {
                    list(row)
                        .iter()
                        .map(|x| p.parse(&text(x), "0").unwrap().re)
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            // The recorded destination and the starts of the other records.
            let mut destinations = vec![(
                coordinates(case, "destination"),
                Some(numbers(&case["reference_values"])),
            )];
            for other in &cases {
                if other["permutation"] == case["permutation"]
                    && other["source_root_germs"] == case["source_root_germs"]
                    && other["label"] != case["label"]
                    && coordinates(other, "start") != start
                {
                    destinations.push((coordinates(other, "start"), None));
                }
            }
            // A second, distant destination for a few cases only.
            let most = if number < 2 { 2 } else { 1 };
            for (end, reference) in destinations.into_iter().take(most) {
                let request = KernelRequest::new(&start, &end, sheets, &values, &errors, 24);
                let near = reference.is_some();
                for (digits, guard) in [(16, 4), (16, 8), (20, 20)] {
                    if !near && guard != 8 {
                        continue;
                    }
                    let o = options(digits, guard);
                    let (ours, theirs) = match (
                        kernel.transport(&request, &o, &context),
                        canonical.transport(&request, &o, &context),
                    ) {
                        (Ok(ours), Ok(theirs)) => (ours, theirs),
                        // A condition of the path is decided alike.
                        (Err(Error::Unsupported(_)), Err(Error::Unsupported(_))) => continue,
                        (ours, theirs) => panic!("{:?} {:?}", ours.err(), theirs.err()),
                    };
                    transports += 1;
                    assert_eq!(ours.germ, theirs.germ);
                    for e in 0..values.len() {
                        for i in 0..n {
                            let difference = p
                                .norm(&p.sub(&ours.coefficients[e][i], &theirs.coefficients[e][i]));
                            let allowed = ours.transport_errors[e][i].clone()
                                + &theirs.transport_errors[e][i];
                            assert!(
                                difference <= allowed,
                                "{} {digits}+{guard} order {e} component {i}: {difference} {allowed}",
                                case["label"]
                            );
                            if let Some(reference) = &reference {
                                let difference =
                                    p.norm(&p.sub(&ours.coefficients[e][i], &reference[e][i]));
                                assert!(
                                    difference
                                        <= ours.transport_errors[e][i].clone() + p.tolerance(40)
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(
            transports >= 3 * cases.len(),
            "{transports} of {}",
            cases.len()
        );
    }
}

/// A line of the banana and the fractions of it between which a segment runs.
type BananaSegment<'a> = (&'a str, (i64, i64), (i64, i64));

/// The three-loop banana with unequal masses on its recorded lines, 15 masters
/// with a coupled `A_0`, against the general transport of the compiled lines.
fn banana_segments(segments: &[BananaSegment<'_>], digits: u32) {
    use std::time::Instant;
    use symbolica_amflow::diffexp::{EpsilonBoundary, EpsilonSystem};
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("../fixtures/diffexp/banana-unequal.json")).unwrap();
    let context = RunContext::default();
    let reference_digits = digits;
    let p = Precision::decimal(digits + 15).unwrap();
    for &(line, a, b) in segments {
        let matrices = fixture["lines"][line]["matrix_by_epsilon"]
            .as_array()
            .unwrap()
            .iter()
            .map(|matrix| {
                matrix
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|row| {
                        row.as_array()
                            .unwrap()
                            .iter()
                            .map(|a| atom(&a.as_str().unwrap().replace('[', "(").replace(']', ")")))
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let (n, orders) = (matrices[0].len(), matrices.len());
        let x = symbol("x");
        let eps = atom("eps");
        let mut total = vec![vec![Atom::new(); n]; n];
        for (e, matrix) in matrices.iter().enumerate() {
            for (row, source) in total.iter_mut().zip(matrix) {
                for (entry, a) in row.iter_mut().zip(source) {
                    if !a.is_zero() {
                        *entry += a * eps.pow(Atom::num(e as i64));
                    }
                }
            }
        }
        let clock = Instant::now();
        let kernel = AlgebraicKernel::new(
            &AlgebraicKinematicSystem {
                epsilon: symbol("eps"),
                derivatives: BTreeMap::from([(x, total)]),
                roots: Vec::new(),
            },
            orders,
            1,
            &context,
        )
        .unwrap();
        let construction = clock.elapsed();
        assert!(kernel.coupled_blocks().iter().any(|&size| size > 1));
        let values = (0..orders)
            .map(|e| {
                (0..n)
                    .map(|i| {
                        let re =
                            Rational::from(((7 * i + 3 * e) as i64 - 20, (e + 2 * i + 1) as i64));
                        let im = Rational::from((e as i64 - 2, (i + 1) as i64));
                        C::new(p.rational(&re).re, p.rational(&im).re)
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let (start, end) = (p.scale(&p.i(a.0), 1, a.1), p.scale(&p.i(b.0), 1, b.1));
        let clock = Instant::now();
        let compiled = EpsilonSystem {
            variable: x,
            matrices,
        }
        .compile(p, &Default::default())
        .unwrap();
        let compilation = clock.elapsed();
        let clock = Instant::now();
        let route = compiled.plan_path(&start, &end, 1).unwrap();
        let general = compiled
            .transport(
                &EpsilonBoundary {
                    point: start,
                    leading: 0,
                    coefficients: values.clone(),
                },
                &route,
                &FlowOptions {
                    digits,
                    guard_digits: 15,
                    series_order: 3 * digits as usize,
                    ..Default::default()
                },
                &context,
                false,
            )
            .unwrap();
        let reference = clock.elapsed();
        let at = |v: (i64, i64)| point(&[("x", &format!("{}/{}", v.0, v.1))]);
        for (digits, guard) in [(16, 8), (30, 12)] {
            let errors = zero_errors(&values);
            let clock = Instant::now();
            let solution = kernel
                .transport(
                    &KernelRequest::new(&at(a), &at(b), None, &values, &errors, 45)
                        .with_complete_errors(true),
                    &options(digits, guard),
                    &context,
                )
                .unwrap_or_else(|error| panic!("{line} {a:?} {b:?} {digits}+{guard}: {error}"));
            println!(
                "{line} {a:?} -> {b:?}: kernel {construction:.2?}, {digits}+{guard} {:.2?} ({} charts); general compile {compilation:.2?}, transport {reference:.2?}",
                clock.elapsed(),
                solution.diagnostics.steps,
            );
            for e in 0..orders {
                for i in 0..n {
                    let difference =
                        p.norm(&p.sub(&solution.coefficients[e][i], &general.coefficients[e][i]));
                    let scale = p.norm(&general.coefficients[e][i]).to_f64().max(1.0);
                    let reference = 10.0_f64.powi(-(reference_digits as i32));
                    let allowed = solution.errors[e][i].to_f64() + reference * scale;
                    assert!(
                        difference.to_f64() <= allowed,
                        "{line} {a:?} {b:?} {digits}+{guard} order {e} component {i}: {difference} {allowed:e}"
                    );
                }
            }
        }
    }
}

#[test]
fn the_unequal_banana_agrees_with_the_general_transport() {
    banana_segments(&[("physical_psq", (1, 2), (2, 1))], 20);
}

#[test]
#[ignore = "more lines and segments of the unequal banana, minutes; run in release mode"]
fn the_unequal_banana_agrees_with_the_general_transport_everywhere() {
    banana_segments(
        &[
            ("mass_deformation_half", (0, 1), (1, 1)),
            ("mass_deformation_half", (1, 1), (-1, 2)),
            ("mass_deformation_half", (1, 2), (3, 2)),
            ("mass_deformation_50", (0, 1), (1, 1)),
            ("mass_deformation_50", (1, 1), (5, 1)),
            ("physical_psq", (1, 2), (19, 5)),
            ("physical_psq", (4, 1), (27, 5)),
            ("physical_psq", (15, 2), (13, 2)),
            ("physical_psq", (8, 1), (20, 1)),
            ("physical_psq", (25, 1), (50, 1)),
        ],
        27,
    );
}
