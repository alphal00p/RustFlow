use super::*;
use std::sync::Arc;
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::poly::PolyVariable;

type Q = RationalPolynomial<IntegerRing, u16>;

fn variables() -> Arc<Vec<PolyVariable>> {
    Arc::new(vec![PolyVariable::Symbol(symbol!(
        "modular_replay_tests::x"
    ))])
}

fn parse(text: &str) -> Q {
    Atom::parse(text, "modular_replay_tests", Default::default())
        .unwrap()
        .to_rational_polynomial(&Q, &Z, Some(variables()))
}

fn fraction(q: &Q) -> Fraction {
    Fraction {
        numerator: dense(&q.numerator, Some(0)).unwrap(),
        denominator: dense(&q.denominator, Some(0)).unwrap(),
    }
}

/// Nodes in post-order: `Leaf(i)` or `Rule(&[(child, coefficient)])`.
enum Node<'a> {
    Leaf(u32),
    Rule(&'a [(u32, usize)]),
}

struct Case {
    program: Program,
    coefficients: Vec<Q>,
    nodes: Vec<Vec<(u32, usize)>>,
}

fn program(nodes: &[Node<'_>], coefficients: &[&str], roots: &[u32], leaves: usize) -> Case {
    let coefficients = coefficients.iter().map(|c| parse(c)).collect::<Vec<_>>();
    let mut program = Program {
        offsets: vec![0],
        leaf: Vec::new(),
        children: Vec::new(),
        coefficient: Vec::new(),
        coefficients: coefficients.iter().map(fraction).collect(),
        roots: roots.to_vec(),
        leaves,
    };
    let mut rules = Vec::new();
    for node in nodes {
        match node {
            Node::Leaf(i) => {
                program.leaf.push(*i);
                rules.push(Vec::new());
            }
            Node::Rule(edges) => {
                program.leaf.push(NO_LEAF);
                for (child, c) in *edges {
                    program.children.push(*child);
                    program.coefficient.push(*c as u32);
                }
                rules.push(edges.to_vec());
            }
        }
        program.offsets.push(program.children.len() as u32);
    }
    Case {
        program,
        coefficients,
        nodes: rules,
    }
}

impl Case {
    /// Exact rows by rational-function arithmetic over `Q(x)`.
    fn exact(&self) -> Vec<Vec<Q>> {
        let zero = parse("0");
        let one = parse("1");
        let mut values: Vec<Vec<Q>> = Vec::new();
        for (node, edges) in self.nodes.iter().enumerate() {
            let leaf = self.program.leaf[node];
            let mut row = vec![zero.clone(); self.program.leaves];
            if leaf != NO_LEAF {
                row[leaf as usize] = one.clone();
            } else {
                for (child, c) in edges {
                    for (l, v) in values[*child as usize].iter().enumerate() {
                        row[l] = &row[l] + &(&self.coefficients[*c] * v);
                    }
                }
            }
            values.push(row);
        }
        self.program
            .roots
            .iter()
            .map(|r| values[*r as usize].clone())
            .collect()
    }

    fn assert_rows(&self, rows: &Rows) {
        let exact = self.exact();
        assert_eq!(rows.len(), exact.len());
        for (row, expected) in rows.iter().zip(&exact) {
            let nonzero = expected
                .iter()
                .enumerate()
                .filter(|(_, q)| !q.is_zero())
                .map(|(l, _)| l as u32)
                .collect::<Vec<_>>();
            assert_eq!(row.iter().map(|(l, _)| *l).collect::<Vec<_>>(), nonzero);
            for (leaf, f) in row {
                assert_eq!(&to_q(f), &expected[*leaf as usize]);
                assert!(f.denominator.last().unwrap().is_one());
            }
        }
    }
}

fn to_q(f: &Function) -> Q {
    let x = Atom::var(symbol!("modular_replay_tests::x"));
    let poly = |c: &[Rational]| {
        c.iter().enumerate().fold(Atom::num(0), |sum, (k, c)| {
            sum + Atom::num(c.clone()) * x.clone().pow(Atom::num(k as i64))
        })
    };
    (poly(&f.numerator) / poly(&f.denominator)).to_rational_polynomial(&Q, &Z, Some(variables()))
}

fn ok() -> Result<()> {
    Ok(())
}

#[test]
fn reconstructs_tricky_rational_rows_exactly() {
    // Huge coefficients above 2^128, signs, poles at small integers, high
    // degree, a degree drop by cancellation and an identically zero entry.
    let coefficients = [
        "(3^100*x^3 - 5)/(x*(x-1)*(x-2))",
        "-(7^60*x^2 + 2^130)/((x+3)^2*(2*x-1))",
        "(x^20 - 11^40*x + 1)/(x^7 + 13)",
        "-x/(x-1)",
        "x/(x-1) + 1/17^30",
        "(x+1)^9/(x-2)^4",
        "5/(x^2+1)",
        "1",
    ];
    let case = program(
        &[
            Node::Leaf(0),
            Node::Leaf(1),
            Node::Leaf(2),
            Node::Rule(&[(0, 0), (1, 1)]),
            Node::Rule(&[(3, 2), (1, 3), (2, 6)]),
            // Coefficients 3 and 4 nearly cancel on leaf 1.
            Node::Rule(&[(4, 5), (1, 4), (3, 7)]),
            // Identically zero on leaf 2.
            Node::Rule(&[(2, 3), (2, 4), (0, 7)]),
            Node::Rule(&[(5, 6), (6, 0)]),
        ],
        &coefficients,
        &[5, 6, 7, 3],
        3,
    );
    let mut telemetry = Telemetry::default();
    let rows = replay(&case.program, &mut telemetry, &ok).unwrap().unwrap();
    case.assert_rows(&rows);
    assert!(telemetry.primes >= 3, "{telemetry:?}");
    assert!(telemetry.max_degree >= 20, "{telemetry:?}");
}

#[test]
fn reconstructs_constant_fibers() {
    let case = program(
        &[
            Node::Leaf(0),
            Node::Leaf(1),
            Node::Rule(&[(0, 0), (1, 1)]),
            Node::Rule(&[(2, 1), (0, 2)]),
        ],
        &["-2^200/3^90", "7/5", "1/160000"],
        &[2, 3],
        2,
    );
    let mut telemetry = Telemetry::default();
    let rows = replay(&case.program, &mut telemetry, &ok).unwrap().unwrap();
    case.assert_rows(&rows);
    assert_eq!(telemetry.max_degree, 0);
}

#[test]
fn verification_rejects_corrupted_rows() {
    let case = program(
        &[
            Node::Leaf(0),
            Node::Leaf(1),
            Node::Rule(&[(0, 0), (1, 1)]),
            Node::Rule(&[(2, 2), (1, 0)]),
        ],
        &["(x^2-1)/(x+5)", "-3/(x*(x-4))", "x^3 + 2^100"],
        &[2, 3],
        2,
    );
    let mut telemetry = Telemetry::default();
    let rows = reconstruct(&case.program, &mut telemetry, &ok)
        .unwrap()
        .unwrap();
    assert!(verify(&case.program, &rows, &ok).unwrap());
    // One wrong coefficient.
    let mut corrupted = rows.clone();
    let c = &mut corrupted[1][0].1.numerator[0];
    *c = &*c + &Rational::from((1, 1_000_003));
    assert!(!verify(&case.program, &corrupted, &ok).unwrap());
    // A dropped nonzero leaf.
    let mut dropped = rows.clone();
    dropped[0].pop();
    assert!(!verify(&case.program, &dropped, &ok).unwrap());
    // A spurious entry on an absent leaf.
    let mut spurious = rows.clone();
    spurious[0].retain(|(l, _)| *l == 0);
    spurious[0].push((
        1,
        Function {
            numerator: vec![Rational::one()],
            denominator: vec![Rational::one()],
        },
    ));
    let mut extra = rows;
    extra[0] = spurious[0].clone();
    assert!(!verify(&case.program, &extra, &ok).unwrap());
}

#[test]
fn rational_function_reconstruction_over_a_prime_field() {
    let field = Zp64::new(primes(false)[0]);
    let e = |v: i64| (&Integer::from(v)).to_finite_field(&field);
    // (x^2 - 3) / (x - 1)^2 / (x + 2), monic denominator.
    let r = [e(-3), e(0), e(1)];
    let t = {
        // (x^2 - 2x + 1)(x + 2) = x^3 - 3x + 2
        [e(2), e(-3), e(0), e(1)]
    };
    let xs = (10..20).map(e).collect::<Vec<_>>();
    let ys = xs
        .iter()
        .map(|x| {
            field.mul(
                evaluate_poly(&field, &r, *x),
                field.inv(&evaluate_poly(&field, &t, *x)),
            )
        })
        .collect::<Vec<_>>();
    let interpolation = Interpolation::new(&field, &xs);
    let p = interpolation.polynomial(&field, &xs, &ys);
    for (x, y) in xs.iter().zip(&ys) {
        assert_eq!(evaluate_poly(&field, &p, *x), *y);
    }
    let (n, d) = rational_function(&field, &interpolation.vanishing, &p).unwrap();
    assert_eq!(n, r.to_vec());
    assert_eq!(d, t.to_vec());
    // Too few points for a degree (2, 3) function: no confident candidate.
    let few = Interpolation::new(&field, &xs[..6]);
    let p = few.polynomial(&field, &xs[..6], &ys[..6]);
    assert!(
        rational_function(&field, &few.vanishing, &p).is_none_or(|c| c != (r.to_vec(), t.to_vec()))
    );
}

#[test]
fn singular_points_are_skipped() {
    // Every coefficient has a pole; points there must never be used.
    let case = program(
        &[
            Node::Leaf(0),
            Node::Rule(&[(0, 0)]),
            Node::Rule(&[(1, 1), (0, 1)]),
        ],
        &["1/(x-3)", "(x-3)/(x^2-2)"],
        &[1, 2],
        1,
    );
    let mut telemetry = Telemetry::default();
    let rows = replay(&case.program, &mut telemetry, &ok).unwrap().unwrap();
    case.assert_rows(&rows);
}
