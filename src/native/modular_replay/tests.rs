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

fn bounds(program: &Program) -> Vec<proof::RowBound> {
    let mut telemetry = proof::ProofTelemetry::default();
    proof::row_bounds(program, &mut telemetry, &ok)
        .unwrap()
        .unwrap()
}

fn proves(program: &Program, rows: &Rows) -> bool {
    let mut telemetry = proof::ProofTelemetry::default();
    let bounds = bounds(program);
    proof::prove(
        program,
        &bounds,
        rows,
        &mut telemetry,
        proof::MAX_PROOF_WORK,
        &ok,
    )
    .unwrap()
    .is_ok()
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
    let rows = replay(&case.program, &mut telemetry, proof::MAX_PROOF_WORK, &ok)
        .unwrap()
        .unwrap();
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
    let rows = replay(&case.program, &mut telemetry, proof::MAX_PROOF_WORK, &ok)
        .unwrap()
        .unwrap();
    case.assert_rows(&rows);
    assert_eq!(telemetry.max_degree, 0);
}

#[test]
fn proof_rejects_corrupted_rows() {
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
    assert!(proves(&case.program, &rows));
    // One wrong coefficient.
    let mut corrupted = rows.clone();
    let c = &mut corrupted[1][0].1.numerator[0];
    *c = &*c + &Rational::from((1, 1_000_003));
    assert!(!proves(&case.program, &corrupted));
    // A dropped nonzero leaf.
    let mut dropped = rows.clone();
    dropped[0].pop();
    assert!(!proves(&case.program, &dropped));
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
    assert!(!proves(&case.program, &extra));
}

#[test]
fn rational_function_reconstruction_over_a_prime_field() {
    let field = Zp64::new(primes()[0]);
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
    let rows = replay(&case.program, &mut telemetry, proof::MAX_PROOF_WORK, &ok)
        .unwrap()
        .unwrap();
    case.assert_rows(&rows);
}

/// A nonzero entry whose every coefficient is divisible by the first
/// reconstruction prime and the first two former verification primes looks
/// identically zero to all three; its proven height demands more primes.
#[test]
fn entries_vanishing_modulo_every_sampled_prime_are_never_dropped() {
    let product = Integer::from(primes()[0])
        * Integer::from(proof::proof_prime(0))
        * Integer::from(proof::proof_prime(1));
    let leaf = format!("{product}");
    let mut nodes = vec![Node::Leaf(0)];
    let first = [(0u32, 0usize)];
    nodes.push(Node::Rule(&first));
    let chain = (1..=128u32).map(|k| [(k, 1usize)]).collect::<Vec<_>>();
    for edge in &chain {
        nodes.push(Node::Rule(edge));
    }
    for coefficients in [vec![leaf.as_str(), "1"], vec![&format!("{product}*x"), "1"]] {
        let case = program(&nodes, &coefficients, &[129], 1);
        let mut telemetry = Telemetry::default();
        match replay(&case.program, &mut telemetry, proof::MAX_PROOF_WORK, &ok).unwrap() {
            Ok(rows) => case.assert_rows(&rows),
            Err(decline) => assert_eq!(decline, Decline::Verification, "{telemetry:?}"),
        }
        // Without the proof, reconstruction alone returns the false zero.
        let rows = reconstruct(&case.program, &mut Telemetry::default(), &ok)
            .unwrap()
            .unwrap();
        assert!(rows[0].is_empty());
        assert!(!proves(&case.program, &rows));
        assert!(telemetry.proof.max_bits > 180.0, "{telemetry:?}");
    }
}

/// The proven bounds dominate the exact rows' denominators and numerators.
#[test]
fn row_bounds_dominate_exact_rows() {
    let coefficients = [
        "(3^100*x^3 - 5)/(x*(x-1)*(x-2))",
        "-(7^60*x^2 + 2^130)/((x+3)^2*(2*x-1))",
        "(x^20 - 11^40*x + 1)/(x^7 + 13)",
        "-x/(x-1)",
        "1/(6*x - 6)",
        "(x+1)^9/(x-2)^4",
    ];
    let case = program(
        &[
            Node::Leaf(0),
            Node::Leaf(1),
            Node::Rule(&[(0, 0), (1, 1)]),
            Node::Rule(&[(2, 2), (1, 3), (0, 4)]),
            Node::Rule(&[(3, 5), (2, 4), (3, 3)]),
        ],
        &coefficients,
        &[2, 3, 4],
        2,
    );
    let bounds = bounds(&case.program);
    for (bound, row) in bounds.iter().zip(case.exact()) {
        for entry in row.iter().filter(|q| !q.is_zero()) {
            let n = dense(&entry.numerator, Some(0)).unwrap();
            let d = dense(&entry.denominator, Some(0)).unwrap();
            // deg(D_t row) = deg D_t - deg d + deg n, with d | D_t.
            assert!(d.len() - 1 <= bound.denominator_degree);
            assert!(
                n.len() - 1 + bound.denominator_degree - (d.len() - 1) <= bound.numerator_degree,
                "{bound:?}"
            );
        }
    }
}

#[test]
fn proof_bit_bounds_round_up() {
    for n in [1i64, 2, 3, 1 << 40, (1 << 52) + 1, (1 << 62) - 1] {
        let bound = proof::log2_up(&Integer::from(n));
        assert!(
            bound >= (n as f64).log2() && bound <= (n as f64).log2() + 1e-6,
            "{n}"
        );
    }
    let huge = Integer::from(3).pow(1000);
    let bound = proof::log2_up(&huge);
    assert!(bound >= 1000.0 * 3f64.log2() && bound < 1000.0 * 3f64.log2() + 1e-3);
    assert_eq!(proof::log2_up(&Integer::zero()), f64::NEG_INFINITY);
}

/// Pricing the backward pass never allocates a support bitset beyond the
/// replay budget: a huge leaf count propagates forward, and its values
/// decline for memory before any pass.
#[test]
fn huge_leaf_counts_are_priced_before_allocation() {
    assert_eq!(support_bytes(4, 64), Some(32));
    assert_eq!(support_bytes(usize::MAX, 1 << 20), None);
    // 7,000 nodes over 6.4 million leaves would need 5.6 GB of bitsets.
    assert!(support_bytes(7_000, 6_400_000).unwrap() > MAX_SUPPORT_BYTES);
    let mut case = program(
        &[Node::Leaf(0), Node::Rule(&[(0, 0)]), Node::Rule(&[(1, 0)])],
        &["x+1"],
        &[2],
        1,
    );
    case.program.leaves = 1 << 40;
    let pass = Pass::new(&case.program, &ok).unwrap();
    assert!(pass.forward);
    let mut telemetry = Telemetry::default();
    let outcome = replay(&case.program, &mut telemetry, proof::MAX_PROOF_WORK, &ok).unwrap();
    assert_eq!(outcome, Err(Decline::Memory));
    assert_eq!(value_bytes(&case.program, usize::MAX), None);
}

/// Integer contents sharing large primes are refined into a pairwise
/// coprime base, and every decomposition reproduces its input.
#[test]
fn integer_atoms_are_refined_into_a_coprime_base() {
    let product = |factors: &[i64]| {
        factors
            .iter()
            .fold(Integer::one(), |a, b| &a * &Integer::from(*b))
    };
    let ys = [
        product(&[4099, 4111]),
        product(&[4099, 4127]),
        product(&[4111, 4111, 4153]),
        product(&[4157]),
        product(&[4099, 4111, 4127]),
    ];
    let (base, decompositions) = proof::coprime_base(&ys, &ok).unwrap().unwrap();
    for (i, a) in base.iter().enumerate() {
        for b in &base[i + 1..] {
            assert!(a.gcd(b).is_one(), "{a} and {b}");
        }
    }
    for (y, parts) in ys.iter().zip(&decompositions) {
        let back = parts
            .iter()
            .fold(Integer::one(), |a, &(j, e)| &a * &base[j].pow(e as u64));
        assert_eq!(&back, y);
    }
    let mut sorted = base.clone();
    sorted.sort();
    assert_eq!(
        sorted,
        [4099, 4111, 4127, 4153, 4157].map(Integer::from).to_vec()
    );
    // Units and non-positive inputs are left alone.
    assert!(
        proof::coprime_base(&[Integer::one(), Integer::from(6)], &ok)
            .unwrap()
            .is_none()
    );
    assert!(
        proof::coprime_base(&[Integer::from(-6), Integer::from(6)], &ok)
            .unwrap()
            .is_none()
    );
}

/// Residual integer contents sharing a prime count it once in the proven
/// denominator: the bound of `1/(p q) a + 1/(p r) b` is `p q r`, not
/// `p^2 q r`. The rows are still proven exact.
#[test]
fn shared_residual_primes_are_bounded_once() {
    let case = program(
        &[
            Node::Leaf(0),
            Node::Leaf(1),
            Node::Rule(&[(0, 0), (1, 1)]),
            Node::Rule(&[(2, 2), (1, 1)]),
        ],
        &["1/(4099*4111)", "x/(4099*4127)", "(x+1)/(4111*4127)"],
        &[2, 3],
        2,
    );
    let bounds = bounds(&case.program);
    let lcm = (4099f64 * 4111.0 * 4127.0).log2();
    assert!(
        (bounds[0].denominator_bits - lcm).abs() < 1e-6,
        "{:?}",
        bounds[0]
    );
    // Node 3 adds 4111 * 4127 through node 2's cofactor: 4099 4111^2 4127^2.
    let deeper = (4099f64 * 4111.0 * 4111.0 * 4127.0 * 4127.0).log2();
    assert!(
        bounds[1].denominator_bits <= deeper + 1e-6,
        "{:?}",
        bounds[1]
    );
    let mut telemetry = Telemetry::default();
    let rows = replay(&case.program, &mut telemetry, proof::MAX_PROOF_WORK, &ok)
        .unwrap()
        .unwrap();
    case.assert_rows(&rows);
    assert!(proves(&case.program, &rows));
}

/// A chain whose atom exponent passes `i32::MAX` declines instead of
/// wrapping. Node 1 is `2^(2^14) L0 - 2^(2^14) L0` (exactly zero, but
/// bounded with atom `2` to the power `2^14`); each of the next `2^17 - 1`
/// edges multiplies by `2^(2^14)`, so the chain's exponent reaches `2^31`.
/// A wrapped `-2^31` would put `2^(2^31)` into the root's denominator
/// bound; the root `chain + L1` must keep its nonzero master `L1`.
#[test]
fn exponent_overflow_declines_modular_replay() {
    assert_eq!(proof::sum(&[(0, i32::MAX)], &[(0, 1)]), None);
    assert_eq!(proof::sum(&[(0, i32::MIN)], &[(0, -1)]), None);
    assert_eq!(
        proof::sum(&[(0, i32::MAX - 1)], &[(0, 1)]),
        Some(vec![(0, i32::MAX)])
    );
    let chain = 1usize << 17;
    let mut nodes = vec![Node::Leaf(0), Node::Leaf(1)];
    let first = [(0u32, 0usize), (0, 1)];
    nodes.push(Node::Rule(&first));
    let links = (0..chain - 1)
        .map(|k| [(2 + k as u32, 0usize)])
        .collect::<Vec<_>>();
    nodes.extend(links.iter().map(|l| Node::Rule(l)));
    let last = (nodes.len() - 1) as u32;
    let root = [(last, 2usize), (1, 2)];
    nodes.push(Node::Rule(&root));
    let root = (nodes.len() - 1) as u32;
    let case = program(&nodes, &["2^16384", "-2^16384", "1"], &[root], 2);
    let mut telemetry = proof::ProofTelemetry::default();
    assert_eq!(
        proof::row_bounds(&case.program, &mut telemetry, &ok).unwrap(),
        Err(Decline::Overflow)
    );
    let mut telemetry = Telemetry::default();
    let outcome = replay(&case.program, &mut telemetry, u128::MAX, &ok).unwrap();
    assert_eq!(outcome, Err(Decline::Overflow));
    assert!(!telemetry.admitted);
    // Overflowing bounds are never admitted on a later budget.
    assert_eq!(telemetry.proof.work, u128::MAX);
    // The exact replay the caller falls back to keeps the master.
    let exact = case.exact();
    assert!(exact[0][0].is_zero());
    assert_eq!(exact[0][1], parse("1"));
}

/// Bounding releases each node's atom map after its last parent: a chain
/// of distinct factors `x - j` holds `O(n)` live pairs, not `O(n^2)`, and a
/// budget below the live state declines before allocating past it.
#[test]
fn proof_bounds_release_atom_maps_and_respect_a_byte_budget() {
    let n = 1500usize;
    let coefficients = (0..n).map(|j| format!("x-{}", j + 1)).collect::<Vec<_>>();
    let coefficients = coefficients.iter().map(String::as_str).collect::<Vec<_>>();
    let mut nodes = vec![Node::Leaf(0)];
    let links = (0..n).map(|j| [(j as u32, j)]).collect::<Vec<_>>();
    nodes.extend(links.iter().map(|l| Node::Rule(l)));
    let case = program(&nodes, &coefficients, &[n as u32], 1);
    let mut telemetry = proof::ProofTelemetry::default();
    let bounds = proof::row_bounds(&case.program, &mut telemetry, &ok)
        .unwrap()
        .unwrap();
    assert_eq!(bounds[0].numerator_degree, n);
    // Holding every map would take sum_j 8 j = 9 MB; released, a few
    // maps of at most 8 n bytes remain live.
    let retained = 8 * n * (n + 1) / 2;
    assert!(
        telemetry.bounds_peak_bytes < retained / 20,
        "{} of {retained}",
        telemetry.bounds_peak_bytes
    );
    // A budget below the chain's live state declines for proof memory.
    let mut small = proof::ProofTelemetry::default();
    let budget = telemetry.bounds_peak_bytes - 1;
    assert_eq!(
        proof::row_bounds_within(&case.program, budget, &mut small, &ok).unwrap(),
        Err(Decline::ProofMemory)
    );
    assert!(small.bounds_peak_bytes <= budget);
}

/// An absurd height declines before planning one round per prime, and
/// planning stops once the work exceeds the budget and consults the
/// cancellation check.
#[test]
fn proof_planning_declines_absurd_rows_at_once() {
    let case = program(&[Node::Leaf(0), Node::Rule(&[(0, 0)])], &["x+1"], &[1], 1);
    let huge = proof::RowBound {
        denominator_degree: 0,
        denominator_bits: 0.0,
        numerator_degree: 1,
        numerator_bits: 1e9,
    };
    let bounds = vec![huge; 10_000];
    let started = std::time::Instant::now();
    let mut telemetry = proof::ProofTelemetry::default();
    let admitted = proof::admit(&case.program, &bounds, &mut telemetry, u128::MAX, &ok).unwrap();
    // Planning these rows (about 16 million primes each) would take minutes;
    // declining at once takes microseconds in a release build and a few
    // milliseconds in a dev build. A second leaves room for a loaded host
    // (Review E4 M2: the former 5 ms bound failed in every dev-profile run).
    let elapsed = started.elapsed();
    assert!(elapsed < std::time::Duration::from_secs(1), "declined after {elapsed:?}");
    assert_eq!(admitted, Err(Decline::Proof));
    assert_eq!(telemetry.work, u128::MAX);
    for bits in [f64::INFINITY, f64::NAN, 4096.0 * 62.0] {
        assert_eq!(proof::needed_primes(&[(1, bits)]), None, "{bits}");
    }
    assert_eq!(
        proof::needed_primes(&[(proof::MAX_PROOF_POINTS, 0.0)]),
        None
    );
    assert_eq!(
        proof::needed_primes(&[(1, f64::NEG_INFINITY), (1, 124.0)]),
        Some(vec![1, 3])
    );
    // 4,000 primes per row within the limits: planning stops after the
    // first round beyond the budget.
    let rows = vec![(100usize, 4000.0 * 62.0 - 1.0); 1000];
    let primes = proof::needed_primes(&rows).unwrap();
    let rounds = std::cell::Cell::new(0usize);
    let counting = || {
        rounds.set(rounds.get() + 1);
        Ok(())
    };
    let work = proof::plan(&case.program, &rows, &primes, &vec![1; 1000], 1, &counting).unwrap();
    assert!(work > 1);
    assert_eq!(rounds.get(), 0, "stopped in the first round");
    let work = proof::plan(
        &case.program,
        &rows,
        &primes,
        &vec![1; 1000],
        u128::MAX,
        &counting,
    )
    .unwrap();
    assert_eq!(rounds.get(), 4000 / 64, "checked every 64 rounds");
    // Matches the per-round formula: 104 points (13 lane groups) over one
    // edge and 1000 compared entries, plus one coefficient image.
    assert_eq!(work, 4000 * (104 * 1001 + 1));
    let cancelled = || Err(crate::Error::Cancelled);
    assert!(
        proof::plan(
            &case.program,
            &rows,
            &primes,
            &vec![1; 1000],
            u128::MAX,
            &cancelled
        )
        .is_err()
    );
}

/// [`sparse`] rebuilds the polynomial [`dense`] read, term for term, with
/// the active variable anywhere among the others, a constant, zero, and no
/// variables at all.
#[test]
fn sparse_inverts_dense_term_for_term() {
    let variables = Arc::new(
        [
            "modular_replay_tests::a",
            "modular_replay_tests::b",
            "modular_replay_tests::c",
        ]
        .map(|s| PolyVariable::Symbol(symbol!(s)))
        .to_vec(),
    );
    let polynomial = |text: &str, variables: &Arc<Vec<PolyVariable>>| {
        Atom::parse(text, "modular_replay_tests", Default::default())
            .unwrap()
            .to_polynomial::<_, u16>(&Z, Some(variables.clone()))
    };
    for (text, variable) in [
        ("3*b^7 - 12345678901234567890123456789*b^2 + 5", Some(1)),
        ("-a + 2*a^40", Some(0)),
        ("(c - 2)^9", Some(2)),
        ("c^65535", Some(2)),
        ("-17", None),
        ("0", None),
        ("0", Some(1)),
    ] {
        let p = polynomial(text, &variables);
        let coefficients = dense(&p, variable).unwrap();
        let q = sparse(&coefficients, &variables, variable);
        assert_eq!(p, q, "{text}");
        assert_eq!(p.coefficients, q.coefficients, "{text}");
        assert_eq!(p.exponents, q.exponents, "{text}");
    }
    let none = Arc::new(Vec::new());
    for value in [0i64, 1, -99] {
        let p = MultivariatePolynomial::<IntegerRing, u16>::new(&Z, None, none.clone())
            .constant(Integer::from(value));
        let q = sparse(&dense(&p, None).unwrap(), &none, None);
        assert_eq!(p, q);
        assert_eq!(p.coefficients, q.coefficients);
    }
}

/// Prove `rows` serially and with helpers checking primes at once; both
/// must reach the same outcome after the same primes, points and passes.
fn proves_alike(program: &Program, rows: &Rows) -> bool {
    let bounds = bounds(program);
    let mut serial = proof::ProofTelemetry::default();
    let alone = proof::prove(program, &bounds, rows, &mut serial, proof::MAX_PROOF_WORK, &ok)
        .unwrap();
    let board = Arc::new(crate::native::parallel::Board::default());
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());
    board.attach_pool(&pool);
    let cancellation = crate::CancellationToken::default();
    let helpers = proof::ProofHelpers {
        workers: crate::native::parallel::Workers::new(Some(&board), 3),
        cancellation: &cancellation,
    };
    let mut shared = proof::ProofTelemetry::default();
    let together = proof::prove_with(
        program,
        &bounds,
        rows,
        &mut shared,
        proof::MAX_PROOF_WORK,
        &ok,
        Some(helpers),
    )
    .unwrap();
    assert_eq!(format!("{alone:?}"), format!("{together:?}"));
    assert_eq!(
        (serial.primes, serial.points, serial.passes),
        (shared.primes, shared.points, shared.passes)
    );
    alone.is_ok()
}

#[test]
fn primes_checked_at_once_prove_exactly_what_serial_checks_prove() {
    let case = program(
        &[
            Node::Leaf(0),
            Node::Leaf(1),
            Node::Leaf(2),
            Node::Rule(&[(0, 0), (1, 1)]),
            Node::Rule(&[(3, 2), (1, 3), (2, 6)]),
            Node::Rule(&[(4, 5), (1, 4), (3, 7)]),
            Node::Rule(&[(5, 6), (2, 0)]),
        ],
        &[
            "(3^100*x^3 - 5)/(x*(x-1)*(x-2))",
            "-(7^60*x^2 + 2^130)/((x+3)^2*(2*x-1))",
            "(x^20 - 11^40*x + 1)/(x^7 + 13)",
            "-x/(x-1)",
            "x/(x-1) + 1/17^30",
            "(x+1)^9/(x-2)^4",
            "5/(x^2+1)",
            "1",
        ],
        &[5, 6, 3, 4],
        3,
    );
    let mut telemetry = Telemetry::default();
    let rows = reconstruct(&case.program, &mut telemetry, &ok)
        .unwrap()
        .unwrap();
    case.assert_rows(&rows);
    // Several primes per row: the helpers check a batch at once.
    assert!(proves_alike(&case.program, &rows));
    // Corruptions decline alike, whichever prime finds them.
    let mut corrupted = rows.clone();
    let c = &mut corrupted[1][0].1.numerator[0];
    *c = &*c + &Rational::from((1, 1_000_003));
    assert!(!proves_alike(&case.program, &corrupted));
    let mut dropped = rows.clone();
    dropped[2].pop();
    assert!(!proves_alike(&case.program, &dropped));
    // The whole replay agrees too.
    let board = Arc::new(crate::native::parallel::Board::default());
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());
    board.attach_pool(&pool);
    let cancellation = crate::CancellationToken::default();
    let helpers = proof::ProofHelpers {
        workers: crate::native::parallel::Workers::new(Some(&board), 3),
        cancellation: &cancellation,
    };
    let mut alone = Telemetry::default();
    let serial = replay(&case.program, &mut alone, proof::MAX_PROOF_WORK, &ok)
        .unwrap()
        .unwrap();
    let mut shared = Telemetry::default();
    let together = replay_with(
        &case.program,
        &mut shared,
        proof::MAX_PROOF_WORK,
        &ok,
        Some(helpers),
    )
    .unwrap()
    .unwrap();
    assert_eq!(serial, together);
    case.assert_rows(&together);
}
