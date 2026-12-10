//! Fuzz: the fraction paths against the atom paths on entries the
//! shipped tests do not write: sign-reversed and non-primitive factors,
//! reducible unfactored denominators, hidden zeros, sums of fractions,
//! large content, singular and malformed input.
use super::*;
use crate::algebra::{
    determinant, determinant_on_atoms, matmul, matmul_on_atoms, rref, rref_on_atoms,
};
use crate::DifferentialSystem;

struct Stream(u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> usize {
        (self.next() % n) as usize
    }
    fn int(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
}

const X: &str = "fraction_adversarial::x";

fn pieces() -> Vec<Atom> {
    [
        "1 - X", "2 - 2*X", "3 - 2*X", "2*X - 3", "X^2 - 1", "1 - X^2", "X^3 - X", "2*X^2 + 2",
        "X^2 + X + 1", "X^4 + 1", "X^2 - 2", "X", "-X", "X - 1/2", "1/2 - X/3", "(X - 1)*(X + 1)",
        "(1 - X)^2", "X^5 - 1", "6*X - 4", "1000000007/3*X + 1/1000000009",
    ]
    .iter()
    .map(|s| parse!(&s.replace('X', X)))
    .collect()
}

fn function(s: &mut Stream, pieces: &[Atom]) -> Atom {
    let x = parse!(X);
    let term = |s: &mut Stream| {
        let mut numerator = Atom::num((s.int(-5, 5), s.int(1, 4)));
        for _ in 0..s.below(3) {
            numerator = numerator * pieces[s.below(pieces.len() as u64)].clone();
        }
        let mut denominator = Atom::num(1);
        for _ in 0..s.below(3) {
            denominator = denominator * pieces[s.below(pieces.len() as u64)].clone().pow(s.int(1, 2));
        }
        numerator / denominator
    };
    let value = match s.below(8) {
        0 => Atom::new(),
        // A hidden zero and a hidden constant.
        1 => parse!(&"1/(1 - X) + 1/(X - 1)".replace('X', X)),
        2 => parse!(&"X/(X - 1) - 1/(X - 1)".replace('X', X)),
        3 => term(s) + term(s),
        4 => term(s) * x.pow(s.int(-3, 3)),
        _ => term(s),
    };
    if s.below(3) == 0 { value.together().cancel() } else { value }
}

fn matrix(s: &mut Stream, pieces: &[Atom], rows: usize, columns: usize) -> Vec<Vec<Atom>> {
    (0..rows).map(|_| (0..columns).map(|_| function(s, pieces)).collect()).collect()
}

fn assert_identical(actual: &[Vec<Atom>], expected: &[Vec<Atom>], label: &str) {
    assert_eq!(actual.len(), expected.len(), "{label}");
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.len(), e.len(), "{label}");
        for (j, (a, e)) in a.iter().zip(e).enumerate() {
            assert_eq!(a, e, "{label}: entry ({i}, {j})");
            assert_eq!(a.to_string(), e.to_string(), "{label}: entry ({i}, {j})");
        }
    }
}

#[test]
fn products_on_adversarial_entries() {
    let pieces = pieces();
    let mut s = Stream(101);
    let mut fast = 0;
    for trial in 0..150 {
        let (n, m, k) = (1 + s.below(4), 1 + s.below(4), 1 + s.below(4));
        let a = matrix(&mut s, &pieces, n, m);
        let b = matrix(&mut s, &pieces, m, k);
        if Fractions::of(&[&a, &b]).is_some_and(|d| d.read_matrix(&a).is_some() && d.read_matrix(&b).is_some()) {
            fast += 1;
        }
        assert_identical(&matmul(&a, &b), &matmul_on_atoms(&a, &b), &format!("product {trial}"));
    }
    assert!(fast > 140, "{fast}");
}



/// Entries the fraction path must refuse or treat like the atoms do.
#[test]
fn odd_entries_keep_the_atom_results() {
    let x = parse!(X);
    let plain = vec![vec![Atom::num(1), &x / (&x - Atom::num(1))], vec![Atom::new(), x.clone()]];
    for other in [
        parse!("1.5")* &x,
        parse!("fraction_adversarial::f(1)"),
        parse!("fraction_adversarial::f(fraction_adversarial::x)"),
        parse!("fraction_adversarial::x^fraction_adversarial::x"),
        parse!("2^fraction_adversarial::x"),
        parse!("fraction_adversarial::x^(-1/3)"),
        Atom::var(Symbol::PI) * &x,
        Atom::var(Symbol::E),
    ] {
        let mut a = plain.clone();
        a[1][0] = other.clone();
        let new = std::panic::catch_unwind(|| matmul(&a, &plain));
        let old = std::panic::catch_unwind(|| matmul_on_atoms(&a, &plain));
        match (new, old) {
            (Ok(new), Ok(old)) => assert_identical(&new, &old, &other.to_string()),
            (Err(_), Err(_)) => eprintln!("both panic on {other}"),
            (new, old) => panic!("{other}: new ok {}, old ok {}", new.is_ok(), old.is_ok()),
        }
        let new = std::panic::catch_unwind(|| determinant(a.clone()));
        let old = std::panic::catch_unwind(|| determinant_on_atoms(a.clone()));
        match (new, old) {
            (Ok(new), Ok(old)) => assert_eq!(new, old, "{other}"),
            (Err(_), Err(_)) => eprintln!("both determinants panic on {other}"),
            (new, old) => panic!("det {other}: new ok {}, old ok {}", new.is_ok(), old.is_ok()),
        }
    }
}

/// A product of shapes that do not multiply panics as the atom product
/// does, instead of returning a truncated matrix.
#[test]
fn mismatched_product_shapes_are_rejected() {
    let x = parse!(X);
    let a = vec![vec![x.clone(), Atom::num(1), Atom::num(2)], vec![Atom::num(3), x.clone(), Atom::num(1)]];
    let b = vec![vec![Atom::num(1), x.clone()], vec![x.clone(), Atom::num(1)]];
    let new = std::panic::catch_unwind(|| matmul(&a, &b));
    let old = std::panic::catch_unwind(|| matmul_on_atoms(&a, &b));
    assert!(old.is_err(), "the atom product accepts a 2x3 times 2x2 product");
    assert!(new.is_err(), "a 2x3 times 2x2 product returned {new:?}");
}

/// Valuations of entries whose leading terms cancel only after expansion:
/// what the exact fraction path and the former depth-one series each say.
#[test]
fn valuations_with_hidden_cancellation() {
    use crate::frobenius::{series_valuation, valuation};
    let variable = symbol!(X);
    let mut differing = Vec::new();
    for (written, exact) in [
        ("(1 + X)^3 - 1 - 3*X", 2),
        ("(1 + X)^3 - 1 - 3*X - 3*X^2", 3),
        ("1/X - 1/(X*(1 + X))", 0),
        ("1/X^3 - 1/(X^3*(1 + X^2))", -1),
        ("(1 + X)^5 - (1 + 5*X + 10*X^2 + 10*X^3 + 5*X^4)", 5),
        ("1/(1 - X) - 1 - X - X^2 - X^3", 4),
        ("(X^2 - 1)/(X - 1) - 1", 1),
        ("X^-2*((1 + X)^4 - 1 - 4*X - 6*X^2)", 1),
    ] {
        let entry = parse!(&written.replace('X', X));
        let new = valuation(&entry, variable).map_err(|e| e.to_string());
        let old = series_valuation(&entry, variable).map_err(|e| e.to_string());
        assert_eq!(new, Ok(exact), "{written}: the exact order");
        if new != old {
            differing.push(format!("{written}: exact {exact}, series {old:?}"));
        }
    }
    eprintln!("hidden cancellations: the depth-one series differs on {} of 8: {differing:#?}", differing.len());
}

fn normalized(a: &[Vec<Atom>]) -> Vec<Vec<Atom>> {
    a.iter().map(|row| row.iter().map(|e| e.together().cancel()).collect()).collect()
}

/// The fraction path on entries as written against the atom path on the
/// normalized entries (the reference), and how often the atom path on the
/// entries as written leaves that reference.
#[test]
fn basis_changes_on_adversarial_entries() {
    let variable = symbol!(X);
    let pieces = pieces();
    let mut s = Stream(202);
    let (mut changed, mut singular, mut old_differs, mut hidden) = (0, 0, 0, 0);
    for trial in 0..60 {
        let n = 1 + s.below(4);
        let system = DifferentialSystem { variable, matrix: matrix(&mut s, &pieces, n, n) };
        let mut basis = matrix(&mut s, &pieces, n, n);
        if trial % 6 == 5 {
            // A singular basis: two proportional rows, hidden in the forms.
            if n > 1 {
                basis[n - 1] = basis[0].iter().map(|e| e * parse!(&"(1 - X)/(X - 1)".replace('X', X))).collect();
            } else {
                basis[0][0] = parse!(&"1/(1 - X) + 1/(X - 1)".replace('X', X));
            }
        }
        let new = system.change_basis(&basis);
        let reference = DifferentialSystem { variable, matrix: normalized(&system.matrix) }
            .change_basis_on_atoms(&normalized(&basis));
        let old = std::panic::catch_unwind(|| system.change_basis_on_atoms(&basis));
        match (&new, &reference) {
            (Ok(new), Ok(reference)) => {
                assert_identical(&new.matrix, &reference.matrix, &format!("basis {trial}"));
                changed += 1;
                if !matches!(&old, Ok(Ok(old)) if old.matrix == reference.matrix) {
                    old_differs += 1;
                }
            }
            (Err(new), Err(reference)) => {
                assert_eq!(new.to_string(), reference.to_string(), "basis {trial}");
                singular += 1;
                if !matches!(&old, Ok(Err(old)) if old.to_string() == reference.to_string()) {
                    old_differs += 1;
                }
                // A singular basis that the atom path accepts as written:
                // its zero pivot is hidden in the form of an entry.
                if matches!(&old, Ok(Ok(_))) {
                    hidden += 1;
                }
            }
            _ => panic!("basis {trial}: new ok {}, reference ok {}", new.is_ok(), reference.is_ok()),
        }
    }
    eprintln!("basis changes: {changed} changed and {singular} singular like the reference; the atom path on entries as written differs on {old_differs} and accepts {hidden} singular bases");
    assert!(changed > 20 && singular >= 5 && hidden > 0, "{changed} {singular} {hidden}");
}

#[test]
fn determinants_and_reductions() {
    let pieces = pieces();
    let mut s = Stream(303);
    let mut old_differs = 0;
    for trial in 0..120 {
        let n = 1 + s.below(4);
        let mut a = matrix(&mut s, &pieces, n, n);
        if trial % 4 == 0 && n > 1 {
            a[n - 1] = a[0].iter().map(|e| e * parse!(&"(2 - 2*X)/(X - 1)".replace('X', X))).collect();
        }
        let new = determinant(a.clone());
        let reference = determinant_on_atoms(normalized(&a));
        assert_eq!(new, reference, "determinant {trial}");
        assert_eq!(new.to_string(), reference.to_string(), "determinant {trial}");
        let raw = a.clone();
        if !matches!(std::panic::catch_unwind(move || determinant_on_atoms(raw)), Ok(old) if old == reference) {
            old_differs += 1;
        }
    }
    eprintln!("determinants: 120 equal the reference; the atom path on entries as written differs on {old_differs}");
    // The smallest case: a pivot that is zero only as a function.
    let hidden = parse!(&"1/(1 - X) + 1/(X - 1)".replace('X', X));
    let a = vec![vec![hidden, Atom::num(1)], vec![Atom::num(1), parse!(X)]];
    let old = std::panic::catch_unwind({
        let a = a.clone();
        move || determinant_on_atoms(a)
    });
    eprintln!(
        "hidden pivot: det [[1/(1-x)+1/(x-1), 1], [1, x]] = -1; fraction path {}, atom path {}",
        determinant(a),
        old.map_or("panics".to_string(), |d| d.to_string()),
    );
    // Numbers: big, repeated, negative, zero rows and columns, wide and tall.
    for trial in 0..200 {
        let (rows, columns) = (1 + s.below(5), 1 + s.below(5));
        let mut a = (0..rows)
            .map(|_| {
                (0..columns)
                    .map(|_| match s.below(6) {
                        0 => Atom::new(),
                        1 => Atom::num((s.int(-3, 3) * 1_000_000_007, 1_000_000_009)),
                        _ => Atom::num((s.int(-4, 4), s.int(1, 5))),
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        if trial % 3 == 0 && rows > 1 {
            a[rows - 1] = a[0].iter().map(|e| e * Atom::num((-7, 3))).collect();
        }
        if trial % 5 == 0 {
            for row in &mut a {
                row[0] = Atom::new();
            }
        }
        let (new, old) = (rref(a.clone()), rref_on_atoms(a));
        assert_eq!(new.1, old.1, "pivots {trial}");
        assert_identical(&new.0, &old.0, &format!("rref {trial}"));
    }
}
