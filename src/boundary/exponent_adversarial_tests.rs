//! Fuzz: affine offsets against the symbolic normal form on random
//! expression trees (nested sums and products, complex and large numbers,
//! built-in constants, non-affine quotients and powers).
use super::*;

struct Stream(u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn int(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
}

fn symbolic(a: &Atom, b: &Atom, scale: u8) -> Option<i128> {
    let delta = a - b;
    let scaled = if scale == 1 { delta } else { Atom::num(scale as i64) * delta };
    scaled.together().cancel().to_string().parse().ok()
}

fn tree(s: &mut Stream, depth: u32) -> Atom {
    let leaf = |s: &mut Stream| match s.below(10) {
        0 => Atom::var(symbol!("exponent_adversarial::e")),
        1 => Atom::var(symbol!("exponent_adversarial::f")),
        2 => Atom::var(symbol!("exponent_adversarial::g")),
        3 => Atom::var(Symbol::PI),
        4 => parse!("3/2 + 2*𝑖"),
        5 => parse!("𝑖"),
        6 => parse!("18446744073709551617/3"),
        _ => Atom::num((s.int(-6, 6), s.int(1, 4))),
    };
    if depth == 0 {
        return leaf(s);
    }
    match s.below(12) {
        0..=3 => tree(s, depth - 1) + tree(s, depth - 1),
        4 => tree(s, depth - 1) - tree(s, depth - 1),
        5..=6 => Atom::num((s.int(-5, 5), s.int(1, 3))) * tree(s, depth - 1),
        7 => tree(s, depth - 1) / Atom::num(s.int(1, 4)),
        8 => tree(s, depth - 1) * tree(s, depth - 1),
        9 => {
            let e = Atom::var(symbol!("exponent_adversarial::e"));
            (&e * &e - Atom::num(1)) / (&e - Atom::num(1)) + tree(s, depth - 1)
        }
        10 => tree(s, depth - 1) + Atom::num(s.int(-9, 9)),
        _ => leaf(s),
    }
}

#[test]
fn random_trees_keep_the_symbolic_offsets() {
    let mut s = Stream(77);
    let mut atoms = Vec::new();
    for _ in 0..40 {
        let base = tree(&mut s, 3);
        // Integer and half-integer shifts of the same class, in several forms.
        atoms.push((&base + Atom::num(s.int(-4, 4))).together().cancel());
        atoms.push(&base + Atom::num((s.int(-9, 9), 2)));
        atoms.push((Atom::num(2) * &base + Atom::num(s.int(-9, 9))) / Atom::num(2));
        atoms.push(base);
    }
    let mut exponents = Exponents::default();
    let ids = atoms.iter().map(|a| exponents.id(a)).collect::<Vec<_>>();
    let (mut affine, mut integers, mut pairs) = (0, 0, 0);
    for (a, &x) in atoms.iter().zip(&ids) {
        for (b, &y) in atoms.iter().zip(&ids) {
            pairs += 1;
            let both = exponents.affine[x].is_some() && exponents.affine[y].is_some();
            affine += usize::from(both);
            for scale in [1u8, 2] {
                let expected = symbolic(a, b, scale);
                let actual = if scale == 1 { exponents.get::<1>(x, y) } else { exponents.get::<2>(x, y) };
                assert_eq!(actual, expected, "{scale}·(({a}) − ({b}))");
                integers += usize::from(both && expected.is_some());
            }
        }
    }
    eprintln!("exponents: {pairs} pairs, {affine} affine, {integers} integer offsets on the affine path");
    assert!(affine > pairs / 10 && integers > 200);
}
