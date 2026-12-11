//! Differential tests of the univariate kernel, from an independent review.
//!
//! The reference is deliberately naive and independent of the kernel's
//! shortcuts: products over the product of all scales and the sum of all
//! base powers, exact polynomial identities by cross-multiplication, and
//! divisibility by fraction-free pseudo-division.
use super::*;

struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }

    fn integer(&mut self, bits: u32) -> Int {
        let bits = 1 + self.below(bits as u64) as u32;
        let mut out = Int::new();
        for _ in 0..bits.div_ceil(64) {
            out <<= 64;
            out += self.next();
        }
        out >>= bits.div_ceil(64) * 64 - bits;
        if self.next() & 1 == 1 { -out } else { out }
    }

    fn poly(&mut self, degree: usize, bits: u32) -> Poly {
        let mut p = Poly((0..=degree).map(|_| self.integer(bits)).collect());
        p.trim();
        p
    }
}

fn ints(c: &[i64]) -> Poly {
    Poly(c.iter().map(|c| Int::from(*c)).collect())
}

/// Primitive irreducible bases with positive leading coefficients, chosen
/// against the filter: two with the same image modulo the filter prime, two
/// whose leading coefficient vanishes there, one reducible modulo every
/// prime, and one with wide coefficients.
fn bases() -> Vec<Poly> {
    let p = Int::from(FILTER_PRIME);
    let wide = (Int::from(1) << 200u32) + 1u32;
    vec![
        ints(&[-1, 1]),
        // x - 1 + p: the image of x - 1.
        Poly(vec![Int::from(FILTER_PRIME - 1), Int::from(1)]),
        ints(&[1, 1]),
        ints(&[-1, 2]),
        ints(&[3, 160000]),
        ints(&[1, 1, 1]),
        ints(&[1, 0, 1]),
        ints(&[3, 0, 2]),
        ints(&[1, 0, 0, 0, 1]),
        Poly(vec![Int::from(1), p.clone()]),
        Poly(vec![Int::from(1), Int::from(1), p]),
        Poly(vec![rug::ops::Pow::pow(Int::from(3), 50u32), wide]),
    ]
}

fn scaled(p: &Poly, s: &Int) -> Poly {
    let mut q = Poly(p.0.iter().map(|c| Int::from(c * s)).collect());
    q.trim();
    q
}

fn add(a: &Poly, b: &Poly) -> Poly {
    let mut out = vec![Int::new(); a.0.len().max(b.0.len())];
    for (o, x) in out.iter_mut().zip(&a.0) {
        *o += x;
    }
    for (o, x) in out.iter_mut().zip(&b.0) {
        *o += x;
    }
    let mut out = Poly(out);
    out.trim();
    out
}

fn den_poly(table: &Table, den: &[(u32, u32)]) -> Poly {
    let mut out = constant(Int::from(1));
    for &(b, k) in den {
        out = mul(&out, &power(&table.bases[b as usize].poly, k));
    }
    out
}

/// Whether `b` divides `n` over `Q`, by fraction-free division.
fn pseudo_divides(b: &Poly, n: &Poly) -> bool {
    let k = b.degree();
    let lead = &b.0[k];
    let mut r = n.0.clone();
    while r.len() > k {
        let d = r.len() - 1;
        let top = r[d].clone();
        if top != 0 {
            for c in r.iter_mut() {
                *c *= lead;
            }
            for j in 0..=k {
                r[d - k + j] -= Int::from(&top * &b.0[j]);
            }
        }
        assert_eq!(r[d], 0);
        r.pop();
    }
    r.iter().all(|c| *c == 0)
}

/// The invariants of the module documentation, checked independently.
fn check_form(table: &Table, v: &Value, what: &str) {
    if v.is_zero() {
        assert!(v.den.is_empty(), "{what}: zero with a denominator");
        return;
    }
    assert!(*v.num.0.last().unwrap() != 0, "{what}: untrimmed");
    assert!(v.scale > 0, "{what}: scale");
    assert!(v.den.windows(2).all(|w| w[0].0 < w[1].0), "{what}: order");
    for &(b, k) in &v.den {
        assert!(k > 0, "{what}: zero power");
        assert!(
            !pseudo_divides(&table.bases[b as usize].poly, &v.num),
            "{what}: base {b} divides the numerator"
        );
    }
    let mut g = v.scale.clone();
    for c in &v.num.0 {
        g.gcd_mut(c);
    }
    assert_eq!(g, 1, "{what}: scale and content");
}

fn random_value(
    random: &mut Random,
    table: &Table,
    ws: &mut Workspace,
    bits: u32,
    max_degree: usize,
) -> Value {
    if random.below(12) == 0 {
        return Value::default();
    }
    let degree = random.below(max_degree as u64 + 1) as usize;
    let mut num = random.poly(degree, bits);
    for _ in 0..random.below(4) {
        let b = random.below(table.len() as u64) as usize;
        num = mul(&num, &table.bases[b].poly);
    }
    num = scaled(&num, &Int::from(1 + random.below(12)));
    let scale = match random.below(4) {
        0 => Int::from(1),
        1 => Int::from(1 + random.below(30)),
        _ => random.integer(bits.min(200)).abs() + 1u32,
    };
    let mut den = Vec::new();
    for b in 0..table.len() as u32 {
        if random.below(4) == 0 {
            den.push((b, 1 + random.below(3) as u32));
        }
    }
    let value = reduce(table, ws, num.clone(), scale.clone(), den.clone()).unwrap_or_default();
    check_form(table, &value, "reduce");
    if value.is_zero() {
        assert!(num.is_zero());
    } else {
        // value.num / (value.scale prod) == num / (scale prod_in).
        assert_eq!(
            scaled(&mul(&value.num, &den_poly(table, &den)), &scale),
            scaled(&mul(&num, &den_poly(table, &value.den)), &value.scale),
            "reduce changed the value"
        );
    }
    value
}

fn variables() -> Arc<Vec<PolyVariable>> {
    let x = Atom::parse("x", "univariate_differential", Default::default()).unwrap();
    Arc::new(vec![PolyVariable::Symbol(x.get_symbol().unwrap())])
}

/// Random sums of products over adversarial bases are the exact sums (by
/// cross-multiplication), in the unique form (invariants checked
/// independently) and, for the smaller ones, Symbolica's own factorized
/// form.
#[test]
fn random_sums_are_exact_canonical_and_symbolicas() {
    let variables = variables();
    let mut table = Table::default();
    for b in bases() {
        table.insert(b).unwrap();
    }
    let mut ws = Workspace::default();
    let mut converter = Converter::new(&table, &variables);
    let mut random = Random(0x1234_5678_9abc_def1);
    let (mut zeros, mut compared) = (0, 0);
    for round in 0..800usize {
        let bits = [8, 64, 300, 2000][round % 4];
        let max_degree = [2, 6, 12, 30][(round / 4) % 4];
        let pool = (0..6)
            .map(|_| random_value(&mut random, &table, &mut ws, bits, max_degree))
            .collect::<Vec<_>>();
        let n = 1 + random.below(8) as usize;
        let mut terms = (0..n)
            .map(|_| {
                (
                    pool[random.below(6) as usize].clone(),
                    pool[random.below(6) as usize].clone(),
                )
            })
            .collect::<Vec<_>>();
        if round % 3 == 0 {
            // An exact cancellation of one product, possibly the whole sum.
            let (c, v) = terms[random.below(terms.len() as u64) as usize].clone();
            let mut minus = c;
            for x in &mut minus.num.0 {
                *x = -std::mem::take(x);
            }
            terms.push((minus, v));
        }
        if round % 11 == 0 {
            terms.truncate(1);
            let (c, v) = terms[0].clone();
            let mut minus = c;
            for x in &mut minus.num.0 {
                *x = -std::mem::take(x);
            }
            terms.push((minus, v));
        }
        let refs = terms.iter().map(|(c, v)| (c, v)).collect::<Vec<_>>();
        let sum = sum_products(&table, &mut ws, &refs);

        // The naive sum over the product of the scales and the summed powers.
        let mut total_scale = Int::from(1);
        let mut total = vec![0u32; table.len()];
        for (c, v) in &terms {
            if c.is_zero() || v.is_zero() {
                continue;
            }
            total_scale *= &c.scale;
            total_scale *= &v.scale;
            for &(b, k) in c.den.iter().chain(&v.den) {
                total[b as usize] += k;
            }
        }
        let mut numerator = Poly::default();
        for (c, v) in &terms {
            if c.is_zero() || v.is_zero() {
                continue;
            }
            let own_scale = Int::from(&c.scale * &v.scale);
            let mut part = scaled(
                &mul(&c.num, &v.num),
                &Int::from(total_scale.div_exact_ref(&own_scale)),
            );
            let mut own = vec![0u32; table.len()];
            for &(b, k) in c.den.iter().chain(&v.den) {
                own[b as usize] += k;
            }
            for b in 0..table.len() {
                if total[b] > own[b] {
                    part = mul(&part, &power(&table.bases[b].poly, total[b] - own[b]));
                }
            }
            numerator = add(&numerator, &part);
        }
        let full = (0..table.len())
            .filter(|b| total[*b] > 0)
            .map(|b| (b as u32, total[b]))
            .collect::<Vec<_>>();
        let Some(value) = &sum else {
            assert!(numerator.is_zero(), "round {round}: a nonzero sum is zero");
            zeros += 1;
            continue;
        };
        assert!(!numerator.is_zero(), "round {round}: a zero sum is nonzero");
        check_form(&table, value, &format!("round {round}"));
        assert_eq!(
            scaled(&mul(&value.num, &den_poly(&table, &full)), &total_scale),
            scaled(
                &mul(&numerator, &den_poly(&table, &value.den)),
                &value.scale
            ),
            "round {round}: the sum is not exact"
        );
        if bits <= 300 && max_degree <= 12 {
            let mut dens = Vec::new();
            if total_scale != 1 {
                dens.push((
                    converter
                        .polynomial(&constant(total_scale.clone()))
                        .unwrap(),
                    1usize,
                ));
            }
            for &(b, k) in &full {
                dens.push((
                    converter.polynomial(&table.bases[b as usize].poly).unwrap(),
                    k as usize,
                ));
            }
            let generic: FactorizedRationalPolynomial<IntegerRing, u16> =
                FactorizedRationalPolynomial::from_num_den(
                    converter.polynomial(&numerator).unwrap(),
                    dens,
                    &Z,
                    true,
                );
            assert_eq!(
                converter.atom(value).unwrap(),
                crate::native::rational_atom(&generic),
                "round {round}: not Symbolica's canonical form"
            );
            compared += 1;
        }
    }
    assert!(zeros > 20 && compared > 100);
}

/// Fractions are factored into bases and reduced exactly.
#[test]
fn fractions_factor_and_reduce_exactly() {
    let variables = variables();
    let polys = bases();
    let mut random = Random(0x0dd_ba11_5eed);
    let mut fractions = Vec::new();
    let mut reference = Vec::new();
    for round in 0..300usize {
        let bits = [8, 64, 300][round % 3];
        let mut den = constant(random.integer(bits) * 2u32 + 1u32);
        for b in &polys {
            if random.below(4) == 0 {
                den = mul(&den, &power(b, 1 + random.below(3) as u32));
            }
        }
        let mut num = if round % 13 == 0 {
            Poly::default()
        } else {
            let degree = random.below(8) as usize;
            random.poly(degree, bits)
        };
        for _ in 0..random.below(4) {
            num = mul(&num, &polys[random.below(polys.len() as u64) as usize]);
        }
        fractions.push(Fraction {
            num: num.clone(),
            den: den.clone(),
        });
        reference.push((num, den));
    }
    let context = RunContext::default();
    let (table, values) = values_of(fractions, &variables, Workers::default(), &context)
        .unwrap()
        .expect("every denominator factors into bases");
    for b in &table.bases {
        assert!(polys.contains(&b.poly), "a base that is not irreducible");
    }
    for (k, ((num, den), value)) in reference.iter().zip(&values).enumerate() {
        check_form(&table, value, &format!("fraction {k}"));
        if value.is_zero() {
            assert!(num.is_zero(), "fraction {k}");
            continue;
        }
        assert_eq!(
            mul(&value.num, den),
            scaled(&mul(num, &den_poly(&table, &value.den)), &value.scale),
            "fraction {k}: not the same function"
        );
    }
}
