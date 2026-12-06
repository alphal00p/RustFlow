//! The stored form of an exact connection: its integers, and the refusal of data
//! that a construction cannot give, behind a valid hash.
use super::super::connection::{ExactConnection, Radicand};
use super::super::{AlgebraicKinematicSystem, SquareRoot};
use super::*;
use crate::RunContext;

fn parse(text: &str) -> Atom {
    Atom::parse(text, "stored_tests", Default::default()).unwrap()
}

fn symbol(text: &str) -> Symbol {
    match parse(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("not a symbol: {text}"),
    }
}

/// Two variables, a real and a complex radicand, inverse powers of both roots,
/// and a large constant: every part of the stored form is used.
fn system() -> AlgebraicKinematicSystem {
    let matrix = |rows: &[&[&str]]| {
        rows.iter()
            .map(|row| row.iter().map(|a| parse(a)).collect())
            .collect()
    };
    AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives: [
            (
                symbol("x"),
                matrix(&[
                    &["1/(x+3)+eps/(x+y)", "eps^2/(w*(x+9))"],
                    &["eps*r/(x+5)", "-1/(2*(x+5))+eps/w^3"],
                ]),
            ),
            (
                symbol("y"),
                matrix(&[
                    &["123456789012345678901234567/(y+2)", "0"],
                    &["eps*y/r", "1/(x^2+y^2+1)"],
                ]),
            ),
        ]
        .into_iter()
        .collect(),
        roots: [("r", "x+2*y"), ("w", "x+𝑖/3")]
            .iter()
            .map(|(r, radicand)| SquareRoot {
                symbol: symbol(r),
                radicand: parse(radicand),
            })
            .collect(),
    }
}

fn connection() -> (ExactConnection, ConnectionSignature) {
    let system = system();
    let connection = ExactConnection::new(&system, 3, 1, &RunContext::default()).unwrap();
    (connection, system.connection_signature(2))
}

fn refusal(result: Result<ExactConnection>) -> String {
    match result {
        Err(Error::Cache(message)) => message,
        Err(error) => panic!("another error: {error}"),
        Ok(_) => panic!("accepted"),
    }
}

#[test]
fn bytes_read_back_to_the_same_bytes() {
    let (connection, signature) = connection();
    assert!(
        connection
            .roots
            .iter()
            .any(|root| matches!(root.radicand, Radicand::Complex { .. }))
    );
    let bytes = write(&connection, signature.epsilon, b"key").unwrap();
    let read = read(&bytes, &signature, b"key").unwrap();
    assert_eq!(write(&read, signature.epsilon, b"key").unwrap(), bytes);
    assert_eq!(
        format!("{connection:?}"),
        format!("{read:?}"),
        "the connection read is the one written"
    );
}

/// Data that a construction cannot give are refused although their hash is
/// valid: nothing that the restrictions or the kernel index can lie out of range.
#[test]
fn malformed_data_behind_a_valid_hash_are_refused() {
    type Change = fn(&mut ExactConnection);
    let changes: [(&str, Change); 19] = [
        ("monomial of a term", |c| {
            c.terms[0].monomial = c.monomials.len()
        }),
        ("numerator of a part", |c| {
            c.terms[0].parts[0].numerator = c.numerators.len()
        }),
        ("variable of a part", |c| {
            c.terms[0].parts[0].variable = c.variables.len()
        }),
        ("degree of a part", |c| c.terms[0].parts[0].degree += 1),
        ("factor of a denominator", |c| {
            let term = c
                .terms
                .iter_mut()
                .find(|t| !t.denominator.is_empty())
                .unwrap();
            term.denominator[0].0 = c.factors.len();
        }),
        ("power of a denominator", |c| {
            let term = c
                .terms
                .iter_mut()
                .find(|t| !t.denominator.is_empty())
                .unwrap();
            term.denominator[0].1 = 0;
        }),
        ("range of a position", |c| {
            c.positions.last_mut().unwrap().terms.end += 1
        }),
        ("empty position", |c| {
            let first = c.positions[0].terms.start;
            c.positions[0].terms.end = first;
        }),
        ("row of a position", |c| c.positions[0].row = c.dimension),
        ("order of a position", |c| c.positions[0].order = c.orders),
        ("order of the positions", |c| c.positions.swap(0, 1)),
        ("parent of a monomial", |c| {
            let last = c.table.products.len();
            c.table.products[0].0 = last as u32;
        }),
        ("variable of a monomial", |c| {
            c.table.products[0].1 = c.variables.len() as u16
        }),
        ("monomial of a polynomial", |c| {
            c.numerators[0].terms[0].0 = c.table.degrees.len() as u32
        }),
        ("order of the terms of a polynomial", |c| {
            // A factor with a constant term, such as x + 3.
            let degrees = &c.table.degrees;
            let p = c
                .factors
                .iter_mut()
                .find(|p| degrees[p.terms[0].0 as usize] < p.degree as u16)
                .unwrap();
            p.terms.reverse();
        }),
        ("degree of a polynomial", |c| c.factors[0].degree += 1),
        ("orders of the factors", |c| {
            c.factor_orders.pop();
        }),
        ("factor of a radicand", |c| {
            for root in &mut c.roots {
                if let Radicand::Real { factors, .. } = &mut root.radicand {
                    factors[0].0 = c.factors.len();
                }
            }
        }),
        ("root of a monomial", |c| {
            c.monomials.push(vec![c.roots.len()])
        }),
    ];
    let (connection, signature) = connection();
    let bytes = write(&connection, signature.epsilon, b"").unwrap();
    for (what, change) in changes {
        let mut changed = read(&bytes, &signature, b"").unwrap();
        change(&mut changed);
        let changed = write(&changed, signature.epsilon, b"").unwrap();
        let message = refusal(read(&changed, &signature, b""));
        assert!(message.contains("malformed"), "{what}: {message}");
    }
}

#[test]
fn another_rustflow_source_is_refused() {
    let (connection, signature) = connection();
    let bytes = encode(&connection, signature.epsilon, b"", "another source").unwrap();
    let message = refusal(read(&bytes, &signature, b""));
    assert!(message.contains("another RustFlow source"), "{message}");
}

fn stored(value: StoredInteger) -> Vec<u8> {
    bincode::serde::encode_to_vec(value, bincode::config::standard()).unwrap()
}

fn integer_of(bytes: &[u8]) -> std::result::Result<Integer, String> {
    bincode::serde::decode_from_slice::<Read, _>(bytes, bincode::config::standard())
        .map(|(value, _)| value.0)
        .map_err(|error| error.to_string())
}

/// Integers keep their values across the 64-bit boundary and beyond 128 bits,
/// in one canonical form.
#[test]
fn integers_are_stored_by_value() {
    let large = |text: &str| text.parse::<Integer>().unwrap();
    let mut values = vec![
        Integer::zero(),
        Integer::one(),
        Integer::from(-1),
        Integer::from(i64::MAX),
        Integer::from(i64::MIN),
        &Integer::from(i64::MAX) + &Integer::one(),
        &Integer::from(i64::MIN) - &Integer::one(),
        large("170141183460469231731687303715884105728"),
        large("-1234567890123456789012345678901234567890123456789"),
    ];
    values.push(&values[7] * &values[8]);
    for value in values {
        let bytes =
            bincode::serde::encode_to_vec(Portable(&value), bincode::config::standard()).unwrap();
        assert_eq!(integer_of(&bytes).unwrap(), value);
        assert_eq!(value.to_i64().is_some(), bytes[0] == 0, "{value}");
    }
    for digits in [
        "",
        "-",
        "0",
        "-0",
        "12",
        "-12",
        "+12345678901234567890",
        "0123456789012345678901",
        "1234567890123456789012a",
        "1 234567890123456789012",
    ] {
        assert!(
            integer_of(&stored(StoredInteger::Large(digits.into()))).is_err(),
            "{digits:?}"
        );
    }
}

#[test]
fn rationals_are_stored_in_lowest_terms() {
    let rational = |n: i64, d: i64| {
        let bytes = bincode::serde::encode_to_vec(
            (StoredInteger::Small(n), StoredInteger::Small(d)),
            bincode::config::standard(),
        )
        .unwrap();
        struct Value(Rational);
        impl<'de> Deserialize<'de> for Value {
            fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
                rational::deserialize(d).map(Value)
            }
        }
        bincode::serde::decode_from_slice::<Value, _>(&bytes, bincode::config::standard())
            .map(|(value, _)| value.0)
    };
    assert_eq!(rational(-3, 4).unwrap(), Rational::from((-3, 4)));
    assert_eq!(rational(0, 1).unwrap(), Rational::zero());
    for (n, d) in [(1, 0), (0, 0), (0, 2), (2, 4), (1, -2), (-3, -4)] {
        assert!(rational(n, d).is_err(), "{n}/{d}");
    }
}
