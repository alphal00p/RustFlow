//! The stored form of an exact connection: its integers, the signature, and the
//! refusal of data behind a valid hash that would make the restrictions or the
//! kernel panic or work without bound.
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

/// Two variables, a real radicand with a factor in its denominator and a complex
/// one with a denominator, inverse powers of both roots, and a large constant:
/// every part of the stored form is used.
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
        roots: [("r", "(x+2*y)/(x+4)"), ("w", "(x+𝑖/3)/(y+7)")]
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
    assert!(connection.roots.iter().any(|root| matches!(
        &root.radicand,
        Radicand::Complex { denominator, .. } if !denominator.is_empty()
    )));
    assert!(connection.roots.iter().any(|root| matches!(
        &root.radicand,
        Radicand::Real { factors, .. } if factors.iter().any(|&(_, power)| power < 0)
    )));
    let bytes = write(&connection, signature.epsilon, b"key").unwrap();
    let read = read(&bytes, &signature, b"key").unwrap();
    assert_eq!(write(&read, signature.epsilon, b"key").unwrap(), bytes);
    assert_eq!(
        format!("{connection:?}"),
        format!("{read:?}"),
        "the connection read is the one written"
    );
}

/// Data behind a valid hash are refused where the restrictions or the kernel would
/// index out of range, panic or work without bound, or where they leave what a
/// construction gives and those rely on.
#[test]
fn malformed_data_behind_a_valid_hash_are_refused() {
    type Change = fn(&mut ExactConnection);
    let changes: [(&str, Change); 35] = [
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
        // what a construction gives, and the restrictions or the kernel rely on
        ("a factor twice in a denominator", |c| {
            let term = c
                .terms
                .iter_mut()
                .find(|t| !t.denominator.is_empty())
                .unwrap();
            term.denominator.push(term.denominator[0]);
        }),
        ("a power of a denominator beyond a construction's", |c| {
            let term = c
                .terms
                .iter_mut()
                .find(|t| !t.denominator.is_empty())
                .unwrap();
            term.denominator[0].1 = u32::from(u16::MAX) + 1;
        }),
        ("a power of a complement beyond a construction's", |c| {
            let part = c
                .terms
                .iter_mut()
                .flat_map(|t| &mut t.parts)
                .find(|p| !p.complement.is_empty())
                .unwrap();
            part.complement[0].1 = 2 * u32::from(u16::MAX) + 1;
        }),
        ("a factor twice in a complement", |c| {
            let part = c
                .terms
                .iter_mut()
                .flat_map(|t| &mut t.parts)
                .find(|p| !p.complement.is_empty())
                .unwrap();
            part.complement.push(part.complement[0]);
        }),
        ("a constant factor", |c| {
            c.factors[0].terms = vec![(0, Integer::one())];
            c.factors[0].degree = 0;
        }),
        ("a factor of a denominator of a later epsilon order", |c| {
            let position = c
                .positions
                .iter()
                .find(|p| {
                    c.terms[p.terms.clone()]
                        .iter()
                        .any(|t| !t.denominator.is_empty())
                })
                .unwrap();
            let order = position.order;
            let term = c.terms[position.terms.clone()]
                .iter()
                .find(|t| !t.denominator.is_empty())
                .unwrap();
            c.factor_orders[term.denominator[0].0] = order + 1;
        }),
        ("a factor of a radicand of a later epsilon order", |c| {
            let Radicand::Real { factors, .. } = &c.roots[0].radicand else {
                unreachable!()
            };
            c.factor_orders[factors[0].0] = 1;
        }),
        ("a radicand that vanishes", |c| {
            let Radicand::Real { constant, .. } = &mut c.roots[0].radicand else {
                unreachable!()
            };
            *constant = Rational::zero();
        }),
        ("a zero power in a radicand", |c| {
            let Radicand::Real { factors, .. } = &mut c.roots[0].radicand else {
                unreachable!()
            };
            factors[0].1 = 0;
        }),
        ("a power in a radicand beyond a construction's", |c| {
            let Radicand::Real { factors, .. } = &mut c.roots[0].radicand else {
                unreachable!()
            };
            factors[0].1 = -i32::from(u16::MAX) - 1;
        }),
        ("a factor twice in a radicand", |c| {
            let Radicand::Real { factors, .. } = &mut c.roots[0].radicand else {
                unreachable!()
            };
            factors.push(factors[0]);
        }),
        ("a complex radicand without an imaginary part", |c| {
            let Radicand::Complex { imaginary, .. } = &mut c.roots[1].radicand else {
                unreachable!()
            };
            imaginary.terms.clear();
            imaginary.degree = 0;
        }),
        (
            "a zero power in the denominator of a complex radicand",
            |c| {
                let Radicand::Complex { denominator, .. } = &mut c.roots[1].radicand else {
                    unreachable!()
                };
                denominator[0].1 = 0;
            },
        ),
        ("a vanishing complex radicand", |c| {
            let Radicand::Complex { constant, .. } = &mut c.roots[1].radicand else {
                unreachable!()
            };
            *constant = Rational::zero();
        }),
        ("a first product of roots that is not one", |c| {
            c.monomials[0] = vec![0]
        }),
        ("a root twice in a product", |c| {
            c.monomials.push(vec![0, 0])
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

/// The variables are matched by name, in any order, and the connection keeps the
/// order of the one written; a signature that names a variable or a root twice is
/// refused.
#[test]
fn variables_are_matched_by_name() {
    let (connection, signature) = connection();
    let bytes = write(&connection, signature.epsilon, b"").unwrap();
    let mut reversed = signature.clone();
    reversed.variables.reverse();
    assert_ne!(reversed.variables, connection.variables);
    let reread = read(&bytes, &reversed, b"").unwrap();
    assert_eq!(reread.variables, connection.variables);
    assert_eq!(write(&reread, signature.epsilon, b"").unwrap(), bytes);
    let mut twice = signature.clone();
    twice.variables[1] = twice.variables[0];
    assert!(refusal(read(&bytes, &twice, b"")).contains("another system"));
    let mut twice = signature.clone();
    twice.roots[1] = twice.roots[0];
    assert!(refusal(read(&bytes, &twice, b"")).contains("another system"));
}

/// The bytes with the magic, the version and a valid hash of `payload`.
fn hashed(payload: &[u8]) -> Vec<u8> {
    let mut bytes = MAGIC.to_vec();
    bytes.extend_from_slice(&FORMAT_VERSION.to_le_bytes());
    bytes.extend_from_slice(blake3::hash(payload).as_bytes());
    bytes.extend_from_slice(payload);
    bytes
}

/// A length that the bytes state is not allocated before the bytes are there: a
/// string of the header and the digits of a large integer of the data that claim
/// more bytes than there are, behind a valid hash, are refused.
#[test]
fn huge_lengths_are_refused_without_allocation() {
    // bincode's varint of a 64-bit length: 253 and eight bytes
    let length = |n: u64| [&[253_u8][..], &n.to_le_bytes()].concat();
    for n in [u64::MAX, 1 << 40, 1 << 30] {
        let message = refusal(read(&hashed(&length(n)), &connection().1, b""));
        assert!(message.contains("malformed data"), "{n}: {message}");
    }
    let (connection, signature) = connection();
    let header = Header {
        implementation: env!("PORT_SOURCE_DIGEST"),
        key: Vec::new(),
        epsilon: signature.epsilon.get_name(),
        variables: connection.variables.iter().map(Symbol::get_name).collect(),
        roots: signature.roots.iter().map(Symbol::get_name).collect(),
        dimension: signature.dimension,
        orders: signature.order + 1,
    };
    let mut payload = bincode::serde::encode_to_vec(&header, bincode::config::standard()).unwrap();
    // one radicand, real, whose constant's numerator is a large integer
    payload.extend_from_slice(&[1, 0, 1]);
    for n in [u64::MAX, 1 << 40, 1 << 30] {
        let mut payload = payload.clone();
        payload.extend_from_slice(&length(n));
        let message = refusal(read(&hashed(&payload), &signature, b""));
        assert!(message.contains("malformed data"), "{n}: {message}");
    }
}

#[test]
fn another_rustflow_source_is_refused() {
    let (connection, signature) = connection();
    let bytes = encode(&connection, signature.epsilon, b"", "another source").unwrap();
    let message = refusal(read(&bytes, &signature, b""));
    assert!(message.contains("another RustFlow source"), "{message}");
}

fn stored(value: StoredInteger<String>) -> Vec<u8> {
    bincode::serde::encode_to_vec(value, bincode::config::standard()).unwrap()
}

fn integer_of(bytes: &[u8]) -> std::result::Result<Integer, String> {
    bincode::serde::borrow_decode_from_slice::<Read, _>(bytes, bincode::config::standard())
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
            (
                StoredInteger::<String>::Small(n),
                StoredInteger::<String>::Small(d),
            ),
            bincode::config::standard(),
        )
        .unwrap();
        struct Value(Rational);
        impl<'de> Deserialize<'de> for Value {
            fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
                rational::deserialize(d).map(Value)
            }
        }
        bincode::serde::borrow_decode_from_slice::<Value, _>(&bytes, bincode::config::standard())
            .map(|(value, _)| value.0)
    };
    assert_eq!(rational(-3, 4).unwrap(), Rational::from((-3, 4)));
    assert_eq!(rational(0, 1).unwrap(), Rational::zero());
    for (n, d) in [(1, 0), (0, 0), (0, 2), (2, 4), (1, -2), (-3, -4)] {
        assert!(rational(n, d).is_err(), "{n}/{d}");
    }
}
