//! The exact data of a
//! [`PreparedAlgebraicConnection`](super::PreparedAlgebraicConnection) as
//! bytes, so that a process can keep the preparation of a system that another
//! process made.
//!
//! The bytes are the magic [`MAGIC`], the format version as a little-endian
//! `u32`, the BLAKE3 hash of the rest, and the rest: a header and the exact data,
//! both in bincode's standard configuration through serde. The header names the
//! RustFlow source that wrote the data, a key of the caller's, and the symbols
//! (by their full names), dimension and number of epsilon orders of the
//! connection. Integers are stored as 64-bit integers or by their decimal digits,
//! and indices and counts as 64-bit integers: the bytes do not depend on the
//! platform or on Symbolica's arithmetic backend.
//!
//! A reader takes the [`ConnectionSignature`] of the system the connection will
//! serve and refuses bytes that the hash, the format version, the source digest,
//! the key or the signature reject: damaged, truncated, foreign and other-version
//! bytes. Behind a valid hash it then checks, in one pass, what the restrictions
//! and the kernel rely on (every index in its range, orders and degrees, powers
//! within the bounds of a construction), so that bytes that [`write`] did not
//! write are refused where they would make the restrictions or the kernel panic
//! or work without bound; they are not proven to be those of a construction. No
//! symbol is defined by a reader, and no length that the bytes state is
//! allocated before the bytes are there: strings are borrowed from them. The
//! connection takes the signature's symbols, by name, in the order of the
//! writer's connection.
use super::AlgebraicKinematicSystem;
use super::connection::{
    ExactConnection, ExactRoot, MonomialTable, Polynomial, Position, Radicand, SingularPolynomial,
    Term, check_orders,
};
use crate::{Error, Result};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use symbolica::prelude::*;

/// The first bytes of a stored connection.
const MAGIC: &[u8; 20] = b"RUSTFLOW-CONNECTION\0";
/// The version of the layout and of the meaning of the stored data.
pub(super) const FORMAT_VERSION: u32 = 1;
/// The magic, the format version and the hash of the rest.
const PREFIX: usize = MAGIC.len() + 4 + 32;

/// What a stored connection must belong to: the symbols, the dimension and the
/// highest epsilon order of the connection of a system, see
/// [`PreparedAlgebraicConnection::from_bytes`](super::PreparedAlgebraicConnection::from_bytes).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConnectionSignature {
    /// The symbol of the dimensional regulator.
    pub epsilon: Symbol,
    /// The variables of the system, in any order: they are matched by their full
    /// names, and a connection read keeps the order of the one written (that of
    /// its process's symbols).
    pub variables: Vec<Symbol>,
    /// The registered roots, in the order of [`AlgebraicKinematicSystem::roots`].
    pub roots: Vec<Symbol>,
    /// The number of rows and columns of the matrices.
    pub dimension: usize,
    /// The highest epsilon order, as given to
    /// [`AlgebraicKinematicSystem::prepare_connection`].
    pub order: usize,
}

impl AlgebraicKinematicSystem {
    /// The signature of the connection that
    /// [`prepare_connection(order, ..)`](Self::prepare_connection) gives. It does
    /// not depend on the matrix entries.
    pub fn connection_signature(&self, order: usize) -> ConnectionSignature {
        ConnectionSignature {
            epsilon: self.epsilon,
            variables: self.derivatives.keys().copied().collect(),
            roots: self.roots.iter().map(|root| root.symbol).collect(),
            dimension: self.derivatives.values().next().map_or(0, Vec::len),
            order,
        }
    }
}

/// The signature of `connection` with the epsilon symbol.
pub(super) fn signature(connection: &ExactConnection, epsilon: Symbol) -> ConnectionSignature {
    ConnectionSignature {
        epsilon,
        variables: connection.variables.clone(),
        roots: connection.roots.iter().map(|root| root.symbol).collect(),
        dimension: connection.dimension,
        order: connection.orders - 1,
    }
}

fn refused(reason: impl std::fmt::Display) -> Error {
    Error::Cache(format!("stored connection refused: {reason}"))
}

fn malformed(what: &str) -> Error {
    refused(format!("malformed {what}"))
}

/// The header: who wrote the data and what they belong to. Its strings are
/// borrowed from the bytes when it is read.
#[derive(Serialize, Deserialize)]
struct Header<'a> {
    /// The source digest of the RustFlow that wrote the data.
    implementation: &'a str,
    key: Vec<u8>,
    epsilon: &'a str,
    /// The full names of the variables, in the order of the connection.
    #[serde(borrow)]
    variables: Vec<&'a str>,
    #[serde(borrow)]
    roots: Vec<&'a str>,
    dimension: usize,
    orders: usize,
}

/// The exact data of a connection without its symbols, borrowed for writing.
/// Its fields are those of [`Body`], in the same order.
#[derive(Serialize)]
struct BodyRef<'a> {
    radicands: Vec<&'a Radicand<Polynomial>>,
    table: &'a MonomialTable,
    factors: &'a [Polynomial],
    factor_orders: &'a [usize],
    numerators: &'a [Polynomial],
    monomials: &'a [Vec<usize>],
    positions: &'a [Position],
    terms: &'a [Term],
    singular: &'a [SingularPolynomial],
}

/// The exact data of a connection without its symbols, as read.
#[derive(Deserialize)]
struct Body {
    radicands: Vec<Radicand<Polynomial>>,
    table: MonomialTable,
    factors: Vec<Polynomial>,
    factor_orders: Vec<usize>,
    numerators: Vec<Polynomial>,
    monomials: Vec<Vec<usize>>,
    positions: Vec<Position>,
    terms: Vec<Term>,
    singular: Vec<SingularPolynomial>,
}

/// Whether the names are distinct.
fn distinct(names: &[&str]) -> bool {
    let mut sorted = names.to_vec();
    sorted.sort_unstable();
    sorted.windows(2).all(|pair| pair[0] != pair[1])
}

/// The bytes of `connection` with the epsilon symbol and the caller's key.
pub(super) fn write(connection: &ExactConnection, epsilon: Symbol, key: &[u8]) -> Result<Vec<u8>> {
    encode(connection, epsilon, key, env!("PORT_SOURCE_DIGEST"))
}

/// The bytes of `connection` as the RustFlow source `implementation` writes them.
fn encode(
    connection: &ExactConnection,
    epsilon: Symbol,
    key: &[u8],
    implementation: &str,
) -> Result<Vec<u8>> {
    let header = Header {
        implementation,
        key: key.to_vec(),
        epsilon: epsilon.get_name(),
        variables: connection.variables.iter().map(Symbol::get_name).collect(),
        roots: connection
            .roots
            .iter()
            .map(|root| root.symbol.get_name())
            .collect(),
        dimension: connection.dimension,
        orders: connection.orders,
    };
    let body = BodyRef {
        radicands: connection.roots.iter().map(|root| &root.radicand).collect(),
        table: &connection.table,
        factors: &connection.factors,
        factor_orders: &connection.factor_orders,
        numerators: &connection.numerators,
        monomials: &connection.monomials,
        positions: &connection.positions,
        terms: &connection.terms,
        singular: &connection.singular,
    };
    let mut bytes = Vec::with_capacity(PREFIX + 8 * connection.numerator_terms());
    bytes.extend_from_slice(MAGIC);
    bytes.extend_from_slice(&FORMAT_VERSION.to_le_bytes());
    bytes.extend_from_slice(&[0; 32]);
    let config = bincode::config::standard();
    let encoding = |error: bincode::error::EncodeError| Error::Cache(error.to_string());
    bincode::serde::encode_into_std_write(&header, &mut bytes, config).map_err(encoding)?;
    bincode::serde::encode_into_std_write(&body, &mut bytes, config).map_err(encoding)?;
    let digest = blake3::hash(&bytes[PREFIX..]);
    bytes[PREFIX - 32..PREFIX].copy_from_slice(digest.as_bytes());
    Ok(bytes)
}

/// The connection that [`write`] stored in `bytes`, for a system of the given
/// signature and the caller's key.
pub(super) fn read(
    bytes: &[u8],
    signature: &ConnectionSignature,
    key: &[u8],
) -> Result<ExactConnection> {
    let rest = bytes
        .strip_prefix(MAGIC.as_slice())
        .ok_or_else(|| refused("not a stored RustFlow connection"))?;
    let Some((version, rest)) = rest.split_first_chunk::<4>() else {
        return Err(refused("truncated"));
    };
    let version = u32::from_le_bytes(*version);
    if version != FORMAT_VERSION {
        return Err(refused(format!(
            "format version {version}, this build reads version {FORMAT_VERSION}"
        )));
    }
    let Some((digest, payload)) = rest.split_first_chunk::<32>() else {
        return Err(refused("truncated"));
    };
    if blake3::hash(payload).as_bytes() != digest {
        return Err(refused(
            "checksum mismatch: the data are damaged or truncated",
        ));
    }
    // Borrowed decoding: a string is a slice of `payload`, whose length is
    // checked before it is taken, and serde preallocates a list cautiously.
    let config = bincode::config::standard();
    let decoding = |error: bincode::error::DecodeError| malformed(&format!("data: {error}"));
    let (header, read): (Header<'_>, usize) =
        bincode::serde::borrow_decode_from_slice(payload, config).map_err(decoding)?;
    if header.implementation != env!("PORT_SOURCE_DIGEST") {
        return Err(refused("written by another RustFlow source"));
    }
    if header.key != key {
        return Err(refused("written with another key"));
    }
    // The variables are matched by name: their order in a connection is that of
    // the writer's symbols, which another process may have defined in another
    // order. The roots are those of the system, in its order.
    let wanted: Vec<&str> = signature.variables.iter().map(Symbol::get_name).collect();
    let roots: Vec<&str> = signature.roots.iter().map(Symbol::get_name).collect();
    let mut sorted = (wanted.clone(), header.variables.clone());
    sorted.0.sort_unstable();
    sorted.1.sort_unstable();
    let matches = signature.epsilon.get_name() == header.epsilon
        && distinct(&wanted)
        && distinct(&roots)
        && sorted.0 == sorted.1
        && roots == header.roots
        && signature.dimension == header.dimension
        && signature.order.checked_add(1) == Some(header.orders);
    if !matches {
        return Err(refused(format!(
            "it belongs to another system: it holds epsilon {}, variables {:?}, roots {:?}, \
             dimension {} and {} epsilon orders; the signature has epsilon {}, variables {:?}, \
             roots {:?}, dimension {} and {} orders",
            header.epsilon,
            header.variables,
            header.roots,
            header.dimension,
            header.orders,
            signature.epsilon.get_name(),
            wanted,
            roots,
            signature.dimension,
            signature.order.saturating_add(1),
        )));
    }
    let variables = header
        .variables
        .iter()
        .map(|name| {
            let index = wanted
                .iter()
                .position(|wanted| wanted == name)
                .expect("the names match");
            signature.variables[index]
        })
        .collect();
    let (body, used): (Body, usize) =
        bincode::serde::borrow_decode_from_slice(&payload[read..], config).map_err(decoding)?;
    if read + used != payload.len() {
        return Err(malformed("data: trailing bytes"));
    }
    if body.radicands.len() != signature.roots.len() {
        return Err(malformed("roots"));
    }
    let connection = ExactConnection {
        variables,
        roots: signature
            .roots
            .iter()
            .zip(body.radicands)
            .map(|(&symbol, radicand)| ExactRoot { symbol, radicand })
            .collect(),
        dimension: header.dimension,
        orders: header.orders,
        table: body.table,
        factors: body.factors,
        factor_orders: body.factor_orders,
        numerators: body.numerators,
        monomials: body.monomials,
        positions: body.positions,
        terms: body.terms,
        singular: body.singular,
    };
    validate(&connection)?;
    Ok(connection)
}

/// The largest power of a factor in a radicand or a denominator, as a
/// construction bounds it (polynomial degrees are `u16`).
const LARGEST_POWER: u32 = u16::MAX as u32;

/// Whether the indices of a list of `(index, power)` are strictly ascending and
/// below `count`, and every power passes `power`.
fn ascending<P: Copy>(list: &[(usize, P)], count: usize, power: impl Fn(P) -> bool) -> bool {
    list.windows(2).all(|pair| pair[0].0 < pair[1].0)
        && list
            .iter()
            .all(|&(index, value)| index < count && power(value))
}

/// What the restrictions to segments and the kernel rely on, as a construction
/// leaves it: every index in its range, orders and degrees, factor lists with
/// ascending distinct indices and powers within the construction's bounds, sums
/// of powers that fit their integers. Data that pass are not proven to be those
/// of a construction; data that fail would make the restrictions or the kernel
/// panic or work without bound.
fn validate(connection: &ExactConnection) -> Result<()> {
    let ExactConnection {
        variables,
        roots,
        dimension,
        orders,
        table,
        factors,
        factor_orders,
        numerators,
        monomials,
        positions,
        terms,
        singular,
    } = connection;
    check_orders(*orders).map_err(refused)?;
    // One, then products of an earlier monomial and a variable, by ascending
    // total degree.
    if table.degrees.first() != Some(&0) || table.products.len() + 1 != table.degrees.len() {
        return Err(malformed("monomial table"));
    }
    for (index, &(parent, variable)) in table.products.iter().enumerate() {
        let parent = parent as usize;
        let degree = table.degrees[index + 1];
        if parent > index
            || usize::from(variable) >= variables.len()
            || table.degrees[parent].checked_add(1) != Some(degree)
            || degree < table.degrees[index]
        {
            return Err(malformed("monomial table"));
        }
    }
    // Terms of known monomials by ascending total degree, and the degree of the last.
    let polynomial = |p: &Polynomial| {
        let mut degree = 0;
        for &(monomial, _) in &p.terms {
            match table.degrees.get(monomial as usize) {
                Some(&next) if next >= degree => degree = next,
                _ => return false,
            }
        }
        p.degree == usize::from(degree)
    };
    // Irreducible factors are not constant.
    if !factors.iter().all(|f| polynomial(f) && f.degree >= 1)
        || factor_orders.len() != factors.len()
    {
        return Err(malformed("factors"));
    }
    if !numerators.iter().all(polynomial) {
        return Err(malformed("numerators"));
    }
    if !singular
        .iter()
        .all(|p| polynomial(&p.real) && polynomial(&p.imaginary))
    {
        return Err(malformed("singular polynomials"));
    }
    // Radicands do not vanish, and their factors belong to every epsilon order.
    fn of_every_order<P>(list: &[(usize, P)], factor_orders: &[usize]) -> bool {
        list.iter().all(|&(factor, _)| factor_orders[factor] == 0)
    }
    for root in roots {
        let valid = match &root.radicand {
            Radicand::Real {
                constant,
                factors: powers,
            } => {
                !constant.is_zero()
                    && ascending(powers, factors.len(), |power: i32| {
                        power != 0 && power.unsigned_abs() <= LARGEST_POWER
                    })
                    && of_every_order(powers, factor_orders)
            }
            Radicand::Complex {
                constant,
                real,
                imaginary,
                denominator,
            } => {
                !constant.is_zero()
                    && polynomial(real)
                    && polynomial(imaginary)
                    && !imaginary.terms.is_empty()
                    && ascending(denominator, factors.len(), |power: u32| {
                        (1..=LARGEST_POWER).contains(&power)
                    })
                    && of_every_order(denominator, factor_orders)
            }
        };
        if !valid {
            return Err(malformed("radicands"));
        }
    }
    // Products of distinct roots, the first one empty; the powers of the factors
    // that the kernel sums over a product fit an `i32`.
    let mut sums = std::collections::BTreeMap::<usize, i64>::new();
    let products = monomials.first().is_some_and(Vec::is_empty)
        && monomials.iter().all(|monomial| {
            sums.clear();
            monomial.windows(2).all(|pair| pair[0] < pair[1])
                && monomial.iter().all(|&root| root < roots.len())
                && monomial.iter().all(|&root| {
                    let Radicand::Real { factors, .. } = &roots[root].radicand else {
                        return true;
                    };
                    factors.iter().all(|&(factor, power)| {
                        let sum = sums.entry(factor).or_default();
                        *sum += i64::from(power);
                        i32::try_from(*sum).is_ok()
                    })
                })
        });
    if !products {
        return Err(malformed("root monomials"));
    }
    // Consecutive ranges of all terms, by row, epsilon order and column.
    let mut next = 0;
    let mut last = None;
    for position in positions {
        let place = (position.row, position.order, position.column);
        if position.row >= *dimension
            || position.column >= *dimension
            || position.order >= *orders
            || position.terms.start != next
            || position.terms.end <= next
            || last.is_some_and(|last| last >= place)
        {
            return Err(malformed("positions"));
        }
        next = position.terms.end;
        last = Some(place);
    }
    if next != terms.len() {
        return Err(malformed("positions"));
    }
    // The degree of a product of factors, if it fits an `i64`.
    let degree_of = |first: usize, list: &[(usize, u32)]| {
        list.iter()
            .try_fold(first, |sum, &(factor, power)| {
                factors[factor]
                    .degree
                    .checked_mul(power as usize)?
                    .checked_add(sum)
            })
            .filter(|&degree| i64::try_from(degree).is_ok())
    };
    for position in positions {
        // The factors of a term's denominator are those of its epsilon order.
        let of_this_order = |list: &[(usize, u32)]| {
            list.iter()
                .all(|&(factor, _)| factor_orders[factor] <= position.order)
        };
        for term in &terms[position.terms.clone()] {
            let valid = term.monomial < monomials.len()
                && ascending(&term.denominator, factors.len(), |power| {
                    (1..=LARGEST_POWER).contains(&power)
                })
                && of_this_order(&term.denominator)
                && degree_of(0, &term.denominator).is_some()
                && term.parts.iter().all(|part| {
                    part.variable < variables.len()
                        && part.numerator < numerators.len()
                        && ascending(&part.complement, factors.len(), |power| {
                            (1..=2 * LARGEST_POWER).contains(&power)
                        })
                        && of_this_order(&part.complement)
                        && degree_of(numerators[part.numerator].degree, &part.complement)
                            == Some(part.degree)
                });
            if !valid {
                return Err(malformed("terms"));
            }
        }
    }
    Ok(())
}

/// An integer as the format stores it, independently of Symbolica's arithmetic
/// backend: a 64-bit integer, or the decimal digits of a larger one (a `String`
/// when written, a slice of the bytes when read).
#[derive(Serialize, Deserialize)]
enum StoredInteger<S> {
    Small(i64),
    Large(S),
}

impl StoredInteger<String> {
    fn of(value: &Integer) -> Self {
        match value.to_i64() {
            Some(value) => Self::Small(value),
            None => Self::Large(value.to_string()),
        }
    }
}

impl<S: AsRef<str>> StoredInteger<S> {
    fn value(self) -> std::result::Result<Integer, &'static str> {
        match self {
            Self::Small(value) => Ok(Integer::from(value)),
            Self::Large(digits) => {
                let digits = digits.as_ref();
                let magnitude = digits.strip_prefix('-').unwrap_or(digits);
                if !magnitude.starts_with(|c: char| ('1'..='9').contains(&c))
                    || !magnitude.bytes().all(|b| b.is_ascii_digit())
                {
                    return Err("an integer is not written in decimal digits");
                }
                let value = digits
                    .parse::<Integer>()
                    .map_err(|_| "an integer is not written in decimal digits")?;
                if value.to_i64().is_some() {
                    return Err("a 64-bit integer is stored by its digits");
                }
                Ok(value)
            }
        }
    }
}

struct Portable<'a>(&'a Integer);

impl Serialize for Portable<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        StoredInteger::of(self.0).serialize(serializer)
    }
}

struct Read(Integer);

impl<'de> Deserialize<'de> for Read {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> std::result::Result<Self, D::Error> {
        StoredInteger::<&'de str>::deserialize(deserializer)?
            .value()
            .map(Read)
            .map_err(serde::de::Error::custom)
    }
}

/// An [`Integer`] field in the portable form.
pub(super) mod integer {
    use super::*;

    pub(crate) fn serialize<S: Serializer>(
        value: &Integer,
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        Portable(value).serialize(serializer)
    }

    pub(crate) fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> std::result::Result<Integer, D::Error> {
        Ok(Read::deserialize(deserializer)?.0)
    }
}

/// The terms of a [`Polynomial`]: indices of monomials and portable integers.
pub(super) mod integer_terms {
    use super::*;

    pub(crate) fn serialize<S: Serializer>(
        terms: &[(u32, Integer)],
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        serializer.collect_seq(
            terms
                .iter()
                .map(|(monomial, value)| (monomial, Portable(value))),
        )
    }

    pub(crate) fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> std::result::Result<Vec<(u32, Integer)>, D::Error> {
        Ok(Vec::<(u32, Read)>::deserialize(deserializer)?
            .into_iter()
            .map(|(monomial, value)| (monomial, value.0))
            .collect())
    }
}

/// A [`Rational`] field: numerator and positive denominator without a common
/// factor, as portable integers.
pub(super) mod rational {
    use super::*;

    pub(crate) fn serialize<S: Serializer>(
        value: &Rational,
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        (
            Portable(value.numerator_ref()),
            Portable(value.denominator_ref()),
        )
            .serialize(serializer)
    }

    pub(crate) fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> std::result::Result<Rational, D::Error> {
        let (Read(numerator), Read(denominator)) = <(Read, Read)>::deserialize(deserializer)?;
        if denominator.is_zero()
            || denominator.is_negative()
            || !numerator.gcd(&denominator).is_one()
        {
            return Err(serde::de::Error::custom(
                "a rational number is not in lowest terms with a positive denominator",
            ));
        }
        Ok(Rational::from((numerator, denominator)))
    }
}

#[cfg(test)]
#[path = "stored_tests.rs"]
mod tests;
