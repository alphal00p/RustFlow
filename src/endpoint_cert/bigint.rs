//! Arbitrary-precision signed integers (sign + little-endian `u32` limbs).
//!
//! Only what the witness checker and the ball arithmetic need: exact
//! addition, subtraction, multiplication, truncating division, gcd, shifts,
//! bit length and decimal conversion. Every operation is exact.

// Limb kernels index several slices with one carry chain.
#![allow(clippy::needless_range_loop)]

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct BigInt {
    neg: bool,
    mag: Vec<u32>,
}

fn trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        match a[i].cmp(&b[i]) {
            Ordering::Equal => continue,
            o => return o,
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut out = Vec::with_capacity(long.len() + 1);
    let mut carry = 0u64;
    for i in 0..long.len() {
        let s = long[i] as u64 + short.get(i).copied().unwrap_or(0) as u64 + carry;
        out.push(s as u32);
        carry = s >> 32;
    }
    if carry != 0 {
        out.push(carry as u32);
    }
    trim(&mut out);
    out
}

/// `a - b` for `|a| >= |b|`.
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    debug_assert!(cmp_mag(a, b) != Ordering::Less);
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut d = a[i] as i64 - borrow - b.get(i).copied().unwrap_or(0) as i64;
        if d < 0 {
            d += 1 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out.push(d as u32);
    }
    debug_assert_eq!(borrow, 0);
    trim(&mut out);
    out
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry = 0u64;
        for (j, &y) in b.iter().enumerate() {
            let t = x as u64 * y as u64 + out[i + j] as u64 + carry;
            out[i + j] = t as u32;
            carry = t >> 32;
        }
        let mut k = i + b.len();
        while carry != 0 {
            let t = out[k] as u64 + carry;
            out[k] = t as u32;
            carry = t >> 32;
            k += 1;
        }
    }
    trim(&mut out);
    out
}

fn shl_mag(a: &[u32], bits: u64) -> Vec<u32> {
    if a.is_empty() {
        return Vec::new();
    }
    let limbs = (bits / 32) as usize;
    let rem = (bits % 32) as u32;
    let mut out = vec![0u32; limbs];
    if rem == 0 {
        out.extend_from_slice(a);
    } else {
        let mut carry = 0u32;
        for &x in a {
            out.push((x << rem) | carry);
            carry = x >> (32 - rem);
        }
        if carry != 0 {
            out.push(carry);
        }
    }
    trim(&mut out);
    out
}

/// Floor of `a / 2^bits` on magnitudes, plus whether any nonzero bit was dropped.
fn shr_mag(a: &[u32], bits: u64) -> (Vec<u32>, bool) {
    let limbs = (bits / 32) as usize;
    if limbs >= a.len() {
        return (Vec::new(), !a.is_empty());
    }
    let rem = (bits % 32) as u32;
    let mut inexact = a[..limbs].iter().any(|&x| x != 0);
    let src = &a[limbs..];
    let mut out = Vec::with_capacity(src.len());
    if rem == 0 {
        out.extend_from_slice(src);
    } else {
        inexact |= src[0] & ((1u32 << rem) - 1) != 0;
        for i in 0..src.len() {
            let hi = src.get(i + 1).copied().unwrap_or(0);
            out.push((src[i] >> rem) | (hi << (32 - rem)));
        }
    }
    trim(&mut out);
    (out, inexact)
}

/// Knuth algorithm D on magnitudes; returns (quotient, remainder).
fn divrem_mag(u: &[u32], v: &[u32]) -> (Vec<u32>, Vec<u32>) {
    assert!(!v.is_empty(), "division by zero");
    if cmp_mag(u, v) == Ordering::Less {
        return (Vec::new(), u.to_vec());
    }
    if v.len() == 1 {
        let d = v[0] as u64;
        let mut q = vec![0u32; u.len()];
        let mut r = 0u64;
        for i in (0..u.len()).rev() {
            let cur = (r << 32) | u[i] as u64;
            q[i] = (cur / d) as u32;
            r = cur % d;
        }
        trim(&mut q);
        let r = if r == 0 { Vec::new() } else { vec![r as u32] };
        return (q, r);
    }
    let n = v.len();
    let m = u.len() - n;
    let s = v[n - 1].leading_zeros();
    let shift = |x: &[u32], extra: bool| -> Vec<u32> {
        let mut out = Vec::with_capacity(x.len() + 1);
        let mut carry = 0u32;
        for &w in x {
            if s == 0 {
                out.push(w);
            } else {
                out.push((w << s) | carry);
                carry = w >> (32 - s);
            }
        }
        if extra {
            out.push(carry);
        }
        out
    };
    let vn = shift(v, false);
    let mut un = shift(u, true);
    let base = 1u64 << 32;
    let mut q = vec![0u32; m + 1];
    for j in (0..=m).rev() {
        let num = ((un[j + n] as u64) << 32) | un[j + n - 1] as u64;
        let mut qhat = num / vn[n - 1] as u64;
        let mut rhat = num % vn[n - 1] as u64;
        while qhat >= base || qhat * vn[n - 2] as u64 > ((rhat << 32) | un[j + n - 2] as u64) {
            qhat -= 1;
            rhat += vn[n - 1] as u64;
            if rhat >= base {
                break;
            }
        }
        let mut borrow = 0i64;
        let mut carry = 0u64;
        for i in 0..n {
            let p = qhat * vn[i] as u64 + carry;
            carry = p >> 32;
            let t = un[i + j] as i64 - borrow - (p & 0xffff_ffff) as i64;
            un[i + j] = t as u32;
            borrow = i64::from(t < 0);
        }
        let t = un[j + n] as i64 - borrow - carry as i64;
        un[j + n] = t as u32;
        if t < 0 {
            qhat -= 1;
            let mut c = 0u64;
            for i in 0..n {
                let s2 = un[i + j] as u64 + vn[i] as u64 + c;
                un[i + j] = s2 as u32;
                c = s2 >> 32;
            }
            un[j + n] = un[j + n].wrapping_add(c as u32);
        }
        q[j] = qhat as u32;
    }
    trim(&mut q);
    un.truncate(n);
    let mut r = Vec::with_capacity(n);
    for i in 0..n {
        if s == 0 {
            r.push(un[i]);
        } else {
            let hi = un.get(i + 1).copied().unwrap_or(0);
            r.push((un[i] >> s) | (hi << (32 - s)));
        }
    }
    trim(&mut r);
    (q, r)
}

impl BigInt {
    pub fn zero() -> Self {
        Self::default()
    }
    pub fn one() -> Self {
        Self::from_u64(1)
    }
    fn from_parts(neg: bool, mut mag: Vec<u32>) -> Self {
        trim(&mut mag);
        let neg = neg && !mag.is_empty();
        Self { neg, mag }
    }
    pub fn from_u64(v: u64) -> Self {
        Self::from_parts(false, vec![v as u32, (v >> 32) as u32])
    }
    pub fn from_i64(v: i64) -> Self {
        let mut r = Self::from_u64(v.unsigned_abs());
        r.neg = v < 0;
        r
    }
    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }
    pub fn is_negative(&self) -> bool {
        self.neg
    }
    pub fn signum(&self) -> i32 {
        if self.is_zero() {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }
    pub fn abs(&self) -> Self {
        Self::from_parts(false, self.mag.clone())
    }
    /// Number of significant bits of |self| (0 for zero).
    pub fn bit_len(&self) -> u64 {
        match self.mag.last() {
            None => 0,
            Some(&top) => (self.mag.len() as u64 - 1) * 32 + (32 - top.leading_zeros()) as u64,
        }
    }
    /// Number of trailing zero bits of |self| (0 for zero).
    pub fn trailing_zeros(&self) -> u64 {
        for (i, &w) in self.mag.iter().enumerate() {
            if w != 0 {
                return i as u64 * 32 + w.trailing_zeros() as u64;
            }
        }
        0
    }
    pub fn shl(&self, bits: u64) -> Self {
        Self::from_parts(self.neg, shl_mag(&self.mag, bits))
    }
    /// Truncation toward zero of `self / 2^bits` and whether it was inexact.
    pub fn shr_trunc(&self, bits: u64) -> (Self, bool) {
        let (m, inexact) = shr_mag(&self.mag, bits);
        (Self::from_parts(self.neg, m), inexact)
    }
    /// Truncating division (quotient rounds toward zero, remainder has the sign of self).
    pub fn divrem(&self, d: &Self) -> (Self, Self) {
        let (q, r) = divrem_mag(&self.mag, &d.mag);
        (
            Self::from_parts(self.neg != d.neg, q),
            Self::from_parts(self.neg, r),
        )
    }
    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = x.divrem(&y);
            x = y;
            y = r;
        }
        x
    }
    pub fn pow(&self, mut e: u32) -> Self {
        let mut base = self.clone();
        let mut acc = Self::one();
        while e > 0 {
            if e & 1 == 1 {
                acc = &acc * &base;
            }
            base = &base * &base;
            e >>= 1;
        }
        acc
    }
    /// Top `bits` (<= 64) bits of |self| as an integer, the shift applied and inexactness.
    pub fn top_bits(&self, bits: u32) -> (u64, u64, bool) {
        let len = self.bit_len();
        let shift = len.saturating_sub(bits as u64);
        let (m, inexact) = shr_mag(&self.mag, shift);
        let v =
            m.first().copied().unwrap_or(0) as u64 | (m.get(1).copied().unwrap_or(0) as u64) << 32;
        (v, shift, inexact)
    }
    /// Parse a decimal integer with optional sign.
    pub fn parse(s: &str) -> Option<Self> {
        let s = s.trim();
        let (neg, digits) = match s.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, s.strip_prefix('+').unwrap_or(s)),
        };
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let mut mag: Vec<u32> = Vec::new();
        for chunk in digits.as_bytes().chunks(9) {
            let mut val = 0u64;
            for &b in chunk {
                val = val * 10 + (b - b'0') as u64;
            }
            let mul = 10u64.pow(chunk.len() as u32);
            let mut carry = val;
            for w in mag.iter_mut() {
                let t = *w as u64 * mul + carry;
                *w = t as u32;
                carry = t >> 32;
            }
            while carry != 0 {
                mag.push(carry as u32);
                carry >>= 32;
            }
        }
        Some(Self::from_parts(neg, mag))
    }
}

impl fmt::Display for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        let mut chunks = Vec::new();
        let mut cur = self.mag.clone();
        while !cur.is_empty() {
            let mut r = 0u64;
            for i in (0..cur.len()).rev() {
                let t = (r << 32) | cur[i] as u64;
                cur[i] = (t / 1_000_000_000) as u32;
                r = t % 1_000_000_000;
            }
            trim(&mut cur);
            chunks.push(r as u32);
        }
        let mut s = String::new();
        if self.neg {
            s.push('-');
        }
        s.push_str(&chunks.last().unwrap().to_string());
        for c in chunks.iter().rev().skip(1) {
            s.push_str(&format!("{c:09}"));
        }
        f.write_str(&s)
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.neg, other.neg) {
            (false, true) => Ordering::Greater,
            (true, false) => Ordering::Less,
            (false, false) => cmp_mag(&self.mag, &other.mag),
            (true, true) => cmp_mag(&other.mag, &self.mag),
        }
    }
}

impl Add for &BigInt {
    type Output = BigInt;
    fn add(self, o: &BigInt) -> BigInt {
        if self.neg == o.neg {
            return BigInt::from_parts(self.neg, add_mag(&self.mag, &o.mag));
        }
        match cmp_mag(&self.mag, &o.mag) {
            Ordering::Equal => BigInt::zero(),
            Ordering::Greater => BigInt::from_parts(self.neg, sub_mag(&self.mag, &o.mag)),
            Ordering::Less => BigInt::from_parts(o.neg, sub_mag(&o.mag, &self.mag)),
        }
    }
}
impl Neg for &BigInt {
    type Output = BigInt;
    fn neg(self) -> BigInt {
        BigInt::from_parts(!self.neg, self.mag.clone())
    }
}
impl Sub for &BigInt {
    type Output = BigInt;
    fn sub(self, o: &BigInt) -> BigInt {
        self + &(-o)
    }
}
impl Mul for &BigInt {
    type Output = BigInt;
    fn mul(self, o: &BigInt) -> BigInt {
        BigInt::from_parts(self.neg != o.neg, mul_mag(&self.mag, &o.mag))
    }
}

impl BigInt {
    pub fn from_u128(v: u128) -> Self {
        Self::from_parts(
            false,
            vec![
                v as u32,
                (v >> 32) as u32,
                (v >> 64) as u32,
                (v >> 96) as u32,
            ],
        )
    }
    /// Exact conversion; never narrows (`must_fix #4`: widen before adding).
    pub fn from_i128(v: i128) -> Self {
        let mut r = Self::from_u128(v.unsigned_abs());
        r.neg = v < 0 && !r.mag.is_empty();
        r
    }
    /// `floor(sqrt(self))` for `self >= 0` (Newton iteration from above); `None` if negative.
    pub fn isqrt_floor(&self) -> Option<Self> {
        if self.neg {
            return None;
        }
        if self.is_zero() {
            return Some(Self::zero());
        }
        let mut x = Self::one().shl(self.bit_len() / 2 + 1);
        loop {
            let (q, _) = self.divrem(&x);
            let (y, _) = (&x + &q).shr_trunc(1);
            if y >= x {
                return Some(x);
            }
            x = y;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(s: &str) -> BigInt {
        BigInt::parse(s).unwrap()
    }

    #[test]
    fn decimal_round_trip_and_arithmetic() {
        let a = p("1000000000000000000000000000000000000000000000000"); // 10^48
        assert_eq!(a, BigInt::from_u64(10).pow(48));
        assert_eq!(a.to_string(), format!("1{}", "0".repeat(48)));
        let b = &BigInt::one() - &a;
        assert_eq!((&a + &b), BigInt::one());
        assert_eq!(
            p("-12345678901234567890").to_string(),
            "-12345678901234567890"
        );
        assert_eq!((&p("-7") * &p("6")).to_string(), "-42");
    }

    #[test]
    fn division_matches_reconstruction() {
        let cases = [
            (
                "340282366920938463463374607431768211457",
                "18446744073709551629",
            ),
            (
                "-98765432109876543210987654321098765432109876543210",
                "123456789012345678901",
            ),
            ("79228162514264337593543950336", "4294967296"),
            ("5", "-3"),
            ("18446744073709551616", "18446744073709551615"),
        ];
        for (u, v) in cases {
            let (u, v) = (p(u), p(v));
            let (q, r) = u.divrem(&v);
            assert_eq!(&(&q * &v) + &r, u);
            assert!(r.abs() < v.abs());
            assert!(r.is_zero() || r.is_negative() == u.is_negative());
        }
    }

    #[test]
    fn knuth_d_add_back_path() {
        // Classic add-back trigger for 32-bit limbs (Hacker's Delight test vector).
        let u = BigInt::from_parts(false, vec![0, 0x7fff_8000, 0x8000_0000]);
        let v = BigInt::from_parts(false, vec![1, 0x0000_8000, 0x8000_0000]);
        let (q, r) = u.divrem(&v);
        assert_eq!(&(&q * &v) + &r, u);
        assert!(r < v);
        let u = BigInt::from_parts(false, vec![0x0000_0003, 0x0000_0000, 0x8000_0000]);
        let v = BigInt::from_parts(false, vec![0x0000_0001, 0x0000_0000, 0x2000_0000]);
        let (q, r) = u.divrem(&v);
        assert_eq!(&(&q * &v) + &r, u);
    }

    #[test]
    fn randomized_agreement_with_i128() {
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let big = |v: i128| BigInt::parse(&v.to_string()).unwrap();
        for _ in 0..4000 {
            let a = (next() as i128) << (next() % 60) | next() as i128;
            let a = if next() & 1 == 1 { -a } else { a };
            let b = (next() >> (next() % 63)) as i128 | 1;
            let b = if next() & 1 == 1 { -b } else { b };
            let (q, r) = big(a).divrem(&big(b));
            assert_eq!(q, big(a / b));
            assert_eq!(r, big(a % b));
            assert_eq!((&big(a) + &big(b)), big(a + b));
            assert_eq!((&big(a >> 64) * &big(b)), big((a >> 64) * b));
            assert_eq!(big(a).to_string(), a.to_string());
            assert_eq!(big(a).cmp(&big(b)), a.cmp(&b));
        }
    }

    #[test]
    fn wide_conversion_and_isqrt() {
        assert_eq!(
            BigInt::from_i128(i128::MIN).to_string(),
            i128::MIN.to_string()
        );
        assert_eq!(
            BigInt::from_i128(i128::from(i64::MIN) - 1).to_string(),
            "-9223372036854775809"
        );
        for n in [0u64, 1, 2, 3, 4, 15, 16, 17, 1 << 40, u64::MAX] {
            let r = BigInt::from_u64(n).isqrt_floor().unwrap();
            let r1 = &r + &BigInt::one();
            assert!(
                &r * &r <= BigInt::from_u64(n) && &r1 * &r1 > BigInt::from_u64(n),
                "{n}"
            );
        }
        assert!(BigInt::from_i64(-4).isqrt_floor().is_none());
    }

    #[test]
    fn shifts_and_gcd() {
        let a = p("123456789123456789123456789");
        assert_eq!(a.shl(77).shr_trunc(77), (a.clone(), false));
        assert!(BigInt::from_u64(5).shr_trunc(1).1);
        assert_eq!(BigInt::gcd(&p("462"), &p("-1071")), p("21"));
        assert_eq!(BigInt::from_u64(1 << 40).bit_len(), 41);
        assert_eq!(BigInt::from_u64(1 << 40).trailing_zeros(), 40);
    }
}
