//! Eight 64-bit lanes on every processor, chosen when the program runs.
//!
//! The kernels are written once, with the names of the AVX-512 intrinsics. Their text
//! is compiled three times: in [`avx512`] the names are the intrinsics themselves, in
//! [`avx2`] functions for two vectors of 256 bits, in [`plain`] functions in ordinary
//! Rust for everything else. Every function gives the same bits as the instruction
//! whose name it has, for all arguments that the kernels can have, so the results do not
//! depend on the processor.
//!
//! A kernel file is taken in with `include!` by three modules `avx512`, `avx2` and
//! `plain`, and [`by_way`] calls the one of the [`Way`]. Functions in `featured!` are
//! compiled for the instructions of their module; the others are put into those.
use std::sync::OnceLock;

/// The instructions that the kernels use. A value exists only where the processor has
/// them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Way {
    /// AVX-512 F, DQ, CD and IFMA.
    #[cfg(target_arch = "x86_64")]
    Avx512(Proof),
    /// AVX2 with FMA.
    #[cfg(target_arch = "x86_64")]
    Avx2(Proof),
    /// Nothing special.
    Plain,
}

/// Made by [`Way::all`] only.
#[cfg(target_arch = "x86_64")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Proof(());

impl Way {
    /// All that this processor has, the fastest first.
    pub(crate) fn all() -> Vec<Self> {
        let mut all = vec![];
        #[cfg(target_arch = "x86_64")]
        {
            if is_x86_feature_detected!("avx512f")
                && is_x86_feature_detected!("avx512dq")
                && is_x86_feature_detected!("avx512cd")
                && is_x86_feature_detected!("avx512ifma")
            {
                all.push(Self::Avx512(Proof(())));
            }
            if is_x86_feature_detected!("avx2")
                && is_x86_feature_detected!("fma")
                && is_x86_feature_detected!("bmi2")
                && is_x86_feature_detected!("lzcnt")
            {
                all.push(Self::Avx2(Proof(())));
            }
        }
        all.push(Self::Plain);
        all
    }

    /// The fastest one. The environment variable `RUSTFLOW_VECTORS` with the value
    /// `avx2` or `plain` leaves out what is faster than that, for comparisons.
    pub(crate) fn best() -> Self {
        static BEST: OnceLock<Way> = OnceLock::new();
        *BEST.get_or_init(|| {
            let most = match std::env::var("RUSTFLOW_VECTORS").as_deref() {
                Ok("plain") => 0,
                Ok("avx2") => 1,
                _ => 2,
            };
            let mut all = Self::all().into_iter();
            all.find(|way| way.rank() <= most).unwrap_or(Self::Plain)
        })
    }

    /// As in `RUSTFLOW_VECTORS`.
    pub(crate) fn name(self) -> &'static str {
        ["plain", "avx2", "avx512"][self.rank()]
    }

    fn rank(self) -> usize {
        match self {
            #[cfg(target_arch = "x86_64")]
            Self::Avx512(_) => 2,
            #[cfg(target_arch = "x86_64")]
            Self::Avx2(_) => 1,
            Self::Plain => 0,
        }
    }
}

/// Call the function of the module `avx512`, `avx2` or `plain` that belongs to a way.
macro_rules! by_way {
    ($way:expr, $name:ident $(::<$($generic:tt),*>)? ($($argument:expr),* $(,)?)) => {
        {
            // SAFETY: a way exists only on processors with its instructions.
            #[allow(unused_unsafe)]
            let result = unsafe {
            match $way {
                #[cfg(target_arch = "x86_64")]
                $crate::wide::Way::Avx512(_) => avx512::$name$(::<$($generic),*>)?($($argument),*),
                #[cfg(target_arch = "x86_64")]
                $crate::wide::Way::Avx2(_) => avx2::$name$(::<$($generic),*>)?($($argument),*),
                $crate::wide::Way::Plain => plain::$name$(::<$($generic),*>)?($($argument),*),
            }
            };
            result
        }
    };
}
pub(crate) use by_way;

#[cfg(target_arch = "x86_64")]
macro_rules! featured_avx512 {
    ($($item:tt)*) => {
        #[target_feature(enable = "avx512f,avx512dq,avx512cd,avx512ifma")]
        $($item)*
    };
}
#[cfg(target_arch = "x86_64")]
macro_rules! featured_avx2 {
    ($($item:tt)*) => {
        #[target_feature(enable = "avx2,fma,bmi2,lzcnt")]
        $($item)*
    };
}
macro_rules! featured_plain {
    ($($item:tt)*) => { $($item)* };
}

/// The intrinsics.
#[cfg(target_arch = "x86_64")]
pub(crate) mod avx512 {
    pub(crate) use super::array;
    pub(crate) use crate::linear_source::NATIVE_512 as NATIVE;
    pub(crate) use featured_avx512 as featured;
    pub(crate) use std::arch::x86_64::*;
}

#[cfg(target_arch = "x86_64")]
pub(crate) mod avx2;
pub(crate) mod plain;

/// `std::array::from_fn` inside the caller. That of the library can stay a function of its
/// own, without the instructions of the caller, and then every step is a call.
#[inline(always)]
pub(crate) fn array<T: Copy, const N: usize>(mut f: impl FnMut(usize) -> T) -> [T; N] {
    const { assert!(N > 0) }
    let mut all = [f(0); N];
    for i in 1..N {
        all[i] = f(i);
    }
    all
}

/// The exponent of a number; minus infinity for zero, infinity and NaN as they are.
#[inline(always)]
fn exponent_of(x: f64) -> f64 {
    let bits = x.to_bits() & !(1 << 63);
    match bits >> 52 {
        0 if bits == 0 => f64::NEG_INFINITY,
        0 => f64::from(-1011 - bits.leading_zeros() as i32),
        2047 => f64::from_bits(bits),
        exponent => f64::from(exponent as i32 - 1023),
    }
}

/// `a * 2^by` for an integer `by`, in steps of which at most the last one rounds.
#[cold]
fn scaled(a: f64, by: f64) -> f64 {
    if a == 0.0 || !a.is_finite() || by.is_nan() {
        return a + if by.is_nan() { by } else { 0.0 };
    }
    // To an exponent near zero first, which is exact, then up or down.
    let exponent = exponent_of(a);
    let mantissa = if exponent < -1022.0 {
        a * 2_f64.powi(600) * 2_f64.powi(-600 - exponent as i32)
    } else {
        a * 2_f64.powi(-(exponent as i32) / 2)
            * 2_f64.powi(-(exponent as i32) + exponent as i32 / 2)
    };
    let total = (exponent + by).clamp(-5000.0, 5000.0) as i32;
    match total {
        1024.. => f64::INFINITY.copysign(a),
        -1022..1024 => mantissa * 2_f64.powi(total / 2) * 2_f64.powi(total - total / 2),
        -1100..-1022 => {
            mantissa
                * 2_f64.powi(-1000)
                * f64::from_bits(1023_u64.wrapping_add_signed(i64::from(total) + 1000) << 52)
        }
        _ => 0_f64.copysign(a),
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
mod tests;
