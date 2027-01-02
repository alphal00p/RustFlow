//! Every operation against exact integers, and the versions against each other.
use super::*;
use crate::wide::Way;
use rug::{Float, Integer};

struct Random(u64);

impl Random {
    /// The generator SplitMix64.
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ z >> 30).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ z >> 27).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ z >> 31
    }

    /// Limbs with many zeros and ones, below a top with `free` unused bits.
    fn number<const K: usize>(&mut self, free: impl Fn(u64) -> u32) -> [Lanes; K] {
        let mut out = [Lanes::default(); K];
        for l in 0..LANES {
            for limb in &mut out {
                limb.0[l] = match self.next() % 16 {
                    0 => 0,
                    1 => LIMB_MASK,
                    _ => self.next() & LIMB_MASK,
                };
            }
            let top = &mut out[K - 1].0[l];
            *top = ((*top << 12) as i64 >> 12 >> free(self.next())) as u64;
        }
        out
    }
}

/// The value of columns that may be signed.
fn value(columns: &[Lanes], l: usize) -> Integer {
    let limbs = columns.iter().rev();
    limbs.fold(Integer::new(), |sum, limb| {
        (sum << LIMB_BITS) + limb.0[l] as i64
    })
}

/// The value of limbs of 52 bits, also in the top.
fn unsigned(limbs: &[Lanes], l: usize) -> Integer {
    let bits = LIMB_BITS * limbs.len() as u32;
    let limbs = limbs.iter().rev();
    let sum = limbs.fold(Integer::new(), |sum, limb| (sum << LIMB_BITS) + limb.0[l]);
    let negative = sum.significant_bits() == bits;
    sum - (Integer::from(u8::from(negative)) << bits)
}

/// All results of one round, to compare the versions.
type Results = Vec<Vec<Lanes>>;

fn round<V: Vector, const K: usize, const N: usize>(v: V, random: &mut Random) -> Results {
    let (length, long) = (LIMB_BITS * K as u32, LIMB_BITS * N as u32);
    let mut results: Results = vec![];

    // Products.
    let entries: [[Lanes; K]; 3] = std::array::from_fn(|_| random.number(|_| 0));
    let mut factor: [Lanes; K] = random.number(|r| 4 + (r % 3) as u32 * 7);
    factor[K - 1]
        .0
        .iter_mut()
        .for_each(|limb| *limb &= LIMB_MASK);
    let before: [[Lanes; N]; 4] = std::array::from_fn(|_| random.number(|_| 2));
    let mut work = before;
    let (place, columns) = ([0, 3, 1, 2], [2, 1, 3]);
    add_products(v, &mut work, &place, &entries, &columns, &factor, &entries);
    assert_eq!(work[0], before[0]);
    for (entry, &column) in entries.iter().zip(&columns) {
        let slot = place[column as usize] as usize;
        for l in 0..LANES {
            let exact = (value(entry, l) * unsigned(&factor, l)) >> (2 * length - long);
            let error = value(&work[slot], l) - value(&before[slot], l) - exact;
            assert!(error.abs() < 16, "product");
        }
    }

    // Carries and a larger unit.
    let sums = work;
    assert_eq!(settle(v, &mut work), 0);
    let mut rescaled = sums;
    rescale(v, &mut rescaled, 0xa5);
    for ((sum, settled), rescaled) in sums.iter().zip(&work).zip(&rescaled) {
        for l in 0..LANES {
            let sum = value(sum, l);
            assert_eq!(sum, value(settled, l));
            let by = if 0xa5 >> l & 1 == 1 { RESCALE_BITS } else { 0 };
            assert_eq!(sum >> by, value(rescaled, l));
        }
    }

    // A complete row, with small numbers in one lane and zeros in another.
    let small = random.next() as usize % (LANES * N);
    for limb in N - small / LANES..N {
        work.iter_mut()
            .for_each(|entry| entry[limb].0[small % LANES] = 0);
    }
    work.iter_mut().flatten().for_each(|limb| limb.0[3] = 0);
    let complete = work;
    let (mut first, mut rest) = ([[Lanes::default(); K]], [[Lanes::default(); K]; 3]);
    let shift = finish(v, &mut work, &mut first, &mut rest);
    let row = [first[0], rest[0], rest[1], rest[2]];
    for l in 0..LANES {
        let mut largest = 0;
        for (entry, stored) in complete.iter().zip(&row) {
            let (exact, stored) = (value(entry, l), value(stored, l));
            largest = largest.max(Integer::from(stored.abs_ref()).significant_bits());
            let Some(shift) = shift[l] else {
                assert_eq!((exact, stored), (Integer::new(), Integer::new()));
                continue;
            };
            let shift = shift - (long - length) as i32;
            let up = shift.max(0) as u32;
            assert_eq!(exact << up >> shift.min(0).unsigned_abs(), stored, "row");
        }
        assert!(shift[l].is_none() || largest >= length - 1);
    }

    // Prepared pivots, also very small ones, and the factor of a step.
    let mut pivot: [Lanes; K] = random.number(|r| [0, 0, 1, 3, 17, 40, 47, 51][r as usize % 8]);
    for l in 0..LANES {
        let zeros = [0, 0, 0, 0, 1, K - 2][random.next() as usize % 6];
        if zeros > 0 {
            let negative = pivot[K - 1].0[l] as i64 >> 63;
            for limb in &mut pivot[K - zeros..] {
                limb.0[l] = negative as u64 & LIMB_MASK;
            }
            pivot[K - 1].0[l] = negative as u64;
            pivot[0].0[l] |= 1;
        }
    }
    let mut prepared = vec![Lanes::default(); K + 2];
    let zeros = reciprocal(v, &pivot, &mut prepared);
    let entry = &before[1];
    let mut step = [Lanes::default(); K];
    let full = multiplier(v, entry, &prepared, &mut step);
    for (l, &zeros) in zeros.iter().enumerate() {
        let pivot = value(&pivot, l);
        let bits = Integer::from(pivot.abs_ref()).significant_bits();
        assert_eq!(zeros, length - bits.min(length));
        let rest = prepared[K + 1].0[l] as u32 * RESCALE_BITS;
        assert!(rest == 0 || zeros - rest > 48 - RESCALE_BITS);
        // M has the relative accuracy of a full number.
        let inverse = unsigned(&prepared[..=K], l);
        let exact = Integer::from(-1) << (2 * length);
        let error = Integer::from(&inverse * &pivot) - (exact >> rest);
        assert!(
            error.significant_bits() <= length + 4 - rest.min(length),
            "pivot"
        );
        let exact = (value(entry, l) * inverse) >> long;
        let size = Integer::from(exact.abs_ref()).significant_bits();
        if full >> l & 1 == 1 {
            assert!(size + 3 >= length, "a unit is large enough");
        } else {
            assert!(size + 3 <= length, "a unit is too small");
            assert_eq!(unsigned(&step, l), exact);
        }
    }

    // Numbers of any size.
    let numbers: [Float; LANES] = std::array::from_fn(|l| {
        let number = Float::with_val(length + 30, value(&entries[0], l));
        number >> (random.next() % 300) as u32
    });
    let number = Number::<K>::new(&numbers);
    let unit = std::array::from_fn(|l| number.exponent[l] + (random.next() % 400) as i32);
    let mut sum = before[0];
    add_number(v, &number, &unit, &mut sum);
    for l in 0..LANES {
        let exact = numbers[l].clone() << (long as i32 - unit[l]);
        let exact = exact.floor().to_integer().expect("finite");
        let error = value(&sum, l) - value(&before[0], l) - exact;
        assert!(error.abs() <= 1, "number");
    }

    results.extend(sums.map(Vec::from));
    results.extend(rescaled.map(Vec::from));
    results.extend(row.map(Vec::from));
    results.extend([prepared, step.to_vec(), sum.to_vec()]);
    results.push(vec![lanes(|l| u64::from(full >> l & 1))]);
    results
}

fn rounds<const K: usize, const N: usize>() {
    for seed in 0..200 {
        let portable = round::<_, K, N>(Portable, &mut Random(seed));
        for way in Way::all() {
            let random = &mut Random(seed);
            let result = match way {
                #[cfg(target_arch = "x86_64")]
                Way::Avx512(_) => round::<_, K, N>(avx512::Native, random),
                #[cfg(target_arch = "x86_64")]
                Way::Avx2(_) => round::<_, K, N>(avx2::Native, random),
                Way::Plain => continue,
            };
            assert_eq!(portable, result, "{way:?}");
        }
    }
}

#[test]
fn operations_with_three_and_four_limbs_match_integers() {
    rounds::<3, 3>();
    rounds::<3, 4>();
    rounds::<4, 5>();
}

#[test]
fn operations_with_five_and_six_limbs_match_integers() {
    rounds::<5, 5>();
    rounds::<5, 6>();
    rounds::<6, 7>();
}

#[test]
fn operations_with_seven_and_eight_limbs_match_integers() {
    rounds::<7, 8>();
    rounds::<8, 8>();
    rounds::<8, 9>();
}

#[test]
fn operations_with_nine_to_twelve_limbs_match_integers() {
    rounds::<9, 10>();
    rounds::<10, 10>();
    rounds::<11, 12>();
    rounds::<12, 13>();
}

#[test]
fn a_unit_that_is_too_small_is_reported() {
    // Sums above the range are seen before a column can overflow.
    let mut work = [[Lanes::default(); 5]; 2];
    let large = Lanes([LIMB_MASK >> 1; LANES]);
    let factor = [large; 4];
    let entries = [[large; 4]];
    let mut products = 0;
    loop {
        for _ in 0..products_between_carries(4) {
            add_products(Portable, &mut work, &[1], &entries, &[0], &factor, &entries);
            products += 1;
        }
        if settle(Portable, &mut work) != 0 {
            break;
        }
    }
    let exact = (value(&entries[0], 0) * unsigned(&factor, 0) * products) >> (LIMB_BITS * 3);
    let error: Integer = value(&work[1], 0) - &exact;
    assert!(error.abs() < 16 * products);
    rescale(Portable, &mut work, 0xff);
    assert_eq!(settle(Portable, &mut work), 0);
    let error: Integer = value(&work[1], 0) - (exact >> RESCALE_BITS);
    assert!(error.abs() < 16 * products);
}
