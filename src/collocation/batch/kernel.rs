// Included by the modules `avx512`, `avx2` and `plain` of `batch.rs`: one text, three sets of
// functions with the same names and the same results, see `src/wide/mod.rs`.

featured! {
#[inline]
fn load(from: &Eight) -> __m512d {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_load_pd(from.0.as_ptr()) }
}
}

featured! {
#[inline]
fn keep(to: &mut Eight, value: __m512d) {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_store_pd(to.0.as_mut_ptr(), value) }
}
}

featured! {
#[inline]
fn load_whole(from: &Whole) -> __m512i {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_load_si512(from.0.as_ptr().cast()) }
}
}

featured! {
#[inline]
fn keep_whole(to: &mut Whole, value: __m512i) {
    // SAFETY: 64 bytes on a multiple of 64.
    unsafe { _mm512_store_si512(to.0.as_mut_ptr().cast(), value) }
}
}

featured! {
/// Bring limbs back to 52 bits; the highest one keeps the sign.
#[inline]
fn carry<const R: usize>(x: &mut [__m512i; R]) {
    let mask = _mm512_set1_epi64(MASK as i64);
    for limb in 0..R - 1 {
        x[limb + 1] = _mm512_add_epi64(x[limb + 1], _mm512_srai_epi64::<52>(x[limb]));
        x[limb] = _mm512_and_si512(x[limb], mask);
    }
}
}

featured! {
/// `x / 2^by` rounded down, for a number after [`carry`] and `by >= 0`.
#[inline]
fn lower<const R: usize>(mut x: [__m512i; R], by: __m512i) -> [__m512i; R] {
    let mask = _mm512_set1_epi64(MASK as i64);
    let sign = _mm512_srai_epi64::<63>(x[R - 1]);
    let fill = _mm512_and_si512(sign, mask);
    x[R - 1] = _mm512_and_si512(x[R - 1], mask);
    let by = _mm512_min_epi64(by, _mm512_set1_epi64((LIMB * R) as i64 + 51));
    // The quotient by 52 of numbers below 1024.
    let limbs = _mm512_srli_epi64::<16>(_mm512_mullo_epi64(by, _mm512_set1_epi64(1261)));
    let rest = _mm512_sub_epi64(by, _mm512_mullo_epi64(limbs, _mm512_set1_epi64(52)));
    let mut step = 1;
    while step <= R {
        let moved = _mm512_test_epi64_mask(limbs, _mm512_set1_epi64(step as i64));
        for limb in 0..R {
            let from = if limb + step < R {
                x[limb + step]
            } else {
                fill
            };
            x[limb] = _mm512_mask_mov_epi64(x[limb], moved, from);
        }
        step *= 2;
    }
    let up = _mm512_sub_epi64(_mm512_set1_epi64(52), rest);
    for limb in 0..R {
        let above = if limb + 1 < R { x[limb + 1] } else { fill };
        let low = _mm512_srlv_epi64(x[limb], rest);
        x[limb] = _mm512_and_si512(_mm512_or_si512(low, _mm512_sllv_epi64(above, up)), mask);
    }
    x[R - 1] = _mm512_or_si512(x[R - 1], _mm512_andnot_si512(mask, sign));
    x
}
}

featured! {
/// Exponent `e` with `|x| < 2^e`, or [`NOTHING`].
#[inline]
fn exponents(x: __m512d) -> [i32; LANES] {
    let mut all = Eight::default();
    keep(&mut all, _mm512_getexp_pd(x));
    all.0
        .map(|e| if e.is_finite() { e as i32 + 1 } else { NOTHING })
}
}

featured! {
/// As [`factorise`], with numbers of twice the digits.
pub(super) fn factorise_double(equations: &Equations<'_>) -> Option<Factors> {
    let (n, m) = (equations.grid.len(), equations.block.components.len());
    let size = (n - 1) * m;
    let derivative = &equations.grid.derivative;
    let scales = equations.scales()?;
    let mut matrix = vec![Pair::default(); size * size];
    for i in 1..n {
        for c in 0..m {
            let row = (i - 1) * m + c;
            for j in 1..n {
                let value = pair(derivative, i * n + j, scales[row]);
                matrix[row * size + (j - 1) * m + c] = value.map(|x| Eight([x; LANES]));
            }
        }
        for &(c, column, entry) in &equations.block.inside {
            let row = (i - 1) * m + c;
            let place = &mut matrix[row * size + (i - 1) * m + column];
            for lane in 0..LANES {
                let real = &equations.samples[i - 1].real;
                let entry = pair(real, equations.index(entry, lane), scales[row]);
                let (sum, rest) = two_sum(place[0].0[lane], -entry[0]);
                place[0].0[lane] = sum;
                place[1].0[lane] += rest - entry[1];
            }
        }
    }
    let mut factors = Factors {
        size,
        matrix: vec![],
        inverse: vec![],
        order: (0..size).collect(),
        scales,
        double: None,
    };
    reduce_double(&mut factors, matrix).then_some(factors)
}
}

featured! {
/// `None` for a vanishing pivot.
pub(super) fn factorise(equations: &Equations<'_>) -> Option<Factors> {
    let (n, m) = (equations.grid.len(), equations.block.components.len());
    let size = (n - 1) * m;
    let derivative = &equations.grid.derivative;
    let scales = equations.scales()?;
    let mut matrix = vec![Eight::default(); size * size];
    for i in 1..n {
        for c in 0..m {
            let row = (i - 1) * m + c;
            for j in 1..n {
                let value = derivative.binary64(i * n + j, scales[row]);
                matrix[row * size + (j - 1) * m + c] = Eight([value; LANES]);
            }
        }
        for &(c, column, entry) in &equations.block.inside {
            let row = (i - 1) * m + c;
            let place = &mut matrix[row * size + (i - 1) * m + column];
            for (lane, value) in place.0.iter_mut().enumerate() {
                let real = &equations.samples[i - 1].real;
                *value -= real.binary64(equations.index(entry, lane), scales[row]);
            }
        }
    }
    let mut factors = Factors {
        size,
        matrix,
        inverse: vec![Eight::default(); size],
        order: (0..size).collect(),
        scales,
        double: None,
    };
    reduce(&mut factors).then_some(factors)
}
}

featured! {
pub(super) fn correct<const L: usize, const R: usize>(
    equations: &Equations<'_>,
    derivative: &Derivative,
    right: &[Vector],
    factors: Factors,
) -> Option<Solved> {
    let (n, m) = (derivative.nodes, equations.block.components.len());
    let (size, bits) = (factors.size, equations.bits as i32);
    let inside = &equations.block.inside;
    let part = |lane: usize, part: usize| {
        let right: &Vector = &right[lane];
        if part == 0 {
            &right.real
        } else {
            &right.imaginary
        }
    };
    // Real right-hand sides have real solutions.
    let zero = (0..LANES).all(|lane| (0..size).all(|row| part(lane, 1).is_zero(row)));
    let parts = if zero { 1 } else { 2 };
    // Exponent of the scaled right-hand side.
    let mut whole = [NOTHING; LANES];
    for (lane, whole) in whole.iter_mut().enumerate() {
        for row in 0..size {
            for p in 0..parts {
                let exponent = part(lane, p).exponent(row);
                *whole = (*whole).max(exponent.saturating_sub(factors.scales[row]));
            }
        }
    }
    let zeros = whole.map(|w| w <= NOTHING / 2);
    let whole = whole.map(|w| if w <= NOTHING / 2 { 0 } else { w });
    let mut b = vec![Eight::default(); size * parts];
    // What the numbers of `b` miss, for factors with more digits.
    let double = factors.double.is_some();
    let mut b_rest = vec![Eight::default(); if double { size * parts } else { 0 }];
    for row in 0..size {
        for p in 0..parts {
            for lane in 0..LANES {
                let shift = factors.scales[row] + whole[lane];
                if double {
                    let [value, rest] = pair(part(lane, p), row, shift);
                    b[row * parts + p].0[lane] = value;
                    b_rest[row * parts + p].0[lane] = rest;
                } else {
                    b[row * parts + p].0[lane] = part(lane, p).binary64(row, shift);
                }
            }
        }
    }
    let mut x = factors.ordered(&b, parts);
    solve(&factors, &mut x, &mut factors.ordered(&b_rest, parts), parts);
    // Units of the functions from the first solution: `|y| < 2^(unit - 1)`.
    let mut units = vec![[NOTHING; LANES]; m];
    for (c, units) in units.iter_mut().enumerate() {
        let mut largest = _mm512_setzero_pd();
        for row in (c..size).step_by(m) {
            for p in 0..parts {
                let size = _mm512_abs_pd(load(&x[row * parts + p]));
                largest = _mm512_max_pd(largest, size);
            }
        }
        *units = exponents(largest);
    }
    for lane in 0..LANES {
        let largest = units.iter().map(|unit| unit[lane]).max()?;
        let largest = if largest == NOTHING { 0 } else { largest };
        // Functions far below the others are as good as those.
        for unit in &mut units {
            unit[lane] = unit[lane].max(largest - 64) + 1 + whole[lane];
        }
    }
    // Unit of every row, and its equations in fixed point.
    let mut tops = vec![[NOTHING; LANES]; size];
    for (row, tops) in tops.iter_mut().enumerate() {
        for (lane, top) in tops.iter_mut().enumerate() {
            *top = derivative.tops[row / m + 1] + units[row % m][lane];
            for p in 0..parts {
                *top = (*top).max(part(lane, p).exponent(row));
            }
        }
    }
    for i in 1..n {
        for &(c, column, entry) in inside {
            let tops = &mut tops[(i - 1) * m + c];
            for (lane, top) in tops.iter_mut().enumerate() {
                let exponent = equations.samples[i - 1].real.exponent(equations.index(entry, lane));
                *top = (*top).max(exponent + units[column][lane]);
            }
        }
    }
    let count = inside.len();
    let long = (LIMB * L) as i32;
    let mut numbers = vec![Whole::default(); (n - 1) * count * L];
    let mut sums = vec![Whole::default(); size * R];
    for i in 1..n {
        for (e, &(c, column, entry)) in inside.iter().enumerate() {
            let row = (i - 1) * m + c;
            let numbers = &mut numbers[((i - 1) * count + e) * L..][..L];
            for lane in 0..LANES {
                let place = long - ROOM + units[column][lane] - tops[row][lane];
                let out = |limb: usize, part| numbers[limb].0[lane] = part;
                let index = equations.index(entry, lane);
                fixed(&equations.samples[i - 1].real, index, place, out, L);
                numbers[L - 1].0[lane] ^= 1 << (LIMB - 1);
                for (limb, number) in numbers.iter().enumerate() {
                    sums[row * R + limb].0[lane] += number.0[lane];
                }
            }
        }
    }
    // Times half a unit of the corrections.
    for row in 0..size {
        for lane in 0..LANES {
            let mut above = 0;
            for limb in 0..R {
                let sum = &mut sums[row * R + limb].0[lane];
                let own = *sum;
                *sum = ((own & 1) << (LIMB - 1)) + above;
                above = own >> 1;
            }
        }
    }
    // The residual in units of 2^-place.
    let places = tops
        .iter()
        .map(|tops| tops.map(|top| long - ROOM + SHORT - top))
        .collect::<Vec<_>>();
    let mut residual = vec![Whole::default(); size * parts * R];
    let mut scales = vec![Eight::default(); size];
    for row in 0..size {
        for lane in 0..LANES {
            let place = places[row][lane];
            scales[row].0[lane] = f64::from(-place - factors.scales[row] - whole[lane]);
            for p in 0..parts {
                let residual = &mut residual[(row * parts + p) * R..][..R];
                let out = |limb: usize, part| residual[limb].0[lane] = part;
                fixed(part(lane, p), row, place, out, R);
                let top = &mut residual[R - 1].0[lane];
                *top = ((*top << (64 - LIMB)) as i64 >> (64 - LIMB)) as u64;
            }
        }
    }
    // The solution in units of 2^(unit - 52 L).
    let mut values = vec![Whole::default(); size * parts * R];
    // Corrections plus half of their range, `[(function * parts + part) * n + node]`.
    let mut delta = vec![Whole::default(); m * parts * n];
    let half = _mm512_set1_epi64(1 << (LIMB - 1));
    let one = _mm512_set1_epi64(1);
    let mut previous = [i32::MAX; LANES];
    let mut done = zeros;
    for corrections in 1..=MAX_CORRECTIONS {
        // Largest correction in units of its function.
        let mut largest = _mm512_setzero_pd();
        let mut wrong = _mm512_setzero_pd();
        for (c, units) in units.iter().enumerate() {
            let shift = Eight(array(|l| f64::from(whole[l] - units[l])));
            let shift = load(&shift);
            for row in (c..size).step_by(m) {
                for x in &mut x[row * parts..(row + 1) * parts] {
                    let value = _mm512_scalef_pd(load(x), shift);
                    keep(x, value);
                    largest = _mm512_max_pd(largest, _mm512_abs_pd(value));
                    // Zero, unless a number is not finite.
                    wrong = _mm512_fmadd_pd(value, _mm512_setzero_pd(), wrong);
                }
            }
        }
        if _mm512_cmp_pd_mask::<_CMP_EQ_OQ>(wrong, _mm512_setzero_pd()) != 0xff {
            return None;
        }
        let gains = exponents(largest);
        for lane in 0..LANES {
            let slow = previous[lane] != i32::MAX && previous[lane] - gains[lane] < LEAST_GAIN;
            if gains[lane] > -1 || slow && !done[lane] {
                return None;
            }
            done[lane] |= gains[lane] < -bits;
        }
        previous = gains;
        let up = Eight(gains.map(|gain| f64::from(SHORT - gain)));
        let up = load(&up);
        let down = Whole(gains.map(|gain| i64::from(-gain) as u64));
        let down = load_whole(&down);
        // y += delta
        let place = _mm512_add_epi64(down, _mm512_set1_epi64(i64::from(SHORT)));
        for row in 0..size {
            for p in 0..parts {
                let value = _mm512_scalef_pd(load(&x[row * parts + p]), up);
                let value = _mm512_cvtpd_epi64(value);
                let to = &mut delta[(row % m * parts + p) * n + row / m + 1];
                keep_whole(to, _mm512_add_epi64(value, half));
                let mut change = [_mm512_setzero_si512(); R];
                change[R - 1] = value;
                let change = lower(change, place);
                let values = &mut values[(row * parts + p) * R..][..R];
                let mut sum: [__m512i; R] = array(|limb| {
                    _mm512_add_epi64(load_whole(&values[limb]), change[limb])
                });
                carry(&mut sum);
                for (to, from) in values.iter_mut().zip(sum) {
                    keep_whole(to, from);
                }
            }
        }
        if done == [true; LANES] {
            let mut result = right
                .iter()
                .map(|vector| Vector::new(vector.real.words(), size))
                .collect::<Vec<_>>();
            let mut limbs = [0; R];
            for (lane, vector) in result.iter_mut().enumerate() {
                for row in 0..size {
                    let place = long - units[row % m][lane];
                    let into = [&mut vector.real, &mut vector.imaginary];
                    for (p, into) in into.into_iter().enumerate().take(parts) {
                        let values = &values[(row * parts + p) * R..][..R];
                        limbs
                            .iter_mut()
                            .zip(values)
                            .for_each(|(l, v)| *l = v.0[lane]);
                        store(&limbs, place, into, row);
                    }
                }
            }
            return Some(Solved {
                factors,
                values: result,
                corrections,
            });
        }
        // residual -= M delta
        for i in 1..n {
            let mut first = 0;
            for c in 0..m {
                let row = (i - 1) * m + c;
                let last = first + inside[first..].partition_point(|entry| entry.0 == c);
                let shift = Whole(array(|lane| {
                    let top = derivative.tops[i] + units[c][lane];
                    i64::from(tops[row][lane] - top) as u64
                }));
                let shift = _mm512_add_epi64(load_whole(&shift), down);
                for p in 0..parts {
                    // Products with the low and with the high bits of the results.
                    let mut low = [_mm512_setzero_si512(); L];
                    let mut high = [_mm512_setzero_si512(); L];
                    let mut total = _mm512_setzero_si512();
                    let deltas = &delta[(c * parts + p) * n..][1..n];
                    let entries = &derivative.numbers[(i * n + 1) * L..][..(n - 1) * L];
                    for (delta, entry) in deltas.iter().zip(entries.as_chunks::<L>().0) {
                        let delta = load_whole(delta);
                        total = _mm512_add_epi64(total, delta);
                        for limb in 0..L {
                            let factor = _mm512_set1_epi64(entry[limb] as i64);
                            low[limb] = _mm512_madd52lo_epu64(low[limb], delta, factor);
                            high[limb] = _mm512_madd52hi_epu64(high[limb], delta, factor);
                        }
                    }
                    let mut sum = [_mm512_setzero_si512(); R];
                    for limb in 0..R {
                        let own = derivative.sums[i * R + limb];
                        sum[limb] = _mm512_set1_epi64((own as i64).wrapping_neg());
                    }
                    let total =
                        _mm512_sub_epi64(total, _mm512_set1_epi64((n as i64 - 1) << 51));
                    finish::<L, R>(&mut sum, &low, &high, total, one);
                    let first_sum = lower(sum, shift);

                    let mut low = [_mm512_setzero_si512(); L];
                    let mut high = [_mm512_setzero_si512(); L];
                    let mut total = _mm512_setzero_si512();
                    for (e, &(_, column, _)) in (first..last).zip(&inside[first..last]) {
                        let entry = &numbers[((i - 1) * count + e) * L..][..L];
                        let delta = load_whole(&delta[(column * parts + p) * n + i]);
                        total = _mm512_add_epi64(total, delta);
                        for limb in 0..L {
                            let factor = load_whole(&entry[limb]);
                            low[limb] = _mm512_madd52lo_epu64(low[limb], delta, factor);
                            high[limb] = _mm512_madd52hi_epu64(high[limb], delta, factor);
                        }
                    }
                    let mut sum: [__m512i; R] = array(|limb| {
                        let own = load_whole(&sums[row * R + limb]);
                        _mm512_sub_epi64(_mm512_setzero_si512(), own)
                    });
                    let half = _mm512_set1_epi64(((last - first) as i64) << 51);
                    let total = _mm512_sub_epi64(total, half);
                    finish::<L, R>(&mut sum, &low, &high, total, one);
                    let second_sum = lower(sum, down);

                    let own = &mut residual[(row * parts + p) * R..][..R];
                    let mut sum: [__m512i; R] = array(|limb| {
                        let change = _mm512_sub_epi64(second_sum[limb], first_sum[limb]);
                        _mm512_add_epi64(load_whole(&own[limb]), change)
                    });
                    carry(&mut sum);
                    let scale = load(&scales[row]);
                    let unit = _mm512_set1_pd((1_u64 << LIMB) as f64);
                    let mut value = _mm512_cvtepi64_pd(sum[R - 1]);
                    if double {
                        let mut rest = _mm512_setzero_pd();
                        for limb in (0..R - 1).rev() {
                            let next = _mm512_cvtepi64_pd(sum[limb]);
                            let sum = tidy([_mm512_mul_pd(value, unit), next]);
                            value = sum[0];
                            rest = _mm512_fmadd_pd(rest, unit, sum[1]);
                        }
                        let to = &mut b_rest[row * parts + p];
                        keep(to, _mm512_scalef_pd(rest, scale));
                    } else {
                        for limb in (0..R - 1).rev() {
                            let next = _mm512_cvtepi64_pd(sum[limb]);
                            value = _mm512_fmadd_pd(value, unit, next);
                        }
                    }
                    keep(&mut b[row * parts + p], _mm512_scalef_pd(value, scale));
                    for (to, from) in own.iter_mut().zip(sum) {
                        keep_whole(to, from);
                    }
                }
                first = last;
            }
        }
        x = factors.ordered(&b, parts);
        solve(&factors, &mut x, &mut factors.ordered(&b_rest, parts), parts);
    }
    None
}
}

featured! {
/// The sum of the products of shifted numbers without the shifts. `sum` has already the
/// part for the shift of the corrections; `total` is the sum of the corrections.
#[inline]
fn finish<const L: usize, const R: usize>(
    sum: &mut [__m512i; R],
    low: &[__m512i; L],
    high: &[__m512i; L],
    total: __m512i,
    one: __m512i,
) {
    for limb in 0..L {
        sum[limb] = _mm512_add_epi64(sum[limb], low[limb]);
        sum[limb + 1] = _mm512_add_epi64(sum[limb + 1], high[limb]);
    }
    let odd = _mm512_slli_epi64::<51>(_mm512_and_si512(total, one));
    sum[L - 1] = _mm512_sub_epi64(sum[L - 1], odd);
    sum[L] = _mm512_sub_epi64(sum[L], _mm512_srai_epi64::<1>(total));
    carry(sum);
}
}

featured! {
/// Factorise in place with the same row exchanges in all lanes.
fn reduce(factors: &mut Factors) -> bool {
    let n = factors.size;
    let a = &mut factors.matrix;
    let mut packed = vec![Eight::default(); PANEL * LANES];
    for first in (0..n).step_by(PANEL) {
        let last = (first + PANEL).min(n);
        for c in first..last {
            let mut pivot = (c, 0.0);
            for i in c..n {
                let size = _mm512_reduce_min_pd(_mm512_abs_pd(load(&a[i * n + c])));
                if size > pivot.1 {
                    pivot = (i, size);
                }
            }
            if pivot.1 == 0.0 {
                return false;
            }
            if pivot.0 != c {
                factors.order.swap(c, pivot.0);
                let (above, below) = a.split_at_mut(pivot.0 * n);
                above[c * n..(c + 1) * n].swap_with_slice(&mut below[..n]);
            }
            let inverse = _mm512_div_pd(_mm512_set1_pd(1.0), load(&a[c * n + c]));
            keep(&mut factors.inverse[c], inverse);
            if !factors.inverse[c].0.iter().all(|x| x.is_finite()) {
                return false;
            }
            let (above, below) = a.split_at_mut((c + 1) * n);
            let pivot = &above[c * n..][c + 1..last];
            for row in below.chunks_exact_mut(n) {
                let factor = _mm512_mul_pd(load(&row[c]), inverse);
                keep(&mut row[c], factor);
                for (x, u) in row[c + 1..last].iter_mut().zip(pivot) {
                    keep(x, _mm512_fnmadd_pd(factor, load(u), load(x)));
                }
            }
        }
        // The rows of the panel, and then all below, eight columns at a time.
        for start in (last..n).step_by(LANES) {
            let end = (start + LANES).min(n);
            for i in first + 1..last {
                let (above, below) = a.split_at_mut(i * n);
                for k in first..i {
                    let factor = load(&below[k]);
                    let pivot = &above[k * n..][start..end];
                    for (x, u) in below[start..end].iter_mut().zip(pivot) {
                        keep(x, _mm512_fnmadd_pd(factor, load(u), load(x)));
                    }
                }
            }
            for (k, packed) in packed
                .chunks_exact_mut(LANES)
                .enumerate()
                .take(last - first)
            {
                packed[..end - start]
                    .copy_from_slice(&a[(first + k) * n + start..(first + k) * n + end]);
            }
            for row in a[last * n..].chunks_exact_mut(n) {
                let (factors, rest) = row.split_at_mut(last);
                let rest = &mut rest[start - last..end - last];
                let mut x = [_mm512_setzero_pd(); LANES];
                x.iter_mut().zip(&*rest).for_each(|(x, r)| *x = load(r));
                let packed = packed.as_chunks::<LANES>().0;
                for (factor, pivot) in factors[first..].iter().zip(packed) {
                    let factor = load(factor);
                    for column in 0..LANES {
                        x[column] = _mm512_fnmadd_pd(factor, load(&pivot[column]), x[column]);
                    }
                }
                rest.iter_mut().zip(x).for_each(|(r, x)| keep(r, x));
            }
        }
    }
    true
}
}

featured! {
/// `x` has the order of the factors.
fn substitute(factors: &Factors, x: &mut [Eight], count: usize) {
    let n = factors.size;
    for i in 0..n {
        let (done, rest) = x.split_at_mut(i * count);
        take_products(&factors.matrix[i * n..][..i], done, &mut rest[..count], count);
    }
    for i in (0..n).rev() {
        let (rest, done) = x.split_at_mut((i + 1) * count);
        let row = &mut rest[i * count..];
        take_products(&factors.matrix[i * n..][i + 1..n], done, row, count);
        let inverse = load(&factors.inverse[i]);
        for x in row {
            keep(x, _mm512_mul_pd(load(x), inverse));
        }
    }
}
}

featured! {
/// `row[k] -= sum_j factors[j] others[j * count + k]`.
#[inline]
fn take_products(factors: &[Eight], others: &[Eight], row: &mut [Eight], count: usize) {
    if count <= 2 {
        // Four sums that do not wait for each other.
        for (k, x) in row.iter_mut().enumerate() {
            let mut sums = [_mm512_setzero_pd(); 4];
            let (fours, rest) = factors.as_chunks::<4>();
            let used = fours.len() * 4;
            for (fours, others) in fours.iter().zip(others.chunks_exact(4 * count)) {
                for (s, sum) in sums.iter_mut().enumerate() {
                    *sum = _mm512_fmadd_pd(load(&fours[s]), load(&others[s * count + k]), *sum);
                }
            }
            let mut value = load(x);
            for (factor, others) in rest.iter().zip(others[used * count..].chunks_exact(count)) {
                value = _mm512_fnmadd_pd(load(factor), load(&others[k]), value);
            }
            let sum = _mm512_add_pd(
                _mm512_add_pd(sums[0], sums[1]),
                _mm512_add_pd(sums[2], sums[3]),
            );
            keep(x, _mm512_sub_pd(value, sum));
        }
        return;
    }
    let (eights, rest) = row.as_chunks_mut::<LANES>();
    let done = eights.len() * LANES;
    for (start, eight) in (0..).step_by(LANES).zip(eights) {
        let mut sums = [_mm512_setzero_pd(); LANES];
        sums.iter_mut().zip(&*eight).for_each(|(s, x)| *s = load(x));
        for (factor, others) in factors.iter().zip(others.chunks_exact(count)) {
            let factor = load(factor);
            let others = &others[start..start + LANES];
            for k in 0..LANES {
                sums[k] = _mm512_fnmadd_pd(factor, load(&others[k]), sums[k]);
            }
        }
        eight.iter_mut().zip(sums).for_each(|(x, s)| keep(x, s));
    }
    for (k, x) in (done..).zip(rest) {
        let mut value = load(x);
        for (factor, others) in factors.iter().zip(others.chunks_exact(count)) {
            value = _mm512_fnmadd_pd(load(factor), load(&others[k]), value);
        }
        keep(x, value);
    }
}
}

featured! {
/// The same value with a second part below the last place of the first.
#[inline]
fn tidy([a, b]: [__m512d; 2]) -> [__m512d; 2] {
    let sum = _mm512_add_pd(a, b);
    let other = _mm512_sub_pd(sum, a);
    let rest = _mm512_sub_pd(a, _mm512_sub_pd(sum, other));
    [sum, _mm512_add_pd(rest, _mm512_sub_pd(b, other))]
}
}

featured! {
#[inline]
fn load_pair(from: &Pair) -> [__m512d; 2] {
    [load(&from[0]), load(&from[1])]
}
}

featured! {
#[inline]
fn keep_pair(to: &mut Pair, value: [__m512d; 2]) {
    let value = tidy(value);
    keep(&mut to[0], value[0]);
    keep(&mut to[1], value[1]);
}
}

featured! {
/// `a b` with the digits of two numbers.
#[inline]
fn times(a: [__m512d; 2], b: [__m512d; 2]) -> [__m512d; 2] {
    let product = _mm512_mul_pd(a[0], b[0]);
    let rest = _mm512_fmsub_pd(a[0], b[0], product);
    let rest = _mm512_fmadd_pd(a[1], b[0], rest);
    [product, _mm512_fmadd_pd(a[0], b[1], rest)]
}
}

featured! {
/// `x - a b`; the second part of the result gathers the roundings.
#[inline]
fn less(x: [__m512d; 2], a: [__m512d; 2], b: [__m512d; 2]) -> [__m512d; 2] {
    let [product, rest] = times(a, b);
    let difference = _mm512_sub_pd(x[0], product);
    let other = _mm512_sub_pd(difference, x[0]);
    let missed = _mm512_sub_pd(x[0], _mm512_sub_pd(difference, other));
    let missed = _mm512_sub_pd(missed, _mm512_add_pd(product, other));
    [difference, _mm512_add_pd(x[1], _mm512_sub_pd(missed, rest))]
}
}

featured! {
/// Solve in place for rows in the order of the factors. `rest` is what the numbers of `x`
/// miss, or empty.
pub(super) fn solve(factors: &Factors, x: &mut [Eight], rest: &mut Vec<Eight>, count: usize) {
    match &factors.double {
        Some(double) => {
            rest.resize(x.len(), Eight::default());
            substitute_double(double, x, rest, count);
        }
        None => substitute(factors, x, count),
    }
}
}

featured! {
/// As [`reduce`], with numbers of twice the digits.
fn reduce_double(factors: &mut Factors, mut a: Vec<Pair>) -> bool {
    const COLUMNS: usize = 4;
    let n = factors.size;
    let mut inverses = vec![Pair::default(); n];
    let mut packed = [[Pair::default(); COLUMNS]; PANEL];
    for first in (0..n).step_by(PANEL) {
        let last = (first + PANEL).min(n);
        for c in first..last {
            let mut pivot = (c, 0.0);
            for i in c..n {
                let size = _mm512_reduce_min_pd(_mm512_abs_pd(load(&a[i * n + c][0])));
                if size > pivot.1 {
                    pivot = (i, size);
                }
            }
            if pivot.1 == 0.0 {
                return false;
            }
            if pivot.0 != c {
                factors.order.swap(c, pivot.0);
                let (above, below) = a.split_at_mut(pivot.0 * n);
                above[c * n..(c + 1) * n].swap_with_slice(&mut below[..n]);
            }
            let own = load_pair(&a[c * n + c]);
            let one = _mm512_set1_pd(1.0);
            let inverse = _mm512_div_pd(one, own[0]);
            let missing = _mm512_fnmadd_pd(inverse, own[0], one);
            let missing = _mm512_fnmadd_pd(inverse, own[1], missing);
            let inverse = tidy([inverse, _mm512_mul_pd(missing, inverse)]);
            keep_pair(&mut inverses[c], inverse);
            if !inverses[c]
                .iter()
                .all(|x| x.0.iter().all(|x| x.is_finite()))
            {
                return false;
            }
            let (above, below) = a.split_at_mut((c + 1) * n);
            let pivot = &above[c * n..][c + 1..last];
            for row in below.chunks_exact_mut(n) {
                let factor = tidy(times(load_pair(&row[c]), inverse));
                keep_pair(&mut row[c], factor);
                for (x, u) in row[c + 1..last].iter_mut().zip(pivot) {
                    keep_pair(x, less(load_pair(x), factor, load_pair(u)));
                }
            }
        }
        for start in (last..n).step_by(COLUMNS) {
            let end = (start + COLUMNS).min(n);
            for i in first + 1..last {
                let (above, below) = a.split_at_mut(i * n);
                for k in first..i {
                    let factor = load_pair(&below[k]);
                    let pivot = &above[k * n..][start..end];
                    for (x, u) in below[start..end].iter_mut().zip(pivot) {
                        keep_pair(x, less(load_pair(x), factor, load_pair(u)));
                    }
                }
            }
            for (k, packed) in packed.iter_mut().enumerate().take(last - first) {
                let row = (first + k) * n;
                packed[..end - start].copy_from_slice(&a[row + start..row + end]);
            }
            for row in a[last * n..].chunks_exact_mut(n) {
                let (row, rest) = row.split_at_mut(last);
                let rest = &mut rest[start - last..end - last];
                let mut x = [[_mm512_setzero_pd(); 2]; COLUMNS];
                x.iter_mut()
                    .zip(&*rest)
                    .for_each(|(x, r)| *x = load_pair(r));
                for (factor, pivot) in row[first..].iter().zip(&packed) {
                    let factor = load_pair(factor);
                    for column in 0..COLUMNS {
                        x[column] = less(x[column], factor, load_pair(&pivot[column]));
                    }
                }
                rest.iter_mut().zip(x).for_each(|(r, x)| keep_pair(r, x));
            }
        }
    }
    factors.double = Some(Double {
        matrix: a,
        inverse: inverses,
    });
    true
}
}

featured! {
/// `x + rest` has the order of the factors.
fn substitute_double(double: &Double, x: &mut [Eight], rest: &mut [Eight], count: usize) {
    let n = double.inverse.len();
    let sum =
        |i: usize, k: usize, from: std::ops::Range<usize>, x: &[Eight], rest: &[Eight]| {
            let at = |j: usize| [load(&x[j * count + k]), load(&rest[j * count + k])];
            let mut value = at(i);
            for (j, factor) in from.clone().zip(&double.matrix[i * n..][from]) {
                value = less(value, load_pair(factor), at(j));
            }
            tidy(value)
        };
    for i in 0..n {
        for k in 0..count {
            let value = sum(i, k, 0..i, x, rest);
            keep(&mut x[i * count + k], value[0]);
            keep(&mut rest[i * count + k], value[1]);
        }
    }
    for i in (0..n).rev() {
        let inverse = load_pair(&double.inverse[i]);
        for k in 0..count {
            let value = tidy(times(sum(i, k, i + 1..n, x, rest), inverse));
            keep(&mut x[i * count + k], value[0]);
            keep(&mut rest[i * count + k], value[1]);
        }
    }
}
}
