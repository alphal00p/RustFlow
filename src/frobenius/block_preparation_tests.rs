//! Frobenius bases of block-normalized systems are fundamental solutions of
//! the source system: they satisfy `Y' = A Y` at sample points, are
//! nonsingular, and span the same space as the bases of whole-matrix
//! normalizations (`Y_block = Y_whole M` for a constant `M`).
use super::*;
use crate::normalize::{OFF_DIAGONAL, OffDiagonal, WHOLE_MATRIX};

/// Run `f` with the normalization of this thread set to the whole-matrix
/// balances (`whole`) or to block normalization with `policy`.
pub(crate) fn with_normalization<R>(whole: bool, policy: OffDiagonal, f: impl FnOnce() -> R) -> R {
    let previous = (
        WHOLE_MATRIX.with(|cell| cell.replace(whole)),
        OFF_DIAGONAL.with(|cell| cell.replace(policy)),
    );
    let result = f();
    WHOLE_MATRIX.with(|cell| cell.set(previous.0));
    OFF_DIAGONAL.with(|cell| cell.set(previous.1));
    result
}

/// The fundamental matrix `Y(z)` of `basis` and its derivative `Y'(z)`,
/// from the columns' power and logarithm terms.
pub(crate) fn values_and_derivatives(
    basis: &FrobeniusBasis,
    z: &C,
    values: &ahash::HashMap<Atom, C>,
) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)> {
    let p = basis.precision;
    let log = evaluate::logarithm(p, z, 0)?;
    let n = basis.columns.len();
    let (mut y, mut dy) = (vec![vec![p.zero(); n]; n], vec![vec![p.zero(); n]; n]);
    for (j, column) in basis.columns.iter().enumerate() {
        let exponent = p.eval(&column.exponent, values)?;
        // d/dz z^(mu+k) log^l z = (mu+k) z^(mu+k-1) log^l z + l z^(mu+k-1) log^(l-1) z.
        let derivative = FrobeniusColumn {
            exponent: (&column.exponent - Atom::num(1)).together().cancel(),
            coefficients: column
                .coefficients
                .iter()
                .enumerate()
                .map(|(k, logs)| {
                    let power = p.add(&exponent, &p.i(k as i64));
                    (0..logs.len())
                        .map(|l| {
                            (0..logs[l].len())
                                .map(|i| {
                                    let mut value = p.mul(&power, &logs[l][i]);
                                    if let Some(next) = logs.get(l + 1) {
                                        value = p.add(&value, &p.mul(&p.i(l as i64 + 1), &next[i]));
                                    }
                                    value
                                })
                                .collect()
                        })
                        .collect()
                })
                .collect(),
        };
        for (i, value) in evaluate::column_value(p, z, &log, values, column)?
            .into_iter()
            .enumerate()
        {
            y[i][j] = value;
        }
        for (i, value) in evaluate::column_value(p, z, &log, values, &derivative)?
            .into_iter()
            .enumerate()
        {
            dy[i][j] = value;
        }
    }
    Ok((y, dy))
}

/// The digits to which every column `y` of the basis solves `y' = A y` at
/// `z`: the largest `|y' - A y|` of the column relative to the largest of
/// its terms (`|y'_i|`, `|a_ik y_k|`). Relative to the column, not entry by
/// entry: a block-triangular system has solution components that vanish
/// identically, which the evaluation gives as rounding-sized values.
pub(crate) fn residual_digits(
    system: &DifferentialSystem,
    basis: &FrobeniusBasis,
    z: &C,
) -> Result<f64> {
    let p = basis.precision;
    let mut values = ahash::HashMap::default();
    let (y, dy) = values_and_derivatives(basis, z, &values)?;
    values.insert(Atom::var(system.variable), z.clone());
    let n = y.len();
    let a = system
        .matrix
        .iter()
        .map(|row| {
            row.iter()
                .map(|e| {
                    if e.is_zero() {
                        Ok(p.zero())
                    } else {
                        p.eval(e, &values)
                    }
                })
                .collect()
        })
        .collect::<Result<Vec<Vec<C>>>>()?;
    let mut worst = f64::INFINITY;
    for j in 0..n {
        let (mut error, mut scale) = (p.real(0), p.real(0));
        for i in 0..n {
            let mut sum = dy[i][j].clone();
            raise(&mut scale, p.norm(&dy[i][j]));
            for k in 0..n {
                let term = p.mul(&a[i][k], &y[k][j]);
                raise(&mut scale, p.norm(&term));
                sum = p.sub(&sum, &term);
            }
            raise(&mut error, p.norm(&sum));
        }
        if let Some(digits) = digits(p, &error, &scale) {
            worst = worst.min(digits);
        }
    }
    Ok(worst)
}

fn raise(max: &mut Float, value: Float) {
    if value > *max {
        *max = value;
    }
}

/// `-log10(error / scale)` computed at the working precision (the sizes
/// themselves can leave the range of `f64`), the full precision for an
/// exact zero, `None` for a zero scale.
fn digits(p: Precision, error: &Float, scale: &Float) -> Option<f64> {
    if *scale == p.real(0) {
        return None;
    }
    let full = f64::from(p.bits) * std::f64::consts::LOG10_2;
    if *error == p.real(0) {
        return Some(full);
    }
    let ratio = (error.clone() / scale.clone()).to_f64();
    Some(if ratio <= 0.0 {
        full
    } else {
        (-ratio.log10()).min(full)
    })
}

/// The smallest pivot of elimination with complete pivoting relative to
/// the largest entry of `y`: about the reciprocal condition number of `y`
/// with its columns scaled to the largest entry (zero for a singular `y`).
pub(crate) fn rank_gap(p: Precision, y: &[Vec<C>]) -> f64 {
    let n = y.len();
    // Scale every column to its largest entry: solutions of different
    // sizes are not dependent.
    let mut y = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let mut scale = p.real(0);
                    for r in 0..n {
                        raise(&mut scale, p.norm(&y[r][j]));
                    }
                    if scale == p.real(0) {
                        p.zero()
                    } else {
                        p.div(&y[i][j], &C::new(scale, p.real(0)))
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut smallest = f64::INFINITY;
    for c in 0..n {
        let (mut best, mut at) = (-1.0, (c, c));
        for r in c..n {
            for k in c..n {
                let size = p.norm(&y[r][k]).to_f64();
                if size > best {
                    best = size;
                    at = (r, k);
                }
            }
        }
        smallest = smallest.min(best);
        if best == 0.0 {
            return 0.0;
        }
        y.swap(c, at.0);
        for row in &mut y {
            row.swap(c, at.1);
        }
        for r in c + 1..n {
            let factor = p.div(&y[r][c], &y[c][c]);
            for k in c..n {
                let term = p.mul(&factor, &y[c][k]);
                y[r][k] = p.sub(&y[r][k], &term);
            }
        }
    }
    smallest
}

/// `M` with `Y_whole(z) M = Y_block(z)`, column by column.
fn connection(p: Precision, whole: &[Vec<C>], block: &[Vec<C>]) -> Result<Vec<Vec<C>>> {
    let n = whole.len();
    let mut m = vec![vec![p.zero(); n]; n];
    for j in 0..n {
        let column = solve(
            p,
            whole.to_vec(),
            block.iter().map(|row| row[j].clone()).collect(),
        )?;
        for i in 0..n {
            m[i][j] = column[i].clone();
        }
    }
    Ok(m)
}

/// The digits to which `Y_whole(z) M` equals `Y_block(z)`, column by
/// column: the largest error of a column relative to the largest of its
/// terms (a column of `Y_block` is a solution; the error of `M`'s column
/// solved at another point scales with that column).
pub(crate) fn agreement_digits(
    p: Precision,
    whole: &[Vec<C>],
    m: &[Vec<C>],
    block: &[Vec<C>],
) -> f64 {
    let n = whole.len();
    let mut worst = f64::INFINITY;
    for j in 0..n {
        let (mut error, mut scale) = (p.real(0), p.real(0));
        for i in 0..n {
            let mut sum = block[i][j].clone();
            raise(&mut scale, p.norm(&block[i][j]));
            for k in 0..n {
                let term = p.mul(&whole[i][k], &m[k][j]);
                raise(&mut scale, p.norm(&term));
                sum = p.sub(&sum, &term);
            }
            raise(&mut error, p.norm(&sum));
        }
        if let Some(digits) = digits(p, &error, &scale) {
            worst = worst.min(digits);
        }
    }
    worst
}

/// Compare the bases of the whole-matrix and block preparations of `system`
/// at `points`: residual digits of each, and the agreement of
/// `Y_whole M = Y_block` at every point for the `M` of the first.
pub(crate) fn compare(
    system: &DifferentialSystem,
    whole: &PreparedFrobenius,
    block: &PreparedFrobenius,
    p: Precision,
    order: usize,
    points: &[C],
) -> Result<Vec<(f64, f64, f64)>> {
    let values = ahash::HashMap::default();
    let context = RunContext::default();
    let (bw, bb) = (
        whole.evaluate(p, &values, order, &context)?,
        block.evaluate(p, &values, order, &context)?,
    );
    let mut m = None;
    let mut out = Vec::new();
    for z in points {
        let (yw, yb) = (bw.evaluate(z, &values)?, bb.evaluate(z, &values)?);
        let m = match &m {
            Some(m) => m,
            None => m.insert(connection(p, &yw, &yb)?),
        };
        out.push((
            residual_digits(system, &bw, z)?,
            residual_digits(system, &bb, z)?,
            agreement_digits(p, &yw, m, &yb),
        ));
    }
    Ok(out)
}

#[test]
fn block_and_whole_matrix_bases_span_the_same_solutions() -> Result<()> {
    let symbol = symbol!("frobenius_block::x");
    let mut s = crate::normalize::block_tests::Stream(7);
    let p = Precision::decimal(50)?;
    let points = [
        p.rational(&Rational::from((1, 10))),
        p.rational(&Rational::from((1, 13))),
    ];
    let mut compared = 0;
    for trial in 0..6 {
        let sizes = [[1, 2], [2, 1], [2, 2], [1, 1], [1, 2], [2, 2]][trial].to_vec();
        let (system, _) = crate::normalize::block_tests::block_system(
            &mut s,
            symbol,
            &sizes,
            &[true, true],
            trial % 2 == 1,
            [3, 5, 7][trial % 3],
        );
        for policy in [OffDiagonal::Sylvester, OffDiagonal::Shear] {
            let context = RunContext::default();
            let whole = with_normalization(true, policy, || system.prepare_frobenius(&context))?;
            let block = with_normalization(false, policy, || system.prepare_frobenius(&context))?;
            let values = ahash::HashMap::default();
            let pivots = [&whole, &block].map(|prepared| {
                let basis = prepared.evaluate(p, &values, 70, &context).unwrap();
                rank_gap(p, &basis.evaluate(&points[0], &values).unwrap())
            });
            if pivots[0] < 1e-30 {
                for (label, prepared) in [("whole", &whole), ("block", &block)] {
                    let basis = prepared.evaluate(p, &values, 70, &context)?;
                    eprintln!(
                        "trial {trial} {policy:?} {label}: exponents {:?}, normal {:?}, transformation {:?}",
                        basis
                            .columns
                            .iter()
                            .map(|c| c.exponent.to_string())
                            .collect::<Vec<_>>(),
                        prepared
                            .normal
                            .matrix
                            .iter()
                            .map(|r| r.iter().map(|e| e.to_string()).collect::<Vec<_>>())
                            .collect::<Vec<_>>(),
                        prepared
                            .transformation
                            .iter()
                            .map(|r| r.iter().map(|e| e.to_string()).collect::<Vec<_>>())
                            .collect::<Vec<_>>(),
                    );
                }
                eprintln!(
                    "source {:?}",
                    system
                        .matrix
                        .iter()
                        .map(|r| r.iter().map(|e| e.to_string()).collect::<Vec<_>>())
                        .collect::<Vec<_>>()
                );
            }
            for (index, (rw, rb, agree)) in compare(&system, &whole, &block, p, 70, &points)?
                .into_iter()
                .enumerate()
            {
                let label = format!("trial {trial} {policy:?} point {index}");
                eprintln!(
                    "{label}: residual digits {rw:.1} {rb:.1}, agreement {agree:.1}, pivots {pivots:?}"
                );
                assert!(rw > 35.0 && rb > 35.0, "{label}: residual digits {rw} {rb}");
                assert!(pivots[1] > 1e-30, "{label}: singular block basis");
                // M is solved from Y_whole at the first point: its
                // condition costs digits.
                let lost = -pivots[0].log10().min(0.0);
                assert!(
                    agree > 30.0 - lost,
                    "{label}: agreement digits {agree}, lost {lost:.1}"
                );
            }
            let (yb, _) = values_and_derivatives(
                &block.evaluate(p, &ahash::HashMap::default(), 70, &context)?,
                &points[0],
                &ahash::HashMap::default(),
            )?;
            assert!(rank_gap(p, &yb) > 1e-30, "trial {trial}: singular basis");
            compared += 1;
        }
    }
    assert_eq!(compared, 12);
    Ok(())
}

/// A cached reduction system: `RUSTFLOW_BLOCK_SOUNDNESS=<system-*.json>`
/// (`RUSTFLOW_BLOCK_SOUNDNESS_ENDS`, default `infinity,zero`; `..._DIGITS`,
/// `..._ORDER`, `..._POINTS` as `num/den` lists; `..._POLICY=sylvester` for
/// the unipotent off-diagonal gauges; `..._STRICT=1` evaluates as an
/// endpoint; `..._EXACT=1` checks `normal == source.change_basis(T)` and
/// that `normal` is Fuchsian, `..._NORMAL=1` the residual of the normal
/// system's own basis; `..._WHOLE=1` also prepares the whole-matrix
/// normalization at infinity and compares the bases). Prints residual
/// digits, the column-scaled rank gap and the agreement.
#[test]
#[ignore = "offline soundness check; set RUSTFLOW_BLOCK_SOUNDNESS"]
fn block_preparations_of_a_cached_system_are_fundamental_solutions() -> Result<()> {
    let Some(file) = std::env::var_os("RUSTFLOW_BLOCK_SOUNDNESS") else {
        return Ok(());
    };
    let file = std::path::PathBuf::from(file);
    let key = file
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.strip_prefix("system-"))
        .and_then(|n| n.strip_suffix(".json"))
        .unwrap()
        .to_owned();
    let system = super::prep_bench::load_cached_system(&file, &key).unwrap();
    let env = |name: &str, default: &str| std::env::var(name).unwrap_or_else(|_| default.into());
    let digits: u32 = env("RUSTFLOW_BLOCK_SOUNDNESS_DIGITS", "80")
        .parse()
        .unwrap();
    let order: usize = env("RUSTFLOW_BLOCK_SOUNDNESS_ORDER", "120")
        .parse()
        .unwrap();
    let p = Precision::decimal(digits)?;
    let points = env("RUSTFLOW_BLOCK_SOUNDNESS_POINTS", "1/100,1/137")
        .split(',')
        .map(|q| {
            let (n, d) = q.split_once('/').unwrap();
            p.rational(&Rational::from((
                n.parse::<i64>().unwrap(),
                d.parse::<i64>().unwrap(),
            )))
        })
        .collect::<Vec<_>>();
    let values = ahash::HashMap::default();
    let context = RunContext::default();
    if env("RUSTFLOW_BLOCK_SOUNDNESS_POLICY", "shear") == "sylvester" {
        OFF_DIAGONAL.with(|flag| flag.set(OffDiagonal::Sylvester));
    }
    for end in env("RUSTFLOW_BLOCK_SOUNDNESS_ENDS", "infinity,zero").split(',') {
        let source = if end == "infinity" {
            system.invert_variable(symbol!("symbolica_amflow::z"))
        } else {
            system.clone()
        };
        let started = std::time::Instant::now();
        let block = source.prepare_frobenius(&context)?;
        let prepared_in = started.elapsed().as_secs_f64();
        if std::env::var_os("RUSTFLOW_BLOCK_SOUNDNESS_EXACT").is_some() {
            let started = std::time::Instant::now();
            let changed = source.change_basis(&block.transformation)?;
            let fuchsian = crate::normalize::fractions(&block.normal)
                .unwrap()
                .iter()
                .flatten()
                .all(|f| crate::normalize::order_of(f) >= -1);
            println!(
                "{end}: normal == source.change_basis(T): {}, Fuchsian: {fuchsian} ({:.1} s)",
                changed.matrix == block.normal.matrix,
                started.elapsed().as_secs_f64()
            );
        }
        if std::env::var_os("RUSTFLOW_BLOCK_SOUNDNESS_NORMAL").is_some() {
            let normal = block.normal.prepare_frobenius(&context)?;
            let basis = normal.evaluate(p, &values, order, &context)?;
            for (index, z) in points.iter().enumerate() {
                println!(
                    "{end} point {index}: normal system's own basis residual {:.1} digits",
                    residual_digits(&block.normal, &basis, z)?
                );
            }
        }
        let started = std::time::Instant::now();
        let strict = std::env::var_os("RUSTFLOW_BLOCK_SOUNDNESS_STRICT").is_some();
        let basis = if strict {
            block.evaluate_endpoint(p, &values, order, &context)?
        } else {
            block.evaluate(p, &values, order, &context)?
        };
        let evaluated_in = started.elapsed().as_secs_f64();
        for (index, z) in points.iter().enumerate() {
            let (y, _) = values_and_derivatives(&basis, z, &values)?;
            println!(
                "{end} point {index}: block residual {:.1} digits, column-scaled rank gap {:.3e} \
                 (prepared {prepared_in:.1} s, evaluated {evaluated_in:.1} s{}, order {order}, {digits} digits)",
                residual_digits(&source, &basis, z)?,
                rank_gap(p, &y),
                if strict { " strict" } else { "" },
            );
        }
        if end == "infinity" && std::env::var_os("RUSTFLOW_BLOCK_SOUNDNESS_WHOLE").is_some() {
            let started = std::time::Instant::now();
            let whole = with_normalization(true, OffDiagonal::Sylvester, || {
                source.prepare_frobenius(&context)
            })?;
            println!(
                "{end}: whole-matrix preparation {:.1} s",
                started.elapsed().as_secs_f64()
            );
            for (index, (rw, rb, agree)) in compare(&source, &whole, &block, p, order, &points)?
                .into_iter()
                .enumerate()
            {
                println!(
                    "{end} point {index}: residual digits whole {rw:.1} block {rb:.1}, Y_whole M = Y_block to {agree:.1} digits"
                );
            }
        }
    }
    Ok(())
}
