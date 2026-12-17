//! Review X adversarial tests of Phase C4: screened kernel balances,
//! block-triangular normalization, shearing, budgets and cancellation.
use super::block_tests::Stream;
use super::*;
use algebra::rational_eigen as q;

fn sym() -> Symbol {
    symbol!("normalize_review_x::x")
}

fn int(s: &mut Stream, low: i64, high: i64) -> i64 {
    // `Stream::int` is private to its module; reimplement on its state.
    s.0 =
        s.0.wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
    low + ((s.0 >> 33) % (high - low + 1) as u64) as i64
}

/// A random constant n x n rational matrix of rank at most `rank`, as a
/// product of n x rank and rank x n integer matrices (so the kernel has no
/// coordinate structure and its RREF pivots are scattered).
fn low_rank_matrix(s: &mut Stream, n: usize, rank: usize) -> Vec<Vec<Rational>> {
    let l = (0..n)
        .map(|_| {
            (0..rank)
                .map(|_| Rational::from(int(s, -3, 3)))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let r = (0..rank)
        .map(|_| {
            (0..n)
                .map(|_| Rational::from(int(s, -3, 3)))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    q::matmul(&l, &r)
}

/// A nilpotent n x n matrix: `S N S^-1` for a random strictly upper N and
/// a random unimodular-ish S.
fn nilpotent_matrix(s: &mut Stream, n: usize) -> Vec<Vec<Rational>> {
    let mut nil = vec![vec![Rational::zero(); n]; n];
    for i in 0..n {
        for j in i + 1..n {
            if int(s, 0, 2) > 0 {
                nil[i][j] = Rational::from(int(s, -2, 2));
            }
        }
    }
    let mut lower = vec![vec![Rational::zero(); n]; n];
    for i in 0..n {
        lower[i][i] = Rational::one();
        for j in 0..i {
            lower[i][j] = Rational::from(int(s, -2, 2));
        }
    }
    let inverse = super::typed::inverse(&lower).unwrap();
    q::matmul(&q::matmul(&lower, &nil), &inverse)
}

/// `A = A0 x^order + A1 x^(order+1) + A2 x^(order+2) + regular`, fractions.
fn laurent_system(
    s: &mut Stream,
    domain: &Fractions,
    x: &Atom,
    a0: &[Vec<Rational>],
    order: i64,
) -> Vec<Vec<Fraction>> {
    let n = a0.len();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let mut value = Atom::num(a0[i][j].clone()) * x.clone().pow(order);
                    for k in 1..=2 {
                        if int(s, 0, 2) > 0 {
                            value = value + Atom::num(int(s, -3, 3)) * x.clone().pow(order + k);
                        }
                    }
                    if int(s, 0, 3) == 0 {
                        value = value + Atom::num(int(s, -2, 2)) / (x - Atom::num(2));
                    }
                    domain.read(&value.together().cancel()).unwrap()
                })
                .collect()
        })
        .collect()
}

/// Every subset candidate of the screened kernel balance (not only the
/// chosen one) is an exact projector, and its balance changes `a` exactly
/// as the general change of basis by `I - P + P/x` does, with the leading
/// coefficient `(I-P)(A0 + A1 P)` at the same order that the screening
/// predicts. The chosen balance lowers (order, rank).
#[test]
fn every_kernel_candidate_is_an_exact_projector_and_its_screen_is_exact() {
    let symbol = sym();
    let x = Atom::var(symbol);
    let domain = Fractions::of_symbol(&[], symbol).unwrap();
    let constants = BalanceConstants::new(&domain, &x).unwrap();
    let mut s = Stream(0x5eed);
    let (mut chosen, mut candidates) = (0usize, 0usize);
    for trial in 0..120 {
        let n = int(&mut s, 2, 6) as usize;
        let gauged = trial % 4 == 3;
        let a0 = match trial % 3 {
            0 => {
                let r = int(&mut s, 0, n as i64 - 1) as usize;
                low_rank_matrix(&mut s, n, r)
            }
            1 => nilpotent_matrix(&mut s, n),
            // Zero rows/cols mixed with a low-rank block: pivot-free columns.
            _ => {
                let mut m = low_rank_matrix(&mut s, n, 1);
                let c = int(&mut s, 0, n as i64 - 1) as usize;
                for row in &mut m {
                    row[c] = Rational::zero();
                }
                m
            }
        };
        if !gauged && q::nullspace(a0.clone()).is_empty() {
            continue;
        }
        let (a, order) = if gauged {
            let depth = int(&mut s, 1, 2) as usize;
            let a = gauged_fuchsian(&mut s, &domain, &x, n, depth);
            let order = typed::leading(&a).0;
            (a, order)
        } else {
            let order = -int(&mut s, 2, 4);
            (laurent_system(&mut s, &domain, &x, &a0, order), order)
        };
        let (lead_order, leading) = typed::leading(&a);
        if lead_order != order || order >= -1 || q::nullspace(leading.clone()).is_empty() {
            continue;
        }
        let rank = typed::rank(&leading);
        let kernel = q::nullspace(leading.clone());
        // The free index of each kernel vector exists for this nullspace.
        let free = (0..kernel.len())
            .map(|k| {
                (0..n)
                    .find(|&i| {
                        kernel[k][i].is_one()
                            && kernel
                                .iter()
                                .enumerate()
                                .all(|(l, u)| l == k || u[i].is_zero())
                    })
                    .expect("RREF nullspace has a free index per vector")
            })
            .collect::<Vec<_>>();
        let subleading = typed::coefficients(&a, order + 1);
        let all = (0..kernel.len()).collect::<Vec<_>>();
        // Every nonempty subset (kernels are small here).
        for mask in 1..(1usize << kernel.len()) {
            let subset = all
                .iter()
                .copied()
                .filter(|k| mask >> k & 1 == 1)
                .collect::<Vec<_>>();
            let u = (0..n)
                .map(|i| {
                    subset
                        .iter()
                        .map(|&k| kernel[k][i].clone())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let v = subset
                .iter()
                .map(|&k| {
                    (0..n)
                        .map(|j| Rational::from(i64::from(j == free[k])))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let p = q::matmul(&u, &v);
            assert_eq!(q::matmul(&p, &p), p, "trial {trial}: P^2 != P");
            assert!(
                q::matmul(&leading, &p)
                    .iter()
                    .flatten()
                    .all(Rational::is_zero),
                "trial {trial}: A0 P != 0"
            );
            let low = LowRank {
                u: domain.read_matrix(&q::write(&u)).unwrap(),
                v: domain.read_matrix(&q::write(&v)).unwrap(),
            };
            let closed = balance_on_fractions(&domain, &constants, &a, &low);
            let balance = domain.read_matrix(&balance_of(&q::write(&p), &x)).unwrap();
            let dense = change_on_fractions(&domain, &a, &balance).unwrap();
            assert_eq!(
                closed, dense,
                "trial {trial}: closed form != change of basis"
            );
            // Screen: (I - P)(A0 + A1 P) is the coefficient of x^order.
            let mut identity_minus = vec![vec![Rational::zero(); n]; n];
            for i in 0..n {
                for j in 0..n {
                    identity_minus[i][j] = Rational::from(i64::from(i == j)) - &p[i][j];
                }
            }
            let mut inner = q::matmul(&subleading, &p);
            for i in 0..n {
                for j in 0..n {
                    inner[i][j] = &inner[i][j] + &leading[i][j];
                }
            }
            let screened = q::matmul(&identity_minus, &inner);
            assert_eq!(
                typed::coefficients(&dense, order),
                screened,
                "trial {trial}: screen formula"
            );
            // No deeper pole appears.
            for k in (order - 3)..order {
                assert!(
                    typed::coefficients(&dense, k)
                        .iter()
                        .flatten()
                        .all(Rational::is_zero),
                    "trial {trial}: order {k}"
                );
            }
            candidates += 1;
        }
        if let Some((next, balance, new_rank)) =
            kernel_balance(&domain, &constants, &a, &leading, order, rank)
        {
            let Balance::Projector(p) = &balance else {
                panic!("kernel balances are projectors")
            };
            let identity = (0..p.v.len())
                .map(|k| {
                    (0..p.v.len())
                        .map(|l| dot(&domain, (0..n).map(|i| (&p.v[k][i], &p.u[i][l]))))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            for (k, row) in identity.iter().enumerate() {
                for (l, value) in row.iter().enumerate() {
                    assert_eq!(
                        *value,
                        if k == l { domain.one() } else { domain.zero() },
                        "trial {trial}: VU != I"
                    );
                }
            }
            // Exact change of basis by T = I - P + P/x, through `transform`.
            let t = transform(
                &domain,
                &constants,
                &domain.read_matrix(&identity_of(n)).unwrap(),
                &balance,
            );
            assert_eq!(
                change_on_fractions(&domain, &a, &t).unwrap(),
                next,
                "trial {trial}: normal != change(T)"
            );
            let (o, l) = typed::leading(&next);
            let r = if o >= -1 { 0 } else { typed::rank(&l) };
            assert!((-o, r) < (-order, rank), "trial {trial}: no decrease");
            assert!(
                o > order || r == new_rank,
                "trial {trial}: screened rank {new_rank} vs actual {r}"
            );
            chosen += 1;
        }
    }
    eprintln!("kernel candidates {candidates}, chosen {chosen}");
    assert!(candidates > 100 && chosen > 5, "{candidates} {chosen}");
}

fn identity_of(n: usize) -> Vec<Vec<Atom>> {
    identity(n)
}

/// A chain of `k` blocks (singletons or 2x2 Fuchsian), each coupled to the
/// previous by a pole of order `pole`, written block-upper-triangular, block
/// lower-triangular or scrambled, plus one irregular (gauge-reducible) block
/// so that the block path (not the first diagonal shearing) is taken.
fn chain(symbol: Symbol, k: usize, pole: i64, layout: usize, s: &mut Stream) -> DifferentialSystem {
    let x = Atom::var(symbol);
    // Block 0 irregular: a cubic pole that balances reduce.
    let mut sizes = vec![2];
    sizes.extend((1..k).map(|b| 1 + b % 2));
    let n = sizes.iter().sum::<usize>();
    let mut a = vec![vec![Atom::new(); n]; n];
    a[0][0] = x.clone().pow(-2);
    a[0][1] = x.clone().pow(-1) - x.clone().pow(-2) - x.clone().pow(-3);
    a[1][0] = x.clone().pow(-1);
    a[1][1] = -x.clone().pow(-2);
    let mut start = 2;
    let mut previous = 0;
    for &m in &sizes[1..] {
        for i in start..start + m {
            a[i][i] = Atom::num((int(s, -5, 5), 3)) / &x;
            if m == 2 {
                let j = if i == start { start + 1 } else { start };
                a[i][j] = Atom::num(int(s, 1, 3)) / &x + Atom::num(1);
            }
            // Coupling to the previous block: a pole of order `pole`.
            a[i][previous] =
                Atom::num(int(s, 1, 4)) / x.clone().pow(pole) + Atom::num(1) / (&x - Atom::num(5));
        }
        previous = start;
        start += m;
    }
    let order: Vec<usize> = match layout {
        0 => (0..n).collect(),       // block lower triangular
        1 => (0..n).rev().collect(), // block upper triangular
        _ => {
            let mut o = (0..n).collect::<Vec<_>>();
            for i in (1..n).rev() {
                o.swap(i, int(s, 0, i as i64) as usize);
            }
            o
        }
    };
    let matrix = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| a[order[i]][order[j]].clone().together().cancel())
                .collect()
        })
        .collect();
    DifferentialSystem {
        variable: symbol,
        matrix,
    }
}

fn assert_fuchsian_change(
    system: &DifferentialSystem,
    normal: &DifferentialSystem,
    t: &[Vec<Atom>],
    label: &str,
) {
    assert_eq!(
        normal.matrix,
        system.change_basis(t).unwrap().matrix,
        "{label}: normal != change_basis(T)"
    );
    let read = fractions(normal).unwrap();
    assert!(
        read.iter().flatten().all(|f| order_of(f) >= -1),
        "{label}: not Fuchsian"
    );
}

/// Deep chains with off-diagonal poles of order 4..6 in every layout.
#[test]
fn deep_chains_of_high_pole_couplings_normalize_exactly() {
    let symbol = sym();
    let mut s = Stream(77);
    for pole in 4..=6 {
        for layout in 0..3 {
            for k in [3usize, 6, 9] {
                let system = chain(symbol, k, pole, layout, &mut s);
                let read = fractions(&system).unwrap();
                let blocks = components(&read);
                assert_eq!(blocks.len(), k, "pole {pole} layout {layout} k {k}");
                assert!(system.diagonal_fuchsian_form().is_err());
                let label = format!("pole {pole} layout {layout} k {k}");
                let (normal, t) = system
                    .fuchsian_form_with_context(None, &RunContext::default())
                    .expect(&label);
                assert_fuchsian_change(&system, &normal, &t, &label);
                // The public budgeted form too, and a zero / one budget ends.
                let (normal, t) = system.fuchsian_form(8).expect(&label);
                assert_fuchsian_change(&system, &normal, &t, &label);
                for budget in [0usize, 1] {
                    match system.fuchsian_form(budget) {
                        Ok((normal, t)) => assert_fuchsian_change(&system, &normal, &t, &label),
                        Err(Error::Limit(_)) => {}
                        Err(other) => panic!("{label}: budget {budget}: {other}"),
                    }
                }
            }
        }
    }
}

/// The off-diagonal shearing is a shortest-path potential over all
/// entries, not a constant per block: a Fuchsian diagonal block can be
/// sheared unevenly, which changes its residue (it stays Fuchsian, and the
/// result stays an exact change of basis).
#[test]
fn the_off_diagonal_shear_need_not_be_constant_on_a_block() {
    let symbol = sym();
    let x = Atom::var(symbol);
    let domain = Fractions::of_symbol(&[], symbol).unwrap();
    let ok = || Ok(());
    // Block {0,1}: a01 = 1/x (order -1), a10 = 1 (order 0); block {2};
    // couplings a02 = x^-3, a12 = x^-2.
    let system = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![Atom::num((1, 2)) / &x, Atom::num(1) / &x, x.clone().pow(-3)],
            vec![Atom::num(1), Atom::num((1, 5)) / &x, x.clone().pow(-2)],
            vec![Atom::new(), Atom::new(), Atom::num((1, 3)) / &x],
        ],
    };
    let read = fractions(&system).unwrap();
    let blocks = components(&read);
    assert_eq!(blocks, vec![vec![2], vec![0, 1]]);
    let (normal, t) = fuchsian_by_blocks(&domain, &x, &read, &blocks, None, &ok)
        .unwrap()
        .unwrap();
    let normal = DifferentialSystem {
        variable: symbol,
        matrix: Fractions::write_matrix(&normal),
    };
    let t = Fractions::write_matrix(&t);
    assert_fuchsian_change(&system, &normal, &t, "uneven shear");
    let residue = coefficients_of(&fractions(&normal).unwrap(), -1);
    let source_residue = coefficients_of(&read, -1);
    eprintln!("T = {t:?}\nsource residue {source_residue:?}\nnormal residue {residue:?}");
    // The shear is diag(x^0, x^1, x^2): the block {0,1} sheared unevenly,
    // a10 = 1 becomes a residue entry 1/x, and its diagonal moves by -1.
    assert_eq!(
        residue[1][0],
        Atom::num(1),
        "uneven shear moved a10 into the residue"
    );
}

/// An `eps`-dependent block system leaves the fractions' domain and takes
/// the atom loop; a block triangular system of an irregular block that is
/// not Moser-reducible (`1/x^2` scalar) reports Unsupported at any budget.
#[test]
fn symbolic_and_irregular_block_systems_report_cleanly() {
    let symbol = sym();
    let x = Atom::var(symbol);
    let eps = Atom::var(symbol!("normalize_review_x::eps"));
    let system = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![&eps / &x, Atom::new()],
            vec![x.clone().pow(-3), Atom::num(2) * &eps / &x],
        ],
    };
    assert!(fractions(&system).is_none());
    let (normal, t) = system.fuchsian_form(16).unwrap();
    assert_eq!(normal.matrix, system.change_basis(&t).unwrap().matrix);
    let irregular = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![Atom::num(1) / &x, Atom::new(), Atom::new()],
            vec![x.clone().pow(-4), x.clone().pow(-3), Atom::new()],
            vec![Atom::new(), x.clone().pow(-2), Atom::num(2) / &x],
        ],
    };
    for budget in [0usize, 1, 64] {
        match irregular.fuchsian_form(budget) {
            Err(Error::Unsupported(_)) | Err(Error::Limit(_)) => {}
            other => panic!("budget {budget}: {:?}", other.map(|(n, _)| n.matrix)),
        }
    }
    assert!(matches!(
        irregular.fuchsian_form_with_context(None, &RunContext::default()),
        Err(Error::Unsupported(_))
    ));
}

/// A cancellation requested from another thread while the context's
/// normalization runs returns `Cancelled` (or the finished result, if it
/// won the race), never a partial or wrong form. The first cancellation is
/// requested before the normalization starts, so at least one returns
/// `Cancelled` whatever the scheduling: on a loaded host the cancelling
/// thread could start only after all four normalizations had finished
/// (`cancelled 0/4` against a 132 ms normalization).
#[test]
fn a_cancellation_during_fuchsian_form_with_context_returns_cancelled() {
    let symbol = sym();
    let mut s = Stream(99);
    let system = chain(symbol, 12, 6, 2, &mut s);
    let started = std::time::Instant::now();
    let (expected, expected_t) = system
        .fuchsian_form_with_context(None, &RunContext::default())
        .unwrap();
    let full = started.elapsed();
    let mut cancelled = 0;
    for fraction in [0u32, 1, 4, 16] {
        let token = crate::CancellationToken::default();
        let context = RunContext {
            cancellation: token.clone(),
            ..Default::default()
        };
        let delay = full * fraction / 32;
        if fraction == 0 {
            token.cancel();
        }
        let handle = std::thread::spawn(move || {
            std::thread::sleep(delay);
            token.cancel();
        });
        match system.fuchsian_form_with_context(None, &context) {
            Err(Error::Cancelled) => cancelled += 1,
            Ok((normal, t)) => {
                assert_eq!(normal.matrix, expected.matrix);
                assert_eq!(t, expected_t);
            }
            Err(other) => panic!("{other}"),
        }
        handle.join().unwrap();
    }
    eprintln!("full {full:?}, cancelled {cancelled}/4");
    assert!(cancelled >= 1);
}

/// Offline: on a cached system (`RX_SYSTEM=/path/system-<key>.json`), the
/// shifts of the off-diagonal shear per block, against a block-constant
/// shear, and the residue exponents of both normal forms.
#[test]
#[ignore = "offline analysis; set RX_SYSTEM"]
fn review_x_shear_analysis_of_a_cached_system() {
    let Some(file) = std::env::var_os("RX_SYSTEM") else {
        return;
    };
    let file = std::path::PathBuf::from(file);
    let key = file
        .file_name()
        .unwrap()
        .to_str()
        .unwrap()
        .strip_prefix("system-")
        .unwrap()
        .strip_suffix(".json")
        .unwrap()
        .to_owned();
    let (reduced, _) = crate::cache::read_system(file.parent().unwrap(), &key)
        .unwrap()
        .unwrap();
    let system = DifferentialSystem {
        variable: symbol!("symbolica_amflow::eta"),
        matrix: reduced.matrix,
    };
    let ok = || Ok(());
    for end in ["zero", "infinity"] {
        let source = if end == "infinity" {
            system.invert_variable(symbol!("symbolica_amflow::z"))
        } else {
            system.clone()
        };
        let symbol = source.variable;
        let x = Atom::var(symbol);
        let domain = Fractions::of_symbol(&[], symbol).unwrap();
        let a = fractions(&source).unwrap();
        let n = a.len();
        let blocks = components(&a);
        // Steps A and B, as fuchsian_by_blocks takes them.
        let mut owner = vec![0; n];
        let mut forms = Vec::new();
        for (p, block) in blocks.iter().enumerate() {
            for &i in block {
                owner[i] = p;
            }
            let sub = sub_matrix(&a, block, block);
            if sub.iter().flatten().all(|f| order_of(f) >= -1) {
                forms.push((sub, None));
                continue;
            }
            let budget = balance_budget(&sub, MINIMUM_BALANCES);
            let (normal, t) = moser_on_fractions(&domain, &x, sub, budget, false, &ok)
                .unwrap()
                .unwrap();
            let inverse = domain.inverse(t.clone()).unwrap();
            forms.push((normal, Some((t, inverse))));
        }
        let mut b = vec![vec![domain.zero(); n]; n];
        for (p, rows) in blocks.iter().enumerate() {
            let (normal, form) = &forms[p];
            for (k, &i) in rows.iter().enumerate() {
                for (l, &j) in rows.iter().enumerate() {
                    b[i][j] = normal[k][l].clone();
                }
            }
            for (q_, columns) in blocks.iter().enumerate() {
                if p == q_ {
                    continue;
                }
                let mut block = sub_matrix(&a, rows, columns);
                if let Some((_, inverse)) = form {
                    block = domain.matmul(inverse, &block);
                }
                if let Some((t, _)) = &forms[q_].1 {
                    block = domain.matmul(&block, t);
                }
                for (k, &i) in rows.iter().enumerate() {
                    for (l, &j) in columns.iter().enumerate() {
                        b[i][j] = block[k][l].clone();
                    }
                }
            }
        }
        let orders = b
            .iter()
            .map(|row| {
                row.iter()
                    .map(|f| (!f.is_zero()).then(|| order_of(f)))
                    .collect()
            })
            .collect::<Vec<Vec<_>>>();
        let mut shifts =
            crate::integer_shearing::integer_potentials(&orders, 1, 10000, None).unwrap();
        let minimum = *shifts.iter().min().unwrap();
        shifts.iter_mut().for_each(|s| *s -= minimum);
        // Block-constant: potentials on the condensed graph.
        let k = blocks.len();
        let mut condensed = vec![vec![None::<i64>; k]; k];
        for i in 0..n {
            for j in 0..n {
                if let Some(o) = orders[i][j]
                    && owner[i] != owner[j]
                {
                    let c = &mut condensed[owner[i]][owner[j]];
                    *c = Some(c.map_or(o, |old: i64| old.min(o)));
                }
            }
        }
        let mut constant =
            crate::integer_shearing::integer_potentials(&condensed, 1, 10000, None).unwrap();
        let minimum = *constant.iter().min().unwrap();
        constant.iter_mut().for_each(|s| *s -= minimum);
        let expanded = (0..n).map(|i| constant[owner[i]]).collect::<Vec<_>>();
        let uneven = blocks
            .iter()
            .filter(|block| {
                block.iter().map(|&i| shifts[i]).max() != block.iter().map(|&i| shifts[i]).min()
            })
            .map(|block| {
                (
                    block.len(),
                    block.iter().map(|&i| shifts[i]).min().unwrap(),
                    block.iter().map(|&i| shifts[i]).max().unwrap(),
                )
            })
            .collect::<Vec<_>>();
        eprintln!(
            "{end}: {k} blocks; shear span {} uneven blocks (size,min,max) {uneven:?}; block-constant span {}",
            shifts.iter().max().unwrap(),
            expanded.iter().max().unwrap()
        );
        let zeros = vec![0i64; n];
        for (label, s) in [
            ("production", &shifts),
            ("block-constant", &expanded),
            ("unsheared-blocks", &zeros),
        ] {
            let mut exact: Vec<Rational> = Vec::new();
            let normal = shear_on_fractions(&domain, &b, s, &x).unwrap();
            let fuchsian = normal.iter().flatten().all(|f| order_of(f) >= -1);
            let residue = typed::coefficients(&normal, -1);
            let mut exponents = Vec::new();
            for block in &blocks {
                let r = block
                    .iter()
                    .map(|&i| {
                        block
                            .iter()
                            .map(|&j| residue[i][j].clone())
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                match q::eigenvalues(&r) {
                    Ok(values) => {
                        exact.extend(values.iter().map(|(v, _)| v.clone()));
                        exponents.extend(values.into_iter().map(|(v, m)| (v.to_f64(), m)))
                    }
                    Err(e) => eprintln!("  {label}: block eigenvalues: {e}"),
                }
            }
            let (lo, hi) = exponents
                .iter()
                .fold((f64::MAX, f64::MIN), |(l, h), (v, _)| {
                    (l.min(*v), h.max(*v))
                });
            let bytes: usize = Fractions::write_matrix(&normal)
                .iter()
                .flatten()
                .map(|e| e.to_string().len())
                .sum();
            eprintln!(
                "  {label}: fuchsian {fuchsian}, exponent span {:.3} ({lo:.3}..{hi:.3}), {} exponents, normal {bytes} bytes",
                hi - lo,
                exponents.len()
            );
            exact.sort_by(|a, b| a.partial_cmp(b).unwrap());
            exact.dedup();
            eprintln!(
                "    exponents {:?}",
                exact.iter().map(|v| v.to_string()).collect::<Vec<_>>()
            );
            // Positive-integer resonances (exact) and near-resonances.
            let (mut resonant, mut nearest) = (0usize, f64::MAX);
            for a in &exact {
                for b in &exact {
                    let d = a - b;
                    let k = d.to_f64().round();
                    if k < 1.0 || k > 60.0 {
                        continue;
                    }
                    let gap = (&d - &Rational::from(k as i64)).to_f64().abs();
                    if gap == 0.0 {
                        resonant += 1
                    } else {
                        nearest = nearest.min(gap)
                    }
                }
            }
            eprintln!(
                "    exact positive-integer resonant pairs {resonant}, nearest non-resonant gap {nearest:.3e}"
            );
        }
    }
}

/// Production single-component normalizations (kernel balances on) are
/// exact changes of basis to Fuchsian systems: `fraction_tests` compares
/// only the whole-matrix mode, which turns the kernel balances off.
#[test]
fn single_component_production_normalizations_with_kernel_balances_are_exact() {
    let symbol = sym();
    let mut s = Stream(4242);
    let mut normalized = 0;
    for trial in 0..20 {
        let m = 2 + trial % 5;
        let (system, _) =
            super::block_tests::block_system(&mut s, symbol, &[m], &[true], trial % 2 == 0, 3);
        let read = fractions(&system).unwrap();
        if components(&read).len() != 1 || system.diagonal_fuchsian_form().is_ok() {
            continue;
        }
        let label = format!("trial {trial} m {m}");
        let (normal, t) = system
            .fuchsian_form_with_context(None, &RunContext::default())
            .expect(&label);
        assert_fuchsian_change(&system, &normal, &t, &label);
        let whole = super::WHOLE_MATRIX.with(|flag| flag.replace(true));
        let reference = system.fuchsian_form_with_context(None, &RunContext::default());
        super::WHOLE_MATRIX.with(|flag| flag.set(whole));
        assert!(
            reference.is_ok(),
            "{label}: whole-matrix reference failed where kernel balances succeeded"
        );
        normalized += 1;
    }
    eprintln!("normalized {normalized}");
    assert!(normalized >= 8, "{normalized}");
}

/// A Fuchsian system `R/x + S` gauged by `depth` inverse balances
/// `I - P + x P` of random rank-one rational projectors: Moser-reducible
/// poles of order up to `depth + 1`.
fn gauged_fuchsian(
    s: &mut Stream,
    domain: &Fractions,
    x: &Atom,
    n: usize,
    depth: usize,
) -> Vec<Vec<Fraction>> {
    let mut a = (0..n)
        .map(|_| {
            (0..n)
                .map(|_| {
                    let value = Atom::num(int(s, -3, 3)) / x
                        + Atom::num(int(s, -2, 2))
                        + Atom::num(int(s, -1, 1)) / (x - Atom::num(3));
                    domain.read(&value.together().cancel()).unwrap()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for _ in 0..depth {
        let (u, v) = loop {
            let u = (0..n)
                .map(|_| Rational::from(int(s, -2, 2)))
                .collect::<Vec<_>>();
            let v = (0..n)
                .map(|_| Rational::from(int(s, -2, 2)))
                .collect::<Vec<_>>();
            let d = u
                .iter()
                .zip(&v)
                .fold(Rational::zero(), |acc, (a, b)| &acc + &(a * b));
            if !d.is_zero() {
                break (u.into_iter().map(|c| &c / &d).collect::<Vec<_>>(), v);
            }
        };
        let p = (0..n)
            .map(|i| (0..n).map(|j| &u[i] * &v[j]).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let t = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let pij = Atom::num(p[i][j].clone());
                        let value = Atom::num(i64::from(i == j)) - &pij + x * &pij;
                        domain.read(&value.together().cancel()).unwrap()
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        a = change_on_fractions(domain, &a, &t).unwrap();
    }
    a
}
