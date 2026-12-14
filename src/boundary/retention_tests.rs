//! A retained basis plans and matches as the full basis it was kept from.
use super::*;
use crate::frobenius::FrobeniusColumn;
use crate::frobenius::stream::{BasisSink, Digest};

/// What `retention` keeps of `basis`, through the streaming digest.
fn retained_of(basis: &FrobeniusBasis, retention: Retention) -> RetainedBasis {
    let exponents = basis.columns.iter().map(|c| c.exponent.clone()).collect();
    let mut digest = Digest::new(exponents, 0, Vec::new(), Vec::new()).with_retention(retention);
    for (j, column) in basis.columns.iter().enumerate() {
        for (k, rows) in column.coefficients.iter().enumerate() {
            digest.order(j, k, rows).unwrap();
        }
        digest.column(j).unwrap();
    }
    digest.validate().unwrap();
    digest.retained(basis.precision).unwrap()
}

/// Deterministic pseudo-random numbers.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self, bound: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) % bound
    }
}

fn outcome<T: std::fmt::Debug, E: std::fmt::Debug>(result: &std::result::Result<T, E>) -> String {
    format!("{result:?}")
}

#[test]
fn retained_bases_plan_and_match_as_the_full_basis() {
    let p = Precision::decimal(40).unwrap();
    let classes = [
        Atom::new(),
        parse!("retention_eps"),
        Atom::num((1, 2)),
        parse!("retention_eps") * Atom::num(2),
    ];
    let mut rng = Lcg(7);
    let (mut planned, mut matched, mut smaller) = (0, 0, 0);
    for case in 0..160 {
        let n = 1 + rng.next(4) as usize;
        let orders = 6 + rng.next(30) as usize;
        let columns = (0..n)
            .map(|_| {
                let exponent = &classes[rng.next(classes.len() as u64) as usize]
                    + Atom::num(rng.next(3) as i64 - 1);
                let logs = 1 + rng.next(2) as usize;
                let coefficients = (0..orders)
                    .map(|_| {
                        (0..logs)
                            .map(|_| {
                                (0..n)
                                    .map(|_| match rng.next(5) {
                                        0 | 1 => p.zero(),
                                        r => p.complex(r as i64 - 3, rng.next(3) as i64 - 1),
                                    })
                                    .collect()
                            })
                            .collect()
                    })
                    .collect();
                FrobeniusColumn {
                    exponent,
                    coefficients,
                }
            })
            .collect::<Vec<_>>();
        let basis = FrobeniusBasis {
            columns,
            precision: p,
        };
        let powers = (0..n)
            .map(|_| {
                (0..rng.next(3))
                    .map(|_| {
                        &classes[rng.next(classes.len() as u64) as usize]
                            + Atom::num(rng.next(4) as i64 - 2)
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let max_half_order = rng.next(12) as usize;
        let exponents = basis.columns.iter().map(|c| c.exponent.clone()).collect::<Vec<_>>();
        let retention = region_retention(&exponents, &powers, max_half_order);
        let estimate = retention.kept_values(n, orders);
        let kept = retained_of(&basis, retention);
        // The stream is admitted for `estimate` values per log power and
        // charged, once finished, for what it holds.
        let logs = basis.columns.iter().map(|c| c.coefficients[0].len()).max().unwrap() as u128;
        assert!(kept.values() as u128 <= estimate * logs, "case {case}: {} > {estimate}·{logs}", kept.values());
        let total: usize = basis.columns.iter().flat_map(|c| &c.coefficients).flatten().map(Vec::len).sum();
        if kept.values() < total {
            smaller += 1;
        }
        let check_digits = 30;
        let full_orders = region_orders_at_digits(&basis, &powers, max_half_order, check_digits);
        let kept_orders = region_orders_at_digits(&kept, &powers, max_half_order, check_digits);
        assert!(!kept.missed(), "case {case}: plan read outside the retention");
        assert_eq!(outcome(&full_orders), outcome(&kept_orders), "case {case}");
        let Ok(orders) = full_orders else {
            continue;
        };
        planned += 1;
        // Region data as a plan requests it: each parity of a region's
        // power up to its planned half order.
        let data = powers
            .iter()
            .zip(&orders)
            .map(|(regions, orders)| {
                regions
                    .iter()
                    .zip(orders)
                    .flat_map(|(power, order)| {
                        (0..2).map(move |parity| (power, order, parity))
                    })
                    .map(|(power, order, parity)| RegionBoundary {
                        exponent: power + Atom::num((parity as i64, 2)),
                        coefficients: (0..order.map_or(0, |order| (order + 2 - parity) / 2))
                            .map(|k| p.i(k as i64 + 1))
                            .collect(),
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let full = match_regions_with_precision_hint(&basis, &data, p, check_digits)
            .map_err(|failure| failure.error);
        let retained = match_regions_with_precision_hint(&kept, &data, p, check_digits)
            .map_err(|failure| failure.error);
        assert!(!kept.missed(), "case {case}: match read outside the retention");
        assert_eq!(outcome(&full), outcome(&retained), "case {case}");
        matched += usize::from(full.is_ok());
    }
    assert!(planned > 40 && matched > 10 && smaller > 80, "{planned} {matched} {smaller}");
}

#[test]
fn a_read_outside_the_retention_is_reported() {
    let p = Precision::decimal(30).unwrap();
    let column = |shift: i64| FrobeniusColumn {
        exponent: Atom::new(),
        coefficients: (0..6)
            .map(|k| vec![vec![p.i(k + shift), p.i(k + shift + 1)]])
            .collect(),
    };
    let basis = FrobeniusBasis {
        columns: vec![column(1), column(5)],
        precision: p,
    };
    let retention = Retention {
        exponents: vec![Atom::new(); 2],
        dense: vec![2, 2],
        rows: vec![vec![1], vec![1]],
    };
    let kept = retained_of(&basis, retention);
    assert_eq!(BoundaryBasis::orders(&kept, 0), 6);
    assert_eq!(BoundaryBasis::logs(&kept, 0, 5), Some(1));
    assert_eq!(BoundaryBasis::logs(&kept, 0, 6), None);
    // Kept: every component of orders 0 and 1, component 1 later.
    assert_eq!(BoundaryBasis::value(&kept, 0, 1, 0, 0).unwrap(), &p.i(2));
    assert_eq!(BoundaryBasis::value(&kept, 0, 4, 0, 1).unwrap(), &p.i(6));
    let mut orders = Vec::new();
    BoundaryBasis::nonzero_orders(&kept, 0, 1, &mut |k| orders.push(k)).unwrap();
    assert_eq!(orders, (0..6).collect::<Vec<_>>());
    assert!(!kept.missed());
    // Not kept: component 0 past the dense orders.
    assert!(BoundaryBasis::value(&kept, 0, 4, 0, 0).is_err());
    assert!(kept.missed());
    assert!(BoundaryBasis::nonzero_orders(&kept, 0, 0, &mut |_| {}).is_err());
}
