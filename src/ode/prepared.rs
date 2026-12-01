//! Immutable native rational-row algebra, before any numerical specialization.
use super::*;

#[derive(Clone, Debug)]
struct PreparedRational {
    numerator: Atom,
    denominator: Atom,
    /// First occurrence of each exact factor, in the original scan order.
    new_pole_factors: Vec<Atom>,
}

#[derive(Clone, Debug)]
struct PreparedRow {
    matrix: Vec<PreparedRational>,
    denominator: Atom,
    denominator_factors: Vec<(Atom, usize)>,
    cleared: Vec<(usize, Atom)>,
}

/// The roots of one pole factor at the precision of `p`. The root finder may not
/// resolve them at that precision: close roots, or roots of very different sizes, as
/// of physical surfaces at the scale of a light mass. The coefficients of a factor
/// without parameters are exact numbers: they are evaluated again and solved with
/// more bits, and the roots are rounded. A factor that depends on a parameter in
/// `values` is only known to the precision of that value, at which its roots cannot
/// be resolved: the failure stands.
fn factor_roots(
    p: Precision,
    factor: &Atom,
    coefficients: &[C],
    variable: Symbol,
    values: &ahash::HashMap<Atom, C>,
    context: &RunContext,
) -> Result<Vec<C>> {
    let first = match polynomial_roots(p, coefficients, variable) {
        Err(error @ Error::Numerical(_)) => error,
        other => return other,
    };
    let exact = factor
        .get_all_symbols(true)
        .into_iter()
        .all(|symbol| symbol == variable || symbol == crate::family::imaginary_parameter());
    if !exact {
        return Err(first);
    }
    for scale in [2, 4, 8] {
        context.cancellation.check()?;
        let q = Precision {
            bits: p.bits.saturating_mul(scale),
        };
        let coefficients = polynomial_coefficients(factor, variable, q, values)?;
        match polynomial_roots(q, &coefficients, variable) {
            Ok(roots) => return Ok(roots.iter().map(|root| p.round(root)).collect()),
            Err(Error::Numerical(_)) => {}
            Err(error) => return Err(error),
        }
    }
    Err(first)
}

/// `numerator / (constant * prod factors^power)` with indices into a list of
/// known polynomials, see [`PreparedRows::from_factored`].
#[derive(Clone, Debug)]
pub(crate) struct FactoredRational {
    pub(crate) numerator: ExactPolynomial,
    /// Nonzero.
    pub(crate) constant: Integer,
    pub(crate) denominator: Vec<(usize, usize)>,
}

/// Exact source snapshot and denominator clearing shared by precision profiles.
/// Numeric parameter values are supplied to each compilation, never retained here.
#[derive(Clone, Debug)]
pub(crate) struct PreparedRows {
    variable: Symbol,
    source_rows: Vec<Vec<Atom>>,
    rows: Vec<PreparedRow>,
}

impl PreparedRows {
    /// Number of dense coefficient slots allocated by rows-only specialization.
    /// Count exact sparse polynomial degrees before allocating numerical arrays.
    pub(crate) fn polynomial_storage_values(&self, context: &RunContext) -> Result<u128> {
        let mut count = 0_u128;
        for row in &self.rows {
            for expression in std::iter::once(&row.denominator)
                .chain(row.cleared.iter().map(|(_, expression)| expression))
                .chain(
                    row.denominator_factors
                        .iter()
                        .map(|(expression, _)| expression),
                )
            {
                context.cancellation.check()?;
                let length = polynomial_coefficient_terms(expression, self.variable)?
                    .iter()
                    .map(|(degree, _)| *degree as u128 + 1)
                    .max()
                    .unwrap_or(1);
                count = count.saturating_add(length);
            }
        }
        Ok(count)
    }

    pub(crate) fn new(variable: Symbol, rows: &[Vec<Atom>], context: &RunContext) -> Result<Self> {
        Self::new_after(variable, rows, &mut ahash::HashSet::default(), context)
    }

    /// [`Self::new`] for rows that follow others: `seen_factors` holds the
    /// pole factors of those, which are not scanned again, and receives the
    /// new ones.
    pub(crate) fn new_after(
        variable: Symbol,
        rows: &[Vec<Atom>],
        seen_factors: &mut ahash::HashSet<Atom>,
        context: &RunContext,
    ) -> Result<Self> {
        context.cancellation.check()?;
        validate_ode_variable(variable)?;
        if rows.is_empty() || rows.iter().any(Vec::is_empty) {
            return Err(Error::InvalidInput(
                "nonempty rational compilation rows required".into(),
            ));
        }
        let mut prepared = Vec::with_capacity(rows.len());
        let mut factorizations = ahash::HashMap::default();
        for row in rows {
            context.cancellation.check()?;
            let mut matrix = Vec::with_capacity(row.len());
            let mut exact = Vec::with_capacity(row.len());
            let mut common_denominator: Option<ExactPolynomial> = None;
            for value in row {
                context.cancellation.check()?;
                let rational: RationalPolynomial<IntegerRing, u16> =
                    crate::family::encode_complex(value)
                        .try_to_rational_polynomial(&Q, &Z, None)
                        .map_err(|e| Error::InvalidInput(e.to_string()))?;
                context.cancellation.check()?;
                let factors = denominator_factors(&rational.denominator, &mut factorizations)?;
                context.cancellation.check()?;
                let new_pole_factors = factors
                    .iter()
                    .filter_map(|(factor, _)| {
                        let expression = factor.to_expression();
                        seen_factors
                            .insert(expression.clone())
                            .then_some(expression)
                    })
                    .collect();
                matrix.push(PreparedRational {
                    numerator: rational.numerator.to_expression(),
                    denominator: rational.denominator.to_expression(),
                    new_pole_factors,
                });
                common_denominator = Some(if let Some(previous) = common_denominator {
                    let quotient = previous
                        .try_div(&previous.gcd(&rational.denominator))
                        .ok_or_else(|| {
                            Error::Numerical("exact denominator LCM division failed".into())
                        })?;
                    multiply_polynomials(&quotient, &rational.denominator)?
                } else {
                    rational.denominator.clone()
                });
                context.cancellation.check()?;
                exact.push(rational);
            }
            let common_denominator = common_denominator.unwrap();
            let denominator_factors =
                denominator_factors(&common_denominator, &mut factorizations)?
                    .iter()
                    .map(|(factor, multiplicity)| (factor.to_expression(), *multiplicity))
                    .collect();
            context.cancellation.check()?;
            let mut cleared = Vec::new();
            for (column, rational) in exact.iter().enumerate() {
                context.cancellation.check()?;
                if rational.numerator.is_zero() {
                    continue;
                }
                let multiplier = common_denominator
                    .try_div(&rational.denominator)
                    .ok_or_else(|| Error::Numerical("exact denominator clearing failed".into()))?;
                let polynomial = multiply_polynomials(&rational.numerator, &multiplier)?;
                context.cancellation.check()?;
                cleared.push((column, polynomial.to_expression()));
            }
            prepared.push(PreparedRow {
                matrix,
                denominator: common_denominator.to_expression(),
                denominator_factors,
                cleared,
            });
        }
        context.cancellation.check()?;
        Ok(Self {
            variable,
            source_rows: rows.to_vec(),
            rows: prepared,
        })
    }

    /// Rows of rational functions whose denominators are products of known
    /// polynomials in the variable: the same exact rows as [`Self::new`]
    /// prepares from expressions, without a greatest common divisor and with
    /// one factorization of every known polynomial. A common factor of a
    /// numerator and its denominator is not cancelled.
    pub(crate) fn from_factored(
        variable: Symbol,
        factors: &[ExactPolynomial],
        rows: &[Vec<FactoredRational>],
        seen_factors: &mut ahash::HashSet<Atom>,
        context: &RunContext,
    ) -> Result<Self> {
        context.cancellation.check()?;
        validate_ode_variable(variable)?;
        if rows.is_empty() || rows.iter().any(Vec::is_empty) {
            return Err(Error::InvalidInput(
                "nonempty rational compilation rows required".into(),
            ));
        }
        // Every known polynomial as an integer times powers of distinct
        // irreducible ones.
        let mut irreducible = Vec::<(ExactPolynomial, Atom)>::new();
        let mut decomposed = Vec::with_capacity(factors.len());
        for factor in factors {
            context.cancellation.check()?;
            let mut content = Integer::one();
            let mut powers = Vec::new();
            let mut product = factor.one();
            for (part, multiplicity) in factor.factor() {
                product = multiply_polynomials(&product, &part.pow(multiplicity))?;
                if part.is_constant() {
                    content = &content * &part.get_constant().pow(multiplicity as u64);
                    continue;
                }
                let index = match irreducible.iter().position(|(known, _)| *known == part) {
                    Some(index) => index,
                    None => {
                        let expression = part.to_expression();
                        irreducible.push((part, expression));
                        irreducible.len() - 1
                    }
                };
                powers.push((index, multiplicity));
            }
            if product != *factor || content.is_zero() {
                return Err(Error::Numerical(
                    "exact denominator factor reconstruction failed".into(),
                ));
            }
            decomposed.push((content, powers));
        }
        let mut prepared = Vec::with_capacity(rows.len());
        let mut source_rows = Vec::with_capacity(rows.len());
        for row in rows {
            context.cancellation.check()?;
            let mut entries = Vec::with_capacity(row.len());
            let mut common_constant = Integer::one();
            let mut common_powers = std::collections::BTreeMap::<usize, usize>::new();
            for value in row {
                let mut constant = value.constant.clone();
                let mut powers = std::collections::BTreeMap::<usize, usize>::new();
                for &(factor, power) in &value.denominator {
                    let (content, parts) = &decomposed[factor];
                    constant = &constant * &content.pow(power as u64);
                    for &(index, multiplicity) in parts {
                        *powers.entry(index).or_default() += multiplicity * power;
                    }
                }
                if constant.is_zero() {
                    return Err(Error::Numerical(
                        "identically zero factored denominator".into(),
                    ));
                }
                common_constant = common_constant.lcm(&constant);
                for (&index, &power) in &powers {
                    let largest = common_powers.entry(index).or_default();
                    *largest = (*largest).max(power);
                }
                entries.push((value, constant, powers));
            }
            let expanded = |constant: Integer,
                            powers: &mut dyn Iterator<Item = (usize, usize)>|
             -> Result<ExactPolynomial> {
                let mut result = row[0].numerator.constant(constant);
                for (index, power) in powers {
                    for _ in 0..power {
                        result = multiply_polynomials(&result, &irreducible[index].0)?;
                    }
                }
                Ok(result)
            };
            let mut matrix = Vec::with_capacity(row.len());
            let mut source = Vec::with_capacity(row.len());
            let mut cleared = Vec::with_capacity(row.len());
            for (column, (value, constant, powers)) in entries.iter().enumerate() {
                let denominator =
                    expanded(constant.clone(), &mut powers.iter().map(|(&i, &p)| (i, p)))?
                        .to_expression();
                let new_pole_factors = powers
                    .keys()
                    .map(|&index| &irreducible[index].1)
                    .filter(|expression| seen_factors.insert((*expression).clone()))
                    .cloned()
                    .collect();
                let numerator = value.numerator.to_expression();
                source.push(&numerator / &denominator);
                matrix.push(PreparedRational {
                    numerator,
                    denominator,
                    new_pole_factors,
                });
                if !value.numerator.is_zero() {
                    let multiplier = expanded(
                        &common_constant / constant,
                        &mut common_powers
                            .iter()
                            .map(|(&i, &p)| (i, p - powers.get(&i).copied().unwrap_or(0))),
                    )?;
                    cleared.push((
                        column,
                        multiply_polynomials(&value.numerator, &multiplier)?.to_expression(),
                    ));
                }
            }
            prepared.push(PreparedRow {
                matrix,
                denominator: expanded(
                    common_constant.clone(),
                    &mut common_powers.iter().map(|(&i, &p)| (i, p)),
                )?
                .to_expression(),
                denominator_factors: std::iter::once((Atom::num(common_constant), 1))
                    .chain(
                        common_powers
                            .iter()
                            .map(|(&index, &power)| (irreducible[index].1.clone(), power)),
                    )
                    .collect(),
                cleared,
            });
            source_rows.push(source);
        }
        Ok(Self {
            variable,
            source_rows,
            rows: prepared,
        })
    }

    /// The rows of `self` followed by those of `other`.
    pub(crate) fn followed_by(mut self, other: Self) -> Result<Self> {
        if self.variable != other.variable {
            return Err(Error::InvalidInput(
                "rational compilation rows must share their variable".into(),
            ));
        }
        self.source_rows.extend(other.source_rows);
        self.rows.extend(other.rows);
        Ok(self)
    }

    /// Preserve the previous numerical operation order and fresh stored-dyadic
    /// specialization, including independent numeric/exact sparse-zero decisions.
    pub(crate) fn compile(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        context: &RunContext,
    ) -> Result<CompiledSystem> {
        context.cancellation.check()?;
        let variable = self.variable;
        let exact_values = source::ExactSpecialization::new(p, values)?;
        let mut matrix = Vec::with_capacity(self.rows.len());
        let mut poles = Vec::new();
        let mut pole_polynomials = Vec::new();
        let mut polynomial_rows = Vec::with_capacity(self.rows.len());
        let mut exact_source_rows = Vec::with_capacity(self.rows.len());
        for row in &self.rows {
            context.cancellation.check()?;
            let mut out = Vec::with_capacity(row.matrix.len());
            for rational in &row.matrix {
                context.cancellation.check()?;
                let numerator = polynomial_coefficients(&rational.numerator, variable, p, values)?;
                let denominator =
                    polynomial_coefficients(&rational.denominator, variable, p, values)?;
                if denominator.iter().all(|v| *v == p.zero()) {
                    return Err(Error::Numerical(
                        "identically zero specialized denominator".into(),
                    ));
                }
                for factor in &rational.new_pole_factors {
                    context.cancellation.check()?;
                    let coefficients = polynomial_coefficients(factor, variable, p, values)?;
                    if coefficients.len() <= 1 {
                        continue;
                    }
                    pole_polynomials.push(factor.clone());
                    let roots = factor_roots(p, factor, &coefficients, variable, values, context)?;
                    context.cancellation.check()?;
                    for root in roots {
                        retain_distinct_pole(p, &mut poles, root);
                    }
                }
                out.push(NumericRational {
                    numerator,
                    denominator,
                });
            }
            let (polynomial, exact_source) =
                self.compile_polynomial_row(row, p, values, &exact_values, context)?;
            polynomial_rows.push(polynomial);
            exact_source_rows.push(exact_source);
            matrix.push(out);
        }
        context.cancellation.check()?;
        Ok(CompiledSystem {
            source: Arc::new(ExactRows {
                variable,
                rows: self.source_rows.clone(),
                values: values.clone(),
            }),
            p,
            matrix,
            poles,
            pole_polynomials,
            polynomial_rows,
            exact_source_rows,
        })
    }

    /// Specialize the shared denominator-cleared rows without finding poles.
    /// Frobenius recurrences need these finite polynomials, but do not need a
    /// numerical root solve for each off-center denominator factor. In
    /// particular, specialization may create repeated off-center roots without
    /// obstructing a local series at the chosen regular-singular point.
    pub(crate) fn compile_polynomial_rows(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        context: &RunContext,
    ) -> Result<Vec<PolynomialRow>> {
        context.cancellation.check()?;
        let exact_values = source::ExactSpecialization::new(p, values)?;
        self.rows
            .iter()
            .map(|row| {
                context.cancellation.check()?;
                // Preserve the entry-wise numerical domain checks made by the
                // full compiler, in addition to the shared exact factor checks.
                for rational in &row.matrix {
                    context.cancellation.check()?;
                    let denominator =
                        polynomial_coefficients(&rational.denominator, self.variable, p, values)?;
                    if denominator.iter().all(|v| *v == p.zero()) {
                        return Err(Error::Numerical(
                            "identically zero specialized denominator".into(),
                        ));
                    }
                }
                self.compile_polynomial_row(row, p, values, &exact_values, context)
                    .map(|(polynomial, _)| polynomial)
            })
            .collect()
    }

    /// One coefficient-extraction owner for full transport and rows-only
    /// consumers. Exact stored-dyadic source values and sparse-zero decisions
    /// remain identical to the full compiler's original operation order.
    fn compile_polynomial_row(
        &self,
        row: &PreparedRow,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        exact_values: &source::ExactSpecialization,
        context: &RunContext,
    ) -> Result<(PolynomialRow, source::ExactPolynomialRow)> {
        let variable = self.variable;
        let denominator = polynomial_coefficients(&row.denominator, variable, p, values)?;
        let exact_denominator = exact_values.polynomial(&row.denominator, variable)?;
        let exact_denominator_factors = row
            .denominator_factors
            .iter()
            .map(|(factor, multiplicity)| {
                context.cancellation.check()?;
                Ok((exact_values.polynomial(factor, variable)?, *multiplicity))
            })
            .collect::<Result<Vec<_>>>()?;
        if exact_denominator_factors
            .iter()
            .any(|(factor, _)| factor.iter().all(SingleFloat::is_zero))
        {
            return Err(Error::Numerical(
                "identically zero specialized denominator factor".into(),
            ));
        }
        let mut exact_entries = Vec::new();
        let mut entries = Vec::new();
        for (column, cleared) in &row.cleared {
            context.cancellation.check()?;
            let coefficients = polynomial_coefficients(cleared, variable, p, values)?;
            let exact_coefficients = exact_values.polynomial(cleared, variable)?;
            if exact_coefficients.iter().any(|c| !c.is_zero()) {
                exact_entries.push((*column, exact_coefficients));
            }
            if coefficients.iter().any(|c| *c != p.zero()) {
                entries.push((*column, coefficients));
            }
        }
        Ok((
            PolynomialRow {
                denominator,
                entries,
            },
            source::ExactPolynomialRow {
                denominator: exact_denominator,
                denominator_factors: exact_denominator_factors,
                entries: exact_entries,
            },
        ))
    }
}

#[cfg(test)]
mod polynomial_rows_tests {
    use super::*;

    /// Two roots within `2^-100` of each other: unresolved at 80 bits.
    #[test]
    fn close_pole_roots_are_resolved_with_more_bits() -> Result<()> {
        let context = RunContext::default();
        let factor = parse!("(3*x-1)^2*2^200-5");
        let rows = PreparedRows::new(symbol!("x"), &[vec![Atom::one() / &factor]], &context)?;
        let p = Precision { bits: 80 };
        let coefficients =
            polynomial_coefficients(&factor.expand(), symbol!("x"), p, &Default::default())?;
        assert!(matches!(
            polynomial_roots(p, &coefficients, symbol!("x")),
            Err(Error::Numerical(_))
        ));
        let compiled = rows.compile(p, &Default::default(), &context)?;
        // Both roots round to the same number at 80 bits.
        assert_eq!(compiled.poles.len(), 1);
        assert!(p.close(&compiled.poles[0], &p.rational(&Rational::from((1, 3))), 20));
        let q = Precision { bits: 400 };
        let compiled = rows.compile(q, &Default::default(), &context)?;
        assert_eq!(compiled.poles.len(), 2);
        Ok(())
    }

    /// A factor with a parameter is known to the precision of the parameter's value
    /// only: its close roots are not resolved, whatever the number of bits.
    #[test]
    fn close_pole_roots_of_rounded_parameters_stay_unresolved() -> Result<()> {
        let context = RunContext::default();
        let x = symbol!("x");
        let p = Precision { bits: 80 };
        let values = ahash::HashMap::from_iter([(parse!("a"), p.rational(&(1, 3).into()))]);
        let failure = |text: &str| {
            let rows = PreparedRows::new(x, &[vec![parse!(text)]], &context).unwrap();
            match rows.compile(p, &values, &context) {
                Err(Error::Numerical(message)) => Some(message),
                Err(error) => panic!("{text}: {error}"),
                Ok(_) => None,
            }
        };
        // a = 1/3 rounded to 80 bits, and roots within 2^-98 of it.
        let factor = parse!("(x-a)^2*2^200-5").expand();
        let coefficients = polynomial_coefficients(&factor, x, p, &values)?;
        let Err(Error::Numerical(expected)) = polynomial_roots(p, &coefficients, x) else {
            panic!("resolved");
        };
        assert_eq!(failure("1/((x-a)^2*2^200-5)"), Some(expected));
        // A factor without the parameter is exact, next to others that have it.
        assert_eq!(failure("a/((3*x-1)^2*2^200-5)/(x-a)"), None);
        Ok(())
    }

    /// The first attempt decides where it succeeds: the same roots to the last bit.
    #[test]
    fn pole_roots_that_need_no_more_bits_are_unchanged() -> Result<()> {
        let context = RunContext::default();
        let x = symbol!("x");
        for bits in [80, 133, 200] {
            let p = Precision { bits };
            let values = ahash::HashMap::from_iter([(parse!("a"), p.rational(&(22, 7).into()))]);
            for text in [
                "3*x-1",
                "x^2+1",
                "x^5-x-1",
                "x^3-1000*x+3",
                "(x-1)*(x-2)*(x-3)*(x-4)+1/7",
                "x^2-a",
                "x^4+a*x^3-a^2*x+5",
            ] {
                let factor = parse!(text).expand();
                let coefficients = polynomial_coefficients(&factor, x, p, &values)?;
                let expected = polynomial_roots(p, &coefficients, x)?;
                let found = factor_roots(p, &factor, &coefficients, x, &values, &context)?;
                assert_eq!(found, expected, "{text} at {bits} bits");
            }
        }
        Ok(())
    }

    #[test]
    fn factored_rows_match_the_rows_of_the_expressions() -> Result<()> {
        let context = RunContext::default();
        let p = Precision::decimal(60)?;
        let x = symbol!("x");
        let variables = Arc::new(vec![
            PolyVariable::Symbol(x),
            PolyVariable::Symbol(crate::family::imaginary_parameter()),
        ]);
        let polynomial =
            |text: &str| -> ExactPolynomial { parse!(text).to_polynomial(&Z, variables.clone()) };
        // A reducible known polynomial with a content: 6 (x - 2) (x + 3)^2.
        let factors = [polynomial("6*(x-2)*(x+3)^2"), polynomial("x^2+1")];
        let value =
            |numerator: &str, constant: i64, denominator: &[(usize, usize)]| FactoredRational {
                numerator: polynomial(numerator),
                constant: Integer::from(constant),
                denominator: denominator.to_vec(),
            };
        let rows = [
            vec![
                value("x-7", 5, &[(0, 1)]),
                value("0", 1, &[]),
                value("3*x^4", 2, &[(0, 2), (1, 1)]),
            ],
            vec![value("1", 1, &[])],
        ];
        let mut seen = Default::default();
        let factored =
            PreparedRows::from_factored(x, &factors, &rows, &mut seen, &context)?.followed_by(
                PreparedRows::new_after(x, &[vec![parse!("1/(x+3)/(x+4)")]], &mut seen, &context)?,
            )?;
        let expressions = PreparedRows::new(
            x,
            &[
                vec![
                    parse!("(x-7)/(30*(x-2)*(x+3)^2)"),
                    parse!("0"),
                    parse!("3*x^4/(72*(x-2)^2*(x+3)^4*(x^2+1))"),
                ],
                vec![parse!("1")],
                vec![parse!("1/(x+3)/(x+4)")],
            ],
            &context,
        )?;
        let a = factored.compile(p, &Default::default(), &context)?;
        let b = expressions.compile(p, &Default::default(), &context)?;
        assert_eq!(a.poles.len(), b.poles.len());
        for pole in &b.poles {
            assert!(a.poles.iter().any(|other| p.close(other, pole, 40)));
        }
        assert_eq!(a.pole_polynomials.len(), b.pole_polynomials.len());
        for center in ["0.3", "-1.7"] {
            let center = p.parse(center, "0.4")?;
            for (a, b) in a.matrix.iter().flatten().zip(b.matrix.iter().flatten()) {
                let a = a.series(p, &center, 6)?;
                let b = b.series(p, &center, 6)?;
                assert!(a.iter().zip(&b).all(|(a, b)| p.close(a, b, 40)));
            }
            for (a, b) in a.polynomial_rows.iter().zip(&b.polynomial_rows) {
                assert_eq!(a.entries.len(), b.entries.len());
                for ((i, a_entry), (j, b_entry)) in a.entries.iter().zip(&b.entries) {
                    assert_eq!(i, j);
                    let quotient = |n: &[C], d: &[C]| {
                        p.div(
                            &shift_polynomial(p, n, &center, 0)[0],
                            &shift_polynomial(p, d, &center, 0)[0],
                        )
                    };
                    assert!(p.close(
                        &quotient(a_entry, &a.denominator),
                        &quotient(b_entry, &b.denominator),
                        40
                    ));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn rows_only_specialization_matches_full_compiler() -> Result<()> {
        let context = RunContext::default();
        let p = Precision::decimal(80)?;
        let rows = PreparedRows::new(
            symbol!("x"),
            &[vec![parse!("1/(1-x)"), parse!("x/(2-x)")]],
            &context,
        )?;
        let ordinary = rows.compile(p, &Default::default(), &context)?;
        let finite = rows.compile_polynomial_rows(p, &Default::default(), &context)?;
        for (actual, expected) in finite.iter().zip(&ordinary.polynomial_rows) {
            assert_eq!(actual.denominator, expected.denominator);
            assert_eq!(actual.entries, expected.entries);
        }
        Ok(())
    }

    #[test]
    fn rows_only_accepts_specialized_repeated_roots_and_keeps_domain_checks() -> Result<()> {
        let context = RunContext::default();
        let p = Precision::decimal(80)?;
        let values = ahash::HashMap::from_iter([(parse!("a"), p.zero())]);
        let rows = PreparedRows::new(symbol!("x"), &[vec![parse!("1/((1-x)^2+a)")]], &context)?;
        let finite = rows.compile_polynomial_rows(p, &values, &context)?;
        assert_eq!(finite[0].denominator, vec![p.i(1), p.i(-2), p.i(1)]);
        let undefined = PreparedRows::new(symbol!("x"), &[vec![parse!("1/(a*(1-x))")]], &context)?;
        assert!(matches!(
            undefined.compile_polynomial_rows(p, &values, &context),
            Err(Error::Numerical(_))
        ));
        context.cancellation.cancel();
        assert!(rows.compile_polynomial_rows(p, &values, &context).is_err());
        Ok(())
    }
}
