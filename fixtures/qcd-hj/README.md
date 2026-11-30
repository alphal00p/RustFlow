# Higgs+jet systems of the massive-quark loop

Differential equations and values of the master integrals of the QCD amplitudes
for Higgs plus jet with a massive quark loop (arXiv:2206.10490), as test data for
transports of systems that are not in canonical form.

`one-loop.json` is the complete one-loop system (14 masters, canonical up to the
choice of roots). `elliptic-sector.json` is the closure of one row of the
two-loop system under its couplings: 42 masters, eight square roots, an
elliptic block of two masters and one component with its own `A_0`. The full
two-loop system, with 447 masters, 35 roots and twelve elliptic blocks, is too
large for this repository; the ignored test
`the_complete_two_loop_system_reproduces_its_records` reads it from a file in
the same format.

## Licence

The data of this directory, equations and values, are licensed under the BSD Zero
Clause License (0BSD), separately from the code (MIT): see [LICENSE.md](LICENSE.md).
As a courtesy, please cite the dataset
[doi:10.14428/DVN/046TAO](https://doi.org/10.14428/DVN/046TAO) and
[arXiv:2206.10490](https://arxiv.org/abs/2206.10490) when you use them.

## Format

- `variables`: `pp4 = mH^2 / m^2`, and `s` and `t` in units of the squared loop
  mass `m^2`;
- `masters`: their names `[family, number, permutation]` in the plugin;
- `roots`: name and radicand of every registered square root. All roots are on
  their principal sheet (`+i0`) at every record and along the tested segments;
- `matrices[v][k]`: the entries `[row, column, expression]` of the coefficient of
  `epsilon^k` in the derivative with respect to `v`, counted from zero, in
  Symbolica's input syntax;
- `records`: values of the masters at grid points, `values[k][i]` the coefficient
  of `epsilon^k` of master `i` as decimal strings `[real, imaginary]` of 45 digits.
  The names are `mass-energy-angle`: the loop mass, `sqrt(s)` in GeV for
  `mH = 125 GeV` and the angular index `j` of `z = (7 + 66 j) / 1400`,
  `t = -z (s - mH^2)`. The squared masses are `359375/12 GeV^2` (`top`) and
  `441/25 GeV^2` (`bottom`). The grid is consistent with itself to 25 to 45 digits;
  this is a statement about its data, not an input of any error estimate.

## Provenance and conversion

[provenance.json](provenance.json) names every source with its checksums.

**Values.** The source is the dataset "LINLO_pp_hj_boundary_conditions", V. Hirschi,
UCLouvain Dataverse, version 1.0 (2022), doi:10.14428/DVN/046TAO. The records are the
files `1LCombined/DataPoints/<hash>.m` (one loop) and `2LCombined/DataPoints/<hash>.m`
(two loops) of its archives, 17 points of 83,600 each. A file holds the exact
rational coordinates, a table of the values (a row for every master, a column for
every power `epsilon^0` to `epsilon^5`) and a table of error estimates. Converted were

1. the coordinates, unchanged, as strings;
2. the table of values: the precision marks of the numbers were dropped, `*^` became
   the decimal exponent, real and imaginary parts were separated, and every part was
   rounded to 45 significant digits (half to even); exact zeros are `0`. The table
   was transposed to `values[k][i]`;
3. in `elliptic-sector.json` only the rows of its 42 masters.

The error estimates were not used.

**Equations.** The source is the matrices of the DiffExp sessions `1L.mx` and `2L.mx`
of the plugin `linlo_pp_hj` (arXiv:2206.10490), the expressions
``DiffExp`Private`ExpansionMatrices``: `A_v^(k)` in
`dI/dv = sum_k epsilon^k A_v^(k) I` for `v = pp4, s, t` and `k = 0, ..., 5`. They
were exported once as text with the Wolfram Language (15.0.1, DiffExp 1.0.8). The
export was read back and is identical (`SameQ`) to the matrices of the sessions, and
the entries agree with them at random rational points. Converted were

1. every nonzero entry to Symbolica's input syntax with exact rational constants, `𝑖`
   for the imaginary unit and `r_n^j` for a half-integer power `R_n^(j/2)` of a
   radicand. Different radicands were never merged, and nothing was simplified;
2. in `elliptic-sector.json`: the row of master 206 of the 447 (counted from zero) and
   every row that it depends on, directly or indirectly, for any variable and any
   power of epsilon. The 42 rows and columns were renumbered in their order. Roots
   that no remaining entry contains and empty matrices of the highest powers of
   epsilon were dropped. `one-loop.json` has all 14 masters.

The values and equations were checked against each other: the tests of this
repository transport records to other ones with two independent routes.
