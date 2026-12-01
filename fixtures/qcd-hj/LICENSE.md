# Licence of the data in this directory

The files `one-loop.json`, `elliptic-sector.json` and `provenance.json` are data:

- **differential equations** (`variables`, `masters`, `roots`, `matrices`) of the
  master integrals of Higgs plus jet, from the sessions of the plugin `linlo_pp_hj`;
- **values of the master integrals** (`records`), from the dataset
  "LINLO_pp_hj_boundary_conditions", UCLouvain Dataverse, version 1.0, 2022,
  https://doi.org/10.14428/DVN/046TAO.

Their author grants both under the BSD Zero Clause License (SPDX identifier `0BSD`).
The dataset has another licence on Dataverse; for the values in these files its author
grants this one.

> Copyright (C) 2022 V. Hirschi
>
> Permission to use, copy, modify, and/or distribute this software for any purpose
> with or without fee is hereby granted.
>
> THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES WITH REGARD
> TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS. IN
> NO EVENT SHALL THE AUTHOR BE LIABLE FOR ANY SPECIAL, DIRECT, INDIRECT, OR
> CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR
> PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION,
> ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.

In this licence, "software" means these files.

## Citation

As a courtesy, and not as a condition of the licence, please cite when you use these
files

- the dataset "LINLO_pp_hj_boundary_conditions", V. Hirschi, UCLouvain Dataverse,
  version 1.0, 2022, https://doi.org/10.14428/DVN/046TAO;
- R. Bonciani, V. Del Duca, H. Frellesvig, M. Hidding, V. Hirschi, F. Moriello,
  G. Salvatori, G. Somogyi and F. Tramontano, https://arxiv.org/abs/2206.10490.

## Changes

A few records and one subsystem were selected, the numbers were rounded, and the
format was changed. `README.md` states every step, and `provenance.json` names the
sources with their checksums.

## What this does not cover

The code that reads these files is licensed under the MIT licence of this
repository. The sessions and the values were computed with DiffExp
(arXiv:2006.05510, GPL-3.0-or-later). That licence covers the program, not the
equations and numbers that it was applied to. No code of DiffExp or of the plugin
is included.
