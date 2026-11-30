# Licence of the data in this directory

The files `one-loop.json`, `elliptic-sector.json` and `provenance.json` are data.
They are not part of the program, and its MIT licence does not apply to them. They
are licensed under the Creative Commons Attribution-ShareAlike 4.0 International
licence (CC BY-SA 4.0, SPDX identifier `CC-BY-SA-4.0`):

- summary: https://creativecommons.org/licenses/by-sa/4.0/
- legal code: https://creativecommons.org/licenses/by-sa/4.0/legalcode

They are provided as they are, without warranties of any kind; see section 5 of the
legal code.

## Attribution

- **Values of the master integrals** (`records`): adapted from the dataset
  "LINLO_pp_hj_boundary_conditions", V. Hirschi, UCLouvain Dataverse, version 1.0,
  2022, https://doi.org/10.14428/DVN/046TAO, licensed under CC BY-SA 4.0.
- **Differential equations** (`variables`, `masters`, `roots`, `matrices`): adapted
  from the sessions of the plugin `linlo_pp_hj`, the work of R. Bonciani,
  V. Del Duca, H. Frellesvig, M. Hidding, V. Hirschi, F. Moriello, G. Salvatori,
  G. Somogyi and F. Tramontano, https://arxiv.org/abs/2206.10490.

Please cite the dataset and arXiv:2206.10490 when you use these files.

## Changes

A few records and one subsystem were selected, the numbers were rounded, and the
format was changed. `README.md` states every step, and `provenance.json` names the
sources with their checksums. Adapted material must be shared under the same or a
compatible licence.

## What this does not cover

The code that reads these files is licensed under the MIT licence of this
repository. The sessions and the values were computed with DiffExp
(arXiv:2006.05510, GPL-3.0-or-later). That licence covers the program, not the
equations and numbers that it was applied to. No code of DiffExp or of the plugin
is included.
