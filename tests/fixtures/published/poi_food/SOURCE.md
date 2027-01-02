# `food.dta`: source and terms

**Data.** Household food expenditure from the 1987-1988 Nationwide Food
Consumption Survey of the United States Department of Agriculture,
4,048 households, four food groups: meats; fruits and vegetables; breads
and cereals; miscellaneous. Variables: `w1`-`w4` (budget shares),
`p1`-`p4` (prices), `lnp1`-`lnp4` (log prices), `expfd` (total food
expenditure), `lnexp` (log of `expfd`). No demographics, no instruments.
Zero shares: `w1` 9, `w2` 19, `w3` 52, `w4` 1.

**Provenance note.** The file's own embedded note says "Data from Deaton,
A. S., and J. Muellbauer. 1980". That is wrong for a household
cross-section. Poi (2002, p. 405) identifies the data as the USDA
1987-1988 Nationwide Food Consumption Survey, and that is the attribution
used here.

**Immediate source.** StataCorp's manual dataset, the file Stata loads
with `webuse food`. Downloaded unchanged (byte-for-byte) from
<https://www.stata-press.com/data/r19/food.dta>.

- sha256: `fa393d6c90c9468a344434a1ce7edadf39dd238923fc29231726beb0d684e6e4`
  (recorded in E2 on 2026-12-31 and re-checked on download)
- The older copy at `https://www.stata-press.com/data/r12/food.dta` (sha256
  `8e811703c0a95e5a2713ff5f56b868d814545e770d95b952302e220c8060a147`) uses
  an older `.dta` format but has identical values.

**Citation.**

- StataCorp LLC. `food.dta` (Stata Press manual dataset, "Four food
  groups"). College Station, TX: Stata Press.
  <https://www.stata-press.com/data/r19/food.dta>.
- Poi, B. P. (2002). From the help desk: Demand system estimation. *Stata
  Journal* 2(4): 403-410.
- Poi, B. P. (2008). Demand-system estimation: Update. *Stata Journal*
  8(4): 554-556.
- Poi, B. P. (2012). Easy demand-system estimation with quaids. *Stata
  Journal* 12(3): 433-446. doi:10.1177/1536867X1201200306.

**Terms (the reading the owner accepted, 2026-12-31).** StataCorp
publishes no dataset-specific licence for `webuse` datasets. The
stata.com terms of use (<https://www.stata.com/terms-of-use/>) grant
permission "to use, copy, and distribute documents delivered from this
World Wide Web server", provided the copies are for informational purposes
only, are not used in advertising, and keep the copyright notice. They
also bar deriving data "for commercial sale or use". The Stata Journal
copyright statement allows its supporting files, datasets included, to be
copied with attribution to the author and the *Stata Journal*. This file
is not one of the st0268 supporting files, but it is the dataset those
articles use. The owner decided (E2 decision 1) to commit the file on that
reading. Conditions:

- non-commercial, informational use: validation and replication only;
- attribution to StataCorp and Poi (2002, 2008, 2012), as above;
- StataCorp LLC copyright notice: the file remains copyright StataCorp LLC;
- no modification: the file is committed byte-for-byte as downloaded.

If StataCorp objects, remove the file and switch E3 to fetching it at run
time against the sha256 above.

**Published reference numbers on this file** (the E3 targets,
reproduced by the E3 Python replica in `../replica_quaids/`; measured
precision in `../poi_quaids/README.md`, "What reproduces, and to what
precision"):

- Poi (2002, p. 408): QUAIDS by ML, alpha0 = 5. Final log likelihood
  13093.487.
- Poi (2008, p. 555): the same QUAIDS by `nlsur ... ifgnls`, alpha0 = 5.
  Same point estimates as Poi (2002); SEs from OPG.
- Stata [R] nlsur, Example 5: AIDS (translog index, alpha0 = 5,
  homogeneity and symmetry) by `ifgnls`.
- Poi (2012) is **not** a target. Its only table adds two covariates drawn
  with Stata's random-number generator, which cannot be reproduced without
  Stata.

See `dev/experiments/e2_data_sourcing/SOURCING.md` for the full sourcing
and licence research. **Used by:** the E3 references in
`../poi_quaids/` (published targets), `../replica_quaids/` (independent
Python replica) and `../micEconAids/` (R `micEconAids` runs).
