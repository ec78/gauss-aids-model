# Published QUAIDS and AIDS targets on `food.dta` (roadmap E3)

`poi_published_targets.json` holds numbers transcribed by hand from three
published Stata outputs on `../poi_food/food.dta` (N = 4,048, four goods).
All three fit the model with alpha0 = 5 fixed, homogeneity and symmetry
imposed, expenditure treated as exogenous, and the fourth share equation
dropped and recovered by adding-up. Decision O5 (no Stata licence) allows
these numbers: they are published tables, not our own Stata run. Claims
built on them should read "agrees with the published Poi (2002, 2008)
table", not "matches Stata".

| JSON key | Source | Where | Model, SE type |
| --- | --- | --- | --- |
| `poi2002_quaids_ml` | Poi (2002), *Stata Journal* 2(4): 403-410, st0029 | p. 408, `estimates display` table (22 parameters, all K equations); log likelihood 13093.487 on p. 407 (ml iterations 7-8); Wald test of all lambda = 0 on p. 409 (chi2(3) = 0.58, p = 0.9020) | QUAIDS, ML (`ml d0`); SEs from the numerical Hessian, K-th equation by the delta method |
| `poi2008_quaids_nlsur_ifgnls` | Poi (2008), *Stata Journal* 8(4): 554-556, st0029_1 | p. 555, `nlsur quaids ..., ifgnls` table (15 free parameters) and the equation header (RMSE, uncentered R-sq); the K-th equation `nlcom` output is "(output omitted)" on p. 556 | same QUAIDS, iterated FGNLS; SEs "outer product of gradients" (p. 556), i.e. nlsur's Gauss-Newton form |
| `stata_nlsur_example5_aids_ifgnls` | StataCorp, *Stata 19 Base Reference Manual*, [R] nlsur, Example 5 | pp. 15-18 of `rnlsur.pdf`; table on p. 18 (12 free parameters), `lincom` for alpha4 on p. 18, equation header on p. 17 | AIDS (lambda = 0), iterated FGNLS; nlsur default SEs |

Naming: `gammaIJ` with I >= J, as in Poi (2002)'s table (`gamma:21` etc.);
Poi (2008) and [R] nlsur print the same symmetric entries as `g12`, `g13`,
`g23` (and `g32` in nlsur Example 5). Each entry is `[estimate, SE]`.

## Transcription and checks

- PDFs read 2027-01-02 (not committed: the *Stata Journal* copyright
  statement forbids electronic copies on public sites; cite and quote
  individual numbers only, per `dev/experiments/e2_data_sourcing/SOURCING.md`
  section 1.3). Downloaded from
  `https://www.stata-journal.com/sjpdf.html?articlenum=st0029` (sha256
  `3ab5973013c864eb8426d710409c28e0da1ebf13eae5eaa278e1dd231982c7a8`),
  `...articlenum=st0029_1` (sha256
  `6a084c0294cce73ff192332a27547d7aea4b1b0317be3d54a9c5990dcdd54296`) and
  `https://www.stata.com/manuals/rnlsur.pdf` (sha256
  `39f729b658ee5c25657723bcb7d3635933ed2fa83320f21cdc5cfb3654147efc`).
- The JSON holds 115 result values: 100 estimates and SEs (the `coef`
  entries of the three tables), 12 equation statistics (RMSE and
  uncentered R-sq for three equations in two tables) and 3 scalars from
  Poi (2002) (log likelihood 13093.487, Wald chi2 0.58, p 0.9020). Degrees
  of freedom and page metadata are not counted.
- A script found 110 of the 112 estimates, SEs and equation statistics as
  literal tokens in a PyMuPDF text extraction of the same PDFs. The two
  `-.0000235` entries (lambda2 in Poi 2002 and Poi 2008) were found by
  eye, because Python prints them as `-2.35e-05`. The 3 scalars were
  checked separately by searching the Poi (2002) extraction for
  `13093.487`, `0.58` and `0.9020`; each occurs there. The E2 text extracts
  agree.
- Stata prints about 7 significant digits, so each point estimate carries
  a display rounding of up to 5e-8 (half a unit in the 7th decimal place).
- [R] nlsur's iteration log reports a parameter change of 2.18e-06 at its
  last FGNLS iteration. That is the size of the last step only; it does
  not measure the remaining estimation error. Poi (2002) prints alpha1 =
  .3136616 where Poi (2008) prints .3136617 for the same estimate, so the
  published last digit can depend on where Stata stopped.

## What reproduces, and to what precision

Reproduced by the independent Python replica in `../replica_quaids/`
(numbers from its pinned `replica_output.json`):

| Target | Point estimates, max abs diff | SEs, max abs diff | Other |
| --- | --- | --- | --- |
| Poi (2002) QUAIDS ML, 22 params | 5.50e-8 (alpha1) | 3.44e-7 (beta1), max relative 3.9e-5, with Hessian SEs | log L 13093.48744 vs 13093.487 (diff 4.4e-4, display is 3 decimals); Wald chi2 0.5757 vs 0.58, p 0.90197 vs 0.9020 |
| Poi (2008) QUAIDS ifgnls, 15 params | 5.49e-8 (beta1) | 4.3e-8 with Gauss-Newton SEs | RMSE diff 2.5e-8; uncentered R-sq diff 3.7e-5 (printed to 4 decimals) |
| [R] nlsur Example 5 AIDS, 13 params | 4.8e-8 | 4.7e-8 with Gauss-Newton SEs | RMSE diff 3.0e-8; R-sq diff 4.9e-5 |

**Measured bounds, stated separately (use these, not "display rounding",
when setting test tolerances):**

- **Coefficients: max abs diff 5.5e-8** over all three tables. This is
  slightly above the 5e-8 half-unit display rounding: alpha1 (Poi 2002,
  5.498e-8) and beta1 (Poi 2002 and 2008, 5.49e-8) exceed it. At the
  replica's converged optimum these two sit close to a rounding boundary
  (alpha1 = .31366165498), where Poi (2002) and Poi (2008) themselves
  print different last digits.
- **Gauss-Newton SEs: max abs diff 5e-8** (4.3e-8 for Poi 2008, 4.7e-8
  for nlsur Example 5).
- **Poi (2002) Hessian SEs: max abs diff 3.5e-7** (beta1, 3.44e-7, about
  seven half-units at seven decimal places; max relative diff 3.9e-5).
  These do not reproduce to display rounding. Repeating the replica's
  Hessian (central differences of an analytic score) at steps 1e-5, 1e-6
  and 1e-7 changes any SE by at most 2.12e-10 (lambda3), which is tiny
  next to the gap. Stata's `ml d0` numerical differentiation is a
  plausible explanation, but this comparison cannot isolate the cause.
  Compare SEs of this type with a relative tolerance of about 1e-4.
- The log likelihood (printed to 3 decimals) and the Wald statistic
  (2 decimals) reproduce to their printed precision.
- **Not reproducible as published:** Poi (2012), *Stata Journal* 12(3)
  (st0268), because its only table adds covariates drawn with Stata's
  random-number generator (SOURCING.md 1.4). The K-th equation of the Poi
  (2008) table is "(output omitted)"; its values are in Poi (2002).

## Licence and attribution

The numbers are quoted with attribution to the authors and the *Stata
Journal* / StataCorp LLC as above. `food.dta` terms: `../poi_food/SOURCE.md`.
