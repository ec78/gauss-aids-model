# E2: real-data sourcing with a licence check

Roadmap stage E2 (`dev/ROADMAP.md` workstream E; decision O5, no Stata
licence). Research memo only: no GAUSS was run and no third-party data
file is committed. Researched 2026-12-31 against base `master` 9ab6b83
(0.7.0).

**Method.** Each source page was read directly where it allowed automated
access. Where a host refused (openICPSR, ZBW Journal Data Archive, SAGE,
AgEcon Search all returned 403 or a bot wall), the memo says so and uses
the next best primary source (DataCite DOI metadata, the author's own
site, the archived CRAN package). The public Stata Press datasets and the
archived R `easi` tarball were downloaded to a scratch directory outside
the repo (`C:\tmp`), only to confirm dimensions, variable names and
embedded provenance notes. Nothing below is from memory unless marked
**unverified**.

**What "redistribution" means here.** (a) download and use locally;
(b) commit the file or a derived subset to this public MIT-licensed repo;
(c) publish reference estimates computed from it (in tests, docs,
CHANGELOG). The Blanciforti86 precedent (`tests/fixtures/published/SOURCE.md`)
was committed only after explicit owner approval. The same applies here.

---

## 1. Poi (2002, 2008, 2012) example data: Stata `food.dta`

### 1.1 What and where

- **Dataset.** Stata's manual dataset `food.dta`, loaded in every Poi
  article by `webuse food`. Direct download, no registration:
  `https://www.stata-press.com/data/r19/food.dta` (also `.../r12/food.dta`;
  the two files differ in format version but have identical values,
  checked).
  - sha256 (r19): `fa393d6c90c9468a344434a1ce7edadf39dd238923fc29231726beb0d684e6e4`
  - sha256 (r12): `8e811703c0a95e5a2713ff5f56b868d814545e770d95b952302e220c8060a147`
- **Content (checked on the downloaded file).** 4,048 households, 14
  variables: `w1`-`w4` (shares), `p1`-`p4` (prices), `lnp1`-`lnp4`,
  `expfd` (total food expenditure, 10.0 to 339.4), `lnexp`. Four goods:
  meats, fruits and vegetables, breads and cereals, miscellaneous. Zero
  shares: `w1` 9, `w2` 19, `w3` 52, `w4` 1. **No demographics, no
  instruments.** Prices are household-level (unit-value-like) and vary
  across households.
- **Provenance.** Poi (2002, p. 405): "data from the 1987-1988
  Nationwide Food Consumption Survey conducted by the United States
  Department of Agriculture ... The sample used here consists of 4,048
  households." The `.dta` file's own embedded note says instead "Data from
  Deaton, A. S., and J. Muellbauer. 1980", which cannot be right for a
  4,048-household cross-section (Deaton-Muellbauer 1980 is UK aggregate
  time series). The note looks like a copy error; Poi's text is the
  better source.
- **Sibling dataset `food_consumption.dta`** (used by Stata 18/19
  `demandsys`): `https://www.stata-press.com/data/r19/food_consumption.dta`,
  sha256 `547c3f60c8eb764dce4df5875d3f5d55c14f0308b058d71ef29625baed828e85`.
  4,160 households, 5 goods (dairy added), shares, prices, `expfd`, and
  **real demographics** `n_kids`, `n_adults`. Embedded note: "Source:
  1987/1988 Nationwide Food Consumption Survey", categories from Poi's
  2002 thesis. Zero shares in every good (60/10/24/58/96).

### 1.2 Licence / terms

- **No dataset-specific licence is published** for `webuse` datasets.
  The Stata Press data page (`https://www.stata-press.com/data/`) gives
  none; it links only to a site-wide terms page.
- **stata.com terms of use** (`https://www.stata.com/terms-of-use/`):
  "Permission to use, copy, and distribute documents delivered from this
  World Wide Web server is hereby granted, provided" they are used "for
  informational purposes only", not in advertising, and with the
  copyright notice. Also: "You may not develop or derive for commercial
  sale or use any data in machine-readable or other form". It does not say
  whether a `.dta` counts as a "document".
- **Stata Journal copyright statement** (printed in every SJ issue,
  `https://www.stata-journal.com/terms-of-use/`): "the contents of the
  supporting files (programs, datasets, and help files) may be copied or
  reproduced by any means whatsoever, in whole or in part, as long as any
  copy or reproduction includes attribution to both (1) the author and (2)
  the Stata Journal." **But `food.dta` is not an SJ supporting file**: the
  st0268 package manifest (`http://www.stata-journal.com/software/sj12-3/st0268.pkg`)
  lists only `.ado`, `.mata`, `.mlib`, `.sthlp` and `ex1-4.do`. The
  dataset comes from Stata Press, so this permissive clause does not
  clearly cover it.
- **Underlying data**: a USDA survey. US federal works are generally
  public domain, but the cleaned, aggregated file was made by StataCorp,
  and its own status is what matters for redistribution.

| Question | Answer |
| --- | --- |
| (a) download and use locally | **Yes.** It is publicly served for exactly this use. |
| (b) commit file or subset to public repo | **Unclear.** No explicit grant covers Stata Press datasets. The stata.com terms allow copying "documents" for informational, non-commercial use with notice, but do not mention data files. |
| (c) publish reference estimates | **Very likely yes.** The estimates are our own computed results. Poi's numbers are already published, and we would cite them, not copy the data. |

### 1.3 Published reference numbers on this data

| Source | Model | Data | Reproducible without Stata? |
| --- | --- | --- | --- |
| Stata **[R] nlsur**, Example 5 (`https://www.stata.com/manuals/rnlsur.pdf`) | **AIDS**, translog index, alpha0 = 5 fixed, homogeneity + symmetry, `ifgnls` (iterated FGNLS) | `food.dta`, N = 4,048, 4 goods | **Yes.** Full coefficient table with SEs, e.g. `a1` .3163958 (.0073871), `b1` .0161044 (.0034153), `g11` .1215838 (.0057186). |
| **Poi (2002)**, SJ 2(4): 403-410, st0029 (free PDF via `https://www.stata-journal.com/sjpdf.html?articlenum=st0029`) | **QUAIDS**, alpha0 = 5 (`global A_NOT = 5`), ML (`ml d0`) | `food.dta` | **Yes.** Point estimates and SEs on p. 408, e.g. alpha_1 .3136616 (.0087845), alpha_2 .2712567 (.0067258); final log likelihood **13093.487**. |
| **Poi (2008)**, SJ 8(4): 554-556, st0029_1 (free PDF, `...articlenum=st0029_1`) | **QUAIDS**, same model by `nlsur ... ifgnls` | `food.dta` | **Yes.** Full table: `a1` .3136617 (.008671), `b1` .0099745 (.0107581), `g11` .1214999 (.0057199), `l1` -.0025218 (.0041982), etc. Text: "These point estimates match those in Poi (2002, 408)". The SEs differ slightly (Hessian vs OPG). |
| **Poi (2012)**, SJ 12(3): 433-446, st0268 | QUAIDS, alpha0 = 10, **with demographics `nkids`, `rural`** | `food.dta` plus two **randomly generated** covariates | **No, not as published (blocker).** See 1.4. |
| Stata **[R] demandsys** (Stata 19 manual, `https://www.stata.com/manuals/rdemandsys.pdf`) | AIDS, QUAIDS (+ generalized, translog, LES, ...) with **demographic scaling** on real demographics; alpha0 = ln(min expfd) = 1.615 | `food_consumption.dta`, N = 4,160, 5 goods | **Yes, in principle.** QUAIDS with scaling shows expenditure elasticities only (`nocoeftable`), e.g. dairy .8918188 (.0176252). The coefficient table is not printed for that fit. It is the only published reference found for C3-style demographic scaling on real demographics. |

Copyright note: the SJ articles may be copied in print with attribution,
but "Written permission must be obtained from StataCorp if you wish to make
electronic copies of the insertions", which "precludes placing electronic copies
of the Stata Journal, in whole or in part, on publicly accessible websites"
(SJ copyright statement). **Cite and quote individual
numbers; do not commit the article PDFs.** The PDFs were reachable
through `stata-journal.com/sjpdf.html` during this research.

### 1.4 Blockers and caveats for E3

1. **Poi (2012)'s only fitted table cannot be reproduced without Stata.**
   `ex1.do` does `set seed 1; generate nkids = int(runiform()*4);
   generate rural = (runiform() > 0.7)`. Poi's text says "our rural
   variable was randomly generated". The draws came from Stata 12's
   `runiform()`. Reproducing them would need Stata's own generator and
   seeding (**unverified** here: Stata 14 changed the default generator,
   so even a current Stata may need `set rng kiss32` or `version 12`).
   Re-implementing Stata's KISS seeding outside Stata is possible in
   principle but unverified and not recommended. **Recommendation:** use
   Poi (2002)/(2008) as the QUAIDS reference instead. It is the same data
   and the same QUAIDS, with no demographics. The ROADMAP's E2/E3 wording
   says "Poi (2012)" and should say "Poi (2002, 2008)" for the numeric
   reference.
2. **Model match.** Poi 2002/2008 and [R] nlsur are exogenous-expenditure
   FGNLS/ML with fixed alpha0 = 5. A like-for-like comparison needs the
   library's exogenous mode (D-C2) with alpha0 = 5. ROADMAP already lists
   E3's dependency on D-C2. Check the parameter convention too: Poi's
   `lambda` and `b(p)` normalisation, and the parameters reported for
   K-1 equations versus recovered by adding-up.
3. **Zero shares** (81 zero share cells across 4,048 households). Poi
   simply includes them; the comparison must too. Do not apply
   `quaidsZeroFit()`.
4. **The QUAIDS reference is from Stata output.** The published numbers
   were produced by Stata, which O5 allows (published tables, not our own
   Stata run). Claims should read "agrees with the published Poi (2002,
   2008) table", not "matches Stata".
5. `demandsys` scaling uses alpha0 = 1.615 and Stata's own scaling
   parametrisation. The library has no demographic-scaling estimator yet
   (C3), so this reference is for later.

---

## 2. Lewbel and Pendakur (2009) EASI data, and the JAE 2021 replication

### 2.1 What and where

- **Paper.** Lewbel, A. and K. Pendakur (2009), "Tricks with Hicks: The
  EASI Demand System", *AER* 99(3): 827-863, doi 10.1257/aer.99.3.827. The
  AEA article page (`https://www.aeaweb.org/articles?id=10.1257/aer.99.3.827`)
  links its replication package as doi 10.3886/E113307V1 (openICPSR
  project 113307).
- **openICPSR 113307** (`https://www.openicpsr.org/openicpsr/project/113307`):
  **pages refused automated access (HTTP 403)**, so the file list and
  licence could not be read. The search-engine snippet says the deposit
  "contains two small text files" and that ICPSR distributes it as
  deposited. DataCite metadata for the DOI (`https://api.datacite.org/dois/10.3886/E113307V1`)
  carries **no `rightsList`** (no licence recorded). openICPSR downloads
  normally require a free account and acceptance of the repository's
  terms (**unverified** for this project: page not readable). The AEA
  FAQ (`https://www.aeaweb.org/journals/data/faq`) says the depositor
  chooses the licence, with CC BY 4.0 suggested, and that "Authors retain
  the copyright to their own data and code and convey any permissions or
  restrictions imposed on secondary data". For a 2009 package migrated
  into openICPSR, the licence actually attached is **unknown**.
- **Same data, other copies.**
  - Pendakur's Stata code (`https://www.sfu.ca/~pendakur/`, e.g.
    `iterated_3sls_with_pz,py,zy.do`) loads `hixdata.dta`, "from the AER
    data archive". Its own note: running it on that file gives results
    "similar to but not identical" to the paper, "because the paper uses
    more complicated instruments". It also says "reported standard errors
    are wrong for iterated estimates".
  - The archived R package **`easi` 0.2** (`https://cran.r-project.org/src/contrib/Archive/easi/`,
    removed from CRAN 2014-08-22; `License: GPL (>= 2.0)`) bundles
    `data/hixdata.rda`. Checked: **4,847 x 26**. 9 budget shares
    (`sfoodh sfoodr srent soper sfurn scloth stranop srecr spers`),
    9 log prices, `log_y` (log total expenditure), 5 demographics (`age`
    minus 40, `hsex`, `carown`, `time`, `tran`) and `wgt`. 920 zero share
    cells. tarball sha256 `439850298390931fd421477331e9c9147bd53c9f860b8ffb5403ca18578f6c4f`.
- **Provenance** (paper, WP version `https://www.sfu.ca/~pendakur/hixtrix35.pdf`, Section 6):
  "public use sources: (1) the Family Expenditure Surveys 1969 ... 1996;
  (2) the Surveys of Household Spending 1997, 1998 and 1999; and (3)
  Browning and Thomas (1999), with updates and extensions to rental
  prices from Pendakur (2002)". These are Statistics Canada public-use
  microdata files plus prices from an **unpublished working paper**. 12
  years x 4 regions give 48 price vectors. The sample: rental-tenure
  single-member households aged 25-64 in cities of 30,000 or more,
  English Canada only.
- **Instruments.** No separate instrument variables are shipped. The
  paper builds instruments from the data (prices, demographics, and
  `x - p'w̄`-type constructions). Pendakur's `.do` files show the simpler
  version.
- **JAE 2021 replication.** Ramírez-Hassan, A. (2021), "Bayesian
  estimation of the exact affine Stone index demand system: Replicating
  the Lewbel and Pendakur (2009) results", *JAE* 36(4): 484-491, doi
  10.1002/jae.2814. Its data archive is doi 10.15456/jae.2022327.0717145971
  (ZBW Journal Data Archive). **DataCite records the licence as
  "Creative Commons Attribution 4.0 International"** (`cc-by-4.0`).
  The ZBW landing page is behind bot protection, so the file list could
  not be read. Search snippets show at least `BayesianEASI.R`. Whether
  the package re-ships `hixdata` is **unverified**.

### 2.2 Licence / terms

| Question | Answer |
| --- | --- |
| (a) download and use locally | **Yes**, under the openICPSR/AEA terms (account likely needed) or from the `easi` 0.2 tarball or the JAE archive. |
| (b) commit file or subset to public repo | **Unclear, lean no.** openICPSR shows no licence. The GPL label on `easi` is the R package authors' licence, and they could not relicense Statistics Canada-derived microdata or the Browning-Thomas price series. The JAE archive's CC BY 4.0 has the same problem for any re-shipped data, and whether it contains the data is not confirmed. The Statistics Canada PUMF terms for the 1969-1999 files were not researched in depth. |
| (c) publish reference estimates | **Very likely yes.** They would be our own results, and the published tables would be cited. |

### 2.3 Published reference numbers

- **Lewbel-Pendakur (2009)**: Table 1 (data descriptives: exactly
  reproducible, a good data-integrity check), Table 2 (Wald/J tests),
  Table 3 (variation of `y` components), Table 4 (compensated price
  effects and semi-elasticities at the reference type, with SEs). Model:
  **EASI** (approximate EASI by SUR; exact EASI by nonlinear 3SLS). The
  WP version was read; the published AER tables should be checked against
  it before use.
- **Ramírez-Hassan (2021)**: Bayesian EASI against Lewbel-Pendakur's
  iterated linear 3SLS, reporting "no statistically significant
  differences in point estimates". It gives a second, open-source (R)
  set of EASI numbers.
- **R `easi` 0.2**: an open-source EASI implementation (SUR/3SLS via
  `systemfit`). It is archived, so it may not install on R 4.5 without
  repair (**unverified**).

### 2.4 Blockers and caveats

1. **The library has no EASI estimator** (roadmap C7, not started). This
   dataset serves C7 only, not current AIDS/QUAIDS validation.
2. The authors say exact replication needs their "more complicated
   instruments", and the fully nonlinear version is "available on request"
   in TSP. Exact agreement with Table 4 is not guaranteed even with
   perfect code. Use iterated linear 3SLS, as in the `.do` files and
   Ramírez-Hassan, as the reproducible target.
3. Redistribution is unclear (2.2b). Keep it local only or behind a fetch
   script, or have the owner write to the authors or openICPSR for
   permission.
4. openICPSR blocks automated download. A fetch script would have to use
   the `easi` 0.2 CRAN archive tarball (stable URL, sha256 above) as its
   source. That source is in the open, but it is a third party's
   re-packaging.

---

## 3. Household expenditure survey with prices or unit values

Requirements for AIDS/QUAIDS: household-level shares and total
expenditure, plus price variation from unit values (quantity and value)
or regional price indices, and preferably demographics and income (an
expenditure instrument).

### 3.1 Recommended: Mexico ENIGH (INEGI)

- **What.** Encuesta Nacional de Ingresos y Gastos de los Hogares, a
  biennial national household income and expenditure survey (new series
  2016 onward; 2022 and 2024 rounds exist). Landing page
  `https://www.inegi.org.mx/programas/enigh/nc/2022/`. The page is
  rendered by JavaScript, so the download section could not be read by
  fetch. INEGI microdata are normally a direct download with no
  registration (**unverified** for 2022).
- **Variables.** The file descriptor for ENIGH 2020
  (`https://inegi.org.mx/contenidos/programas/enigh/nc/2020/doc/enigh2020_ns_descriptor_archivos_fd.pdf`,
  read) shows table **`GASTOSHOGAR`** (household monetary and non-monetary
  expenditure) with item-level `clave`, `cantidad` ("Cantidad de artículos
  o servicios"), `costo`, `frecuencia` and purchase place. That allows
  **unit values** (`costo/cantidad`) for food items. `CONCENTRADOHOGAR`
  gives total expenditure and income (income is a natural instrument for
  expenditure), and `HOGARES`/`POBLACION` give demographics, with
  geography down to state/locality size. The 2022 descriptor was not
  read, so the same layout is assumed. Sample size per round (on the
  order of 90,000 households) is **unverified**.
- **Licence** (`https://www.inegi.org.mx/inegi/terminos.html`, read):
  "Términos de Libre Uso de la Información del INEGI". The user "Puede
  hacer y distribuir copias de la información, sin alterar ni suprimir sus
  metadatos", "Puede adaptar y reordenar la información", "Puede extraer
  total o parcialmente la información", and may use it commercially.
  Conditions: credit INEGI ("Fuente: INEGI, <producto>"), tell users what
  was transformed, and do not imply INEGI endorsement.
  - (a) yes; (b) **yes**, a derived subset may be committed with
    attribution and a transformation note; (c) yes.
- **Reference numbers.** No canonical published QUAIDS table with
  shareable code on ENIGH was identified in this pass (many applied papers
  use ENIGH, but none was checked). Its E3 value is as a **real-data
  holdout** (ROADMAP U8): estimates cross-checked against R `micEconAids`
  (AIDS) and the independent QUAIDS replica on the same committed subset.
  It does not supply a third-party published table.
- **Caveats.** Unit values need cleaning (quality effects, item units,
  outliers; the "unit values" item is out of ROADMAP scope, so only a
  simple, documented aggregation would be used). Many zero shares at
  item level. Survey weights (`factor`). Spanish documentation.

### 3.2 Alternative: US BLS Consumer Expenditure Survey PUMD

- `https://www.bls.gov/cex/pumd.htm`: SAS, Stata and CSV zips, direct
  links, no registration step seen. BLS: "everything that we publish ...
  is in the public domain", with a request to cite BLS
  (`https://www.bls.gov/bls/linksite.htm`). (a)/(b)/(c) **yes**.
- **No quantities or prices** appear in the PUMD descriptions read
  (expenditures, income, demographics). Prices would have to be merged
  from regional CPI series, which are also BLS and public domain. That
  gives little price variation (region x time), the usual weak point for
  AIDS on CE data. A good fallback if a licence-clean, US, committable
  subset matters more than price variation.

### 3.3 Considered and not recommended

- **UK Living Costs and Food Survey** (UK Data Service): the service's
  terms say "Any other use, including commercial use or redistribution,
  requires permission from the UK Data Service". (b) **no**.
- World Bank LSMS and similar: typically registration plus a
  no-redistribution clause (not checked in detail here; same class as
  the UK LCF).

---

## 4. Summary table

| Dataset | Licence summary | Redistribution allowed | Recommended handling | Recommendation |
| --- | --- | --- | --- | --- |
| Stata `food.dta` (Poi 2002/2008/2012; [R] nlsur), 4,048 hh, 4 goods, USDA NFCS 1987-88 | No dataset-specific licence. stata.com terms allow copying "documents" for informational, non-commercial use with notice; SJ's permissive clause covers SJ supporting files, and this file is not one | **Unclear** | **Fetch script** (download from stata-press.com at test time, verify the sha256 above); commit the script, the sha256 and the reference numbers only | **Approve** as the E3 QUAIDS reference via Poi (2002)/(2008) and the AIDS reference via [R] nlsur. Do not use the Poi (2012) table (random covariates). |
| Stata `food_consumption.dta` ([R] demandsys), 4,160 hh, 5 goods, real demographics | Same as above | **Unclear** | **Fetch script**, as above | **Approve as optional**, for later C3 (demographic scaling) only |
| Lewbel-Pendakur 2009 `hixdata` (openICPSR 113307; also `easi` 0.2 on the CRAN archive), 4,847 obs, 9 goods, Statistics Canada FAMEX/SHS | openICPSR licence not visible (no rights in DataCite); `easi` labelled GPL ≥ 2 but the data are Statistics Canada-derived plus unpublished prices | **Unclear (lean no)** | **Local only**, or a fetch script from the CRAN archive tarball once the owner accepts that source | **Defer** until C7 (EASI) is scheduled. Approve local use now if wanted. |
| Ramírez-Hassan (2021) JAE archive, doi 10.15456/jae.2022327.0717145971 | CC BY 4.0 (DataCite) for the deposit. Whether it re-ships the data is unknown, and CC BY cannot cure upstream restrictions | **Unclear** for the data, **yes** for the R code with attribution | **Local only** (reference R code and numbers) | **Defer** with C7 |
| Mexico ENIGH (INEGI) | INEGI Términos de Libre Uso: copy, redistribute, adapt, commercial use, with attribution and a transformation note | **Yes** | **Commit** a small derived subset (e.g. one round, a few food groups, unit values) with a `SOURCE.md`, plus the script that derives it from the INEGI files | **Approve** as the real-data holdout (U8) |
| US BLS CE PUMD (+ CPI) | US public domain, cite BLS | **Yes** | **Commit** a derived subset if chosen | **Alternative** to ENIGH (weak price variation) |

## 5. Blockers for E3

1. Poi (2012)'s demographic QUAIDS table needs Stata's RNG draws, so it
   **cannot** be reproduced. Switch the QUAIDS reference to Poi (2002)/(2008).
   Same data, no demographics, full tables, alpha0 = 5.
2. E3's like-for-like comparisons need D-C2's exogenous-expenditure mode
   and an alpha0 = 5 setting (already a stated dependency).
3. Redistribution of `food.dta` is unclear, so E3's test must download
   at run time (network dependency in a test; self-hosted CI only) or be
   a manual reference script like the existing R/Python scripts. It must
   not be a committed fixture unless the owner accepts the risk or
   StataCorp grants permission.
4. EASI references need the C7 estimator, which does not exist yet.

## 6. Questions for the owner

1. **`food.dta` handling:** (i) fetch-at-run-time only (recommended);
   (ii) commit it with attribution on the reading that the stata.com terms
   permit informational copying; or (iii) email StataCorp for written
   permission first?
2. **QUAIDS reference:** accept switching E3's QUAIDS reference from
   Poi (2012) to Poi (2002)/(2008), and updating the ROADMAP E2/E3 wording?
3. **Household survey:** approve ENIGH (committed derived subset) as the
   real-data holdout, or prefer BLS CE (public domain, weaker prices), or
   both?
4. **EASI data:** defer until C7, or approve local-only use now? Should
   anyone contact Lewbel/Pendakur or openICPSR about redistribution
   terms?
5. **`food_consumption.dta`:** record it now as the future C3
   demographic-scaling reference ([R] demandsys)?

## 7. Owner decisions (2026-12-31)

1. **`food.dta`: commit it with attribution.** It is committed unchanged
   at `tests/fixtures/published/poi_food/food.dta` (sha256
   `fa393d6c90c9468a344434a1ce7edadf39dd238923fc29231726beb0d684e6e4`,
   from `https://www.stata-press.com/data/r19/food.dta`). The file is
   accepted under the stata.com terms (informational, non-commercial use,
   copyright notice kept) and attributed to StataCorp and Poi (2002, 2008,
   2012). `poi_food/SOURCE.md` records the origin, terms and citations.
2. **E3's QUAIDS reference is Poi (2002)/(2008), not Poi (2012).** Poi
   (2012)'s table depends on covariates drawn with Stata's random-number
   generator. `dev/ROADMAP.md` (workstream D, validation without Stata,
   and E2/E3) is updated to match.
3. **Household survey: Mexico ENIGH (INEGI)** is the real-data holdout.
   Fetching it and deriving a committed subset is E3 work, not done here.
4. **EASI data (Lewbel-Pendakur 2009; JAE 2021 archive): deferred** until
   the EASI estimator (C7) is scheduled. Nothing is fetched or committed.
5. **`food_consumption.dta` is recorded as the future C3
   demographic-scaling reference**, via [R] `demandsys`'s scaling output.
   It is not committed now (sha256
   `547c3f60c8eb764dce4df5875d3f5d55c14f0308b058d71ef29625baed828e85`,
   `https://www.stata-press.com/data/r19/food_consumption.dta`). Committing
   it under the same terms as `food.dta` is a decision for C3.
