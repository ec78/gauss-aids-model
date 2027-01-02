# generate_miceconaids_reference.R -- roadmap E3 open-source AIDS references
#
# R micEconAids (Henningsen, CRAN, GPL >= 2) reference numbers for LA-AIDS
# and iterated AIDS (method "IL"), homogeneity and symmetry imposed,
# expenditure treated as exogenous (estMethod "SUR", systemfit defaults),
# on two datasets already in the repository:
#   * Blanciforti86 rows 1-32 (from micEconAids itself; checked equal to
#     ../blanciforti86_food32.csv),
#   * Stata food.dta (../poi_food/food.dta, sha256 checked).
#
# Run from any directory:
#   Rscript tests/fixtures/published/micEconAids/generate_miceconaids_reference.R
# Writes miceconaids_reference.json next to this script.
# Needs micEconAids, haven, jsonlite, digest.

suppressPackageStartupMessages({
  library(micEconAids); library(haven); library(jsonlite); library(digest)
})

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
pub <- normalizePath(file.path(here, ".."))
foodPath <- file.path(pub, "poi_food", "food.dta")
b86Path <- file.path(pub, "blanciforti86_food32.csv")
outPath <- file.path(here, "miceconaids_reference.json")
scriptPath <- file.path(here, "generate_miceconaids_reference.R")

lfSha <- function(path) {
  b <- readBin(path, "raw", file.info(path)$size)
  digest(b[b != as.raw(13)], algo = "sha256", serialize = FALSE)
}
foodSha <- digest(file = foodPath, algo = "sha256")
stopifnot(foodSha == "fa393d6c90c9468a344434a1ce7edadf39dd238923fc29231726beb0d684e6e4")

## --- Blanciforti86 --------------------------------------------------------
data("Blanciforti86")
B86 <- Blanciforti86[1:32, ]
b86P <- paste0("pFood", 1:4); b86W <- paste0("wFood", 1:4)
csv <- read.csv(b86Path)
b86CsvMaxDiff <- max(abs(as.matrix(csv[, c(b86P, b86W, "xFood")]) -
                         as.matrix(B86[, c(b86P, b86W, "xFood")])))
stopifnot(b86CsvMaxDiff < 1e-12)

## --- food.dta -------------------------------------------------------------
# Rebuild prices and expenditure from the stored logs (lnp1-lnp4, lnexp), so
# that micEconAids's internal log() returns exactly the regressors Poi and
# [R] nlsur use. (log(expfd) and the stored float lnexp differ by up to
# 2.4e-7.)
fd <- as.data.frame(read_dta(foodPath))
food <- data.frame(p1 = exp(as.numeric(fd$lnp1)), p2 = exp(as.numeric(fd$lnp2)),
                   p3 = exp(as.numeric(fd$lnp3)), p4 = exp(as.numeric(fd$lnp4)),
                   w1 = as.numeric(fd$w1), w2 = as.numeric(fd$w2),
                   w3 = as.numeric(fd$w3), w4 = as.numeric(fd$w4),
                   x = exp(as.numeric(fd$lnexp)))
foodP <- paste0("p", 1:4); foodW <- paste0("w", 1:4)

tidy <- function(fit, spec) {
  st <- fit$coef$stat
  list(spec = spec,
       method = fit$method, priceIndex = fit$priceIndex,
       estMethod = fit$est$method,
       nobs = nrow(fit$wFitted),
       ILiter = if (!is.null(fit$ILiter)) fit$ILiter else NULL,
       alpha = unname(fit$coef$alpha), beta = unname(fit$coef$beta),
       gamma = unname(fit$coef$gamma),
       stat_names = rownames(st),
       estimate = unname(st[, "Estimate"]),
       std_error = unname(st[, "Std. Error"]),
       r2 = unname(fit$r2))
}

runs <- list()
fitOne <- function(id, data, pN, wN, xN, ...) {
  f <- aidsEst(pN, wN, xN, data = data, hom = TRUE, sym = TRUE, ...)
  spec <- list(...)
  if (!is.null(spec$pxBase)) spec$pxBase <- sprintf("rows %d:%d", min(spec$pxBase), max(spec$pxBase))
  runs[[id]] <<- tidy(f, spec)
  invisible(f)
}

nB <- nrow(B86); nF <- nrow(food)
# pxBase = all rows (base prices for the "Ls" index = sample mean prices,
# as in ../generate_r_exogenous_reference.R); IL tolerance tightened from
# the default 1e-5 so the pinned numbers are converged to about 1e-10.
fitOne("blanciforti86_LA_S",  B86, b86P, b86W, "xFood", method = "LA", priceIndex = "S", pxBase = 1:nB)
fitOne("blanciforti86_LA_Ls", B86, b86P, b86W, "xFood", method = "LA", priceIndex = "Ls", pxBase = 1:nB)
fitOne("blanciforti86_IL_alpha0_0", B86, b86P, b86W, "xFood", method = "IL",
       priceIndex = "Ls", pxBase = 1:nB, alpha0 = 0, ILtol = 1e-10, ILmaxiter = 500)
fitOne("food_LA_S",  food, foodP, foodW, "x", method = "LA", priceIndex = "S", pxBase = 1:nF)
fitOne("food_LA_Ls", food, foodP, foodW, "x", method = "LA", priceIndex = "Ls", pxBase = 1:nF)
fitOne("food_IL_alpha0_5", food, foodP, foodW, "x", method = "IL",
       priceIndex = "Ls", pxBase = 1:nF, alpha0 = 5, ILtol = 1e-10, ILmaxiter = 500)

pkgv <- function(p) as.character(packageVersion(p))
out <- list(
  generator = "tests/fixtures/published/micEconAids/generate_miceconaids_reference.R",
  generator_sha256 = digest(file = scriptPath, algo = "sha256"),
  r_version = R.version.string,
  packages = list(micEconAids = pkgv("micEconAids"), systemfit = pkgv("systemfit"),
                  miscTools = pkgv("miscTools"), haven = pkgv("haven"),
                  jsonlite = pkgv("jsonlite"), digest = pkgv("digest")),
  inputs = list(
    food_dta_sha256 = foodSha,
    # The CSV is text (git text=auto): the committed blob is LF, a Windows
    # checkout with core.autocrlf is CRLF. Record the LF form, which equals
    # the committed blob in every checkout, and the raw checkout bytes.
    blanciforti86_csv_sha256_lf = lfSha(b86Path),
    blanciforti86_csv_sha256_checkout_raw = digest(file = b86Path, algo = "sha256"),
    blanciforti86_csv_vs_package_max_abs_diff = b86CsvMaxDiff),
  notes = c(
    "hom = TRUE, sym = TRUE for every run; expenditure exogenous (SUR, systemfit defaults: one-step FGLS).",
    "stat_names/estimate/std_error list all K equations' parameters (K-th recovered by micEconAids).",
    "gamma is the K x K matrix, row-major as printed by R (gamma[i][j] = gamma_ij).",
    "IL = iterated linear least squares (Blundell-Robin 1999): translog index re-evaluated at the previous coefficients; its fixed point is not the nonlinear ML estimate."),
  runs = runs)

con <- file(outPath, open = "wb")   # binary: LF line endings on Windows too
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null"),
           con, useBytes = TRUE)
close(con)
for (id in names(runs)) {
  cat(sprintf("%-28s ILiter=%s alpha=%s\n", id, format(runs[[id]]$ILiter),
              paste(signif(runs[[id]]$alpha, 7), collapse = " ")))
}
