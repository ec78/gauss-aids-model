# generate_r_survey_reference.R -- D-C4.3 check R2
# (dev/SCENARIO_ENGINE_DESIGN.md section 7.2): design-based standard errors
# of the incidence statistics from the R `survey` package (Lumley), the
# only third-party check of the strata / PSU / fpc linearization and of the
# replicate-weight formula. Reference generation only: `survey` is never a
# runtime dependency of the GAUSS package.
#
# Household CV/EV are recomputed here with the closed form of the fixture
# README (definitions 1-2); the decile groups with definition 6. The
# variance is entirely survey's: svydesign()/svrepdesign() with
# svytotal()/svyratio().
#
# Run from the repository root (R 4.5.0, survey 4.5 from CRAN):
#   Rscript tests/fixtures/scenario/generate_r_survey_reference.R
# Writes tests/fixtures/scenario/r_survey_reference.csv.

suppressPackageStartupMessages(library(survey))

dir <- file.path("tests", "fixtures", "scenario")
hh <- read.csv(file.path(dir, "scenario_households.csv"))
par <- read.csv(file.path(dir, "scenario_params.csv"))
cfg <- read.csv(file.path(dir, "scenario_config.csv"))
spec <- read.csv(file.path(dir, "scenario_spec.csv"))
alpha0 <- cfg$value[cfg$key == "alpha0"]
k <- cfg$value[cfg$key == "k_groups"]

H <- nrow(hh)
Z <- cbind(1, hh$z1, hh$z2)
P0 <- as.matrix(hh[, paste0("lnp", 1:4)])
lnx <- hh$lnx
x <- exp(lnx)

getB <- function(model) as.matrix(par[par$model == model, paste0("g", 1:4)])

welfare <- function(b, P1, quad) {
  AL <- Z %*% b[1:3, ]
  G <- b[4:7, ]
  be <- b[8, ]
  la <- if (quad) b[9, ] else rep(0, 4)
  a <- function(P) alpha0 + rowSums(AL * P) + 0.5 * rowSums((P %*% G) * P)
  bb <- function(P) exp(as.vector(P %*% be))
  lam <- function(P) as.vector(P %*% la)
  lnV <- function(lx, P) 1 / (bb(P) / (lx - a(P)) + lam(P))
  lne <- function(u, P) a(P) + bb(P) / (1 / u - lam(P))
  u0 <- lnV(lnx, P0)
  u1 <- lnV(lnx, P1)
  list(cv = exp(lne(u0, P1)) - x, ev = x - exp(lne(u1, P0)))
}

newPrices <- function(s) {
  r <- spec[spec$scenario == s, ]
  kind <- r$kind[1]
  if (kind == "price") return(sweep(P0, 2, r$dlnp, "+"))
  if (kind == "advalorem") return(sweep(P0, 2, r$rho * (log(1 + r$t1) - log(1 + r$t0)), "+"))
  if (kind == "specific") return(log(sweep(exp(P0), 2, r$rho * (r$tau1 - r$tau0), "+")))
  P0 + as.matrix(hh[, paste0("d5_", 1:4)])
}

# Weighted quantile groups, README definition 6.
o <- order(lnx)
uy <- sort(unique(lnx))
cw <- cumsum(hh$weight[o])
F <- cw[!duplicated(lnx[o], fromLast = TRUE)] / sum(hh$weight)
cuts <- sapply(1:(k - 1), function(g) uy[which(F >= g / k - 1e-12)[1]])
grp <- 1 + rowSums(outer(lnx, cuts, ">"))

# JKn replicate weights: delete one PSU within its stratum, rest of the
# stratum scaled by n_s/(n_s-1), other strata unchanged; rscales (n_s-1)/n_s.
upsu <- sort(unique(hh$psu))
nS <- tapply(hh$psu, hh$stratum, function(p) length(unique(p)))
repw <- sapply(upsu, function(p) {
  s <- hh$stratum[hh$psu == p][1]
  ns <- nS[as.character(s)]
  w <- hh$weight
  ins <- hh$stratum == s
  w[ins] <- w[ins] * ns / (ns - 1)
  w[hh$psu == p] <- 0
  w
})
rsc <- sapply(upsu, function(p) {
  ns <- nS[as.character(hh$stratum[hh$psu == p][1])]
  (ns - 1) / ns
})

designs <- c("main", "nofpc", "lonely_certainty", "lonely_adjust", "jkn")
mkDesign <- function(name, d) {
  switch(name,
    main = svydesign(ids = ~psu, strata = ~stratum, fpc = ~fpc, weights = ~weight, data = d),
    nofpc = svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, data = d),
    lonely_certainty = svydesign(ids = ~psu_lonely, strata = ~stratum, fpc = ~fpc, weights = ~weight, data = d),
    lonely_adjust = svydesign(ids = ~psu_lonely, strata = ~stratum, fpc = ~fpc, weights = ~weight, data = d),
    jkn = svrepdesign(data = d, repweights = repw, weights = ~weight, type = "JKn",
                      scale = 1, rscales = rsc, mse = TRUE, combined.weights = TRUE))
}

rows <- list()
add <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
f17 <- function(v) trimws(formatC(v, digits = 17, format = "g"))

for (model in c("aids", "quaids")) {
  b <- getB(model)
  for (s in c("S1", "S2", "S3", "S4", "S5")) {
    wf <- welfare(b, newPrices(s), model == "quaids")
    for (dn in designs) {
      options(survey.lonely.psu = if (dn == "lonely_adjust") "adjust" else "certainty")
      for (m in c("cv", "ev")) {
        y <- wf[[m]]
        for (g in 0:k) {
          dg <- if (g == 0) rep(1, H) else as.numeric(grp == g)
          d <- data.frame(hh, yd = y * dg, dg = dg, xd = x * dg, yxd = y / x * dg, yall = y)
          des <- mkDesign(dn, d)
          est <- list(
            total = svytotal(~yd, des),
            mean = svyratio(~yd, ~dg, des),
            ratio = svyratio(~yd, ~xd, des),
            meanratio = svyratio(~yxd, ~dg, des),
            lossshare = svyratio(~yd, ~yall, des))
          for (st in names(est)) {
            e <- est[[st]]
            if (st == "total") {
              v <- coef(e); se <- SE(e)
            } else {
              v <- coef(e); se <- sqrt(as.numeric(vcov(e)))
            }
            add(model = model, scenario = s, design = dn, group = g, measure = m,
                stat = st, value = f17(as.numeric(v)), se = f17(as.numeric(se)))
          }
        }
      }
    }
  }
}
out <- do.call(rbind, rows)
write.csv(out, file.path(dir, "r_survey_reference.csv"), row.names = FALSE, quote = FALSE)
cat("wrote", nrow(out), "rows; R", R.version.string, "; survey", as.character(packageVersion("survey")), "\n")
