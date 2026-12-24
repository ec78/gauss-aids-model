# generate_r_exogenous_reference.R -- D-C2.3 references
# (dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md section 7.2).
#
# Prints the numbers hardcoded in tests/quaids_exogenous_published_test.e
# and tests/quaids_weakiv_test.e. Needs micEconAids, systemfit, car,
# sandwich (CRAN). Run from this directory:
#   Rscript generate_r_exogenous_reference.R
#
# Sections
#  A. Exogenous LA-AIDS on Blanciforti86 rows 1-32, Stone index with mean
#     shares (GAUSS's LA-AIDS index). micEconAids' "Ls" index weights log
#     prices by the shares of the base rows pxBase (default: row 1 only), so
#     pxBase = 1:32 is passed to get the sample-mean shares GAUSS uses:
#     A1 micEconAids::aidsEst(method = "LA") with no instNames (SUR) under
#        homogeneity + symmetry, as shipped (its residual covariance comes
#        from the symmetry-restricted OLS);
#     A2 the same SUR in systemfit with the residual covariance taken from
#        the homogeneity-only OLS (residCovRestricted = FALSE, relative
#        prices as regressors, symmetry by restrict.matrix) -- the
#        estimator GAUSS computes by minimum distance;
#     A3 no restrictions (hom = FALSE, sym = FALSE): OLS per equation.
#  B. Exogenous iterated AIDS: aidsEst(method = "IL"), no restrictions and
#     homogeneity + symmetry, ILtol = 1e-10.
#  C. Endogeneity test, LA-AIDS: first stage lm(log xFood ~ log prices +
#     log xAgg); its residual u added to each share equation; SUR as in A2;
#     u coefficients and the Wald test on them (car::linearHypothesis), with
#     the plain SUR covariance (no generated-regressor term).
#  D. Weak IV, Blanciforti86 (L = 1, instrument log xAgg) and the synthetic
#     L = 3 file weakiv_synth_L3.csv (unweighted and weighted): classical
#     partial F (car::linearHypothesis), HC1 and CR1 (sandwich), partial R2.

suppressPackageStartupMessages({
  library(micEconAids); library(systemfit); library(car); library(sandwich)
})
options(digits = 15)
data("Blanciforti86")
B <- Blanciforti86[1:32, ]
pN <- c("pFood1", "pFood2", "pFood3", "pFood4")
sN <- c("wFood1", "wFood2", "wFood3", "wFood4")
n <- 4
for (i in 1:n) B[[paste0("lp", i)]] <- log(B[[pN[i]]])
B$lx <- log(B$xFood)
B$lxAgg <- log(B$xAgg)
mw <- colMeans(B[, sN])
B$stone <- as.vector(as.matrix(B[, paste0("lp", 1:n)]) %*% mw)
B$lxr <- B$lx - B$stone
for (i in 1:(n - 1)) B[[paste0("rp", i)]] <- B[[paste0("lp", i)]] - B[["lp4"]]

pr <- function(lbl, x) { cat(lbl, ":", sprintf("%.12g", as.vector(x)), "\n") }

cat("== A1 aidsEst LA, Ls, hom+sym, SUR (no instruments)\n")
a1 <- aidsEst(pN, sN, "xFood", data = B, method = "LA", priceIndex = "Ls", pxBase = 1:32)
pr("A1 alpha", a1$coef$alpha); pr("A1 beta", a1$coef$beta); pr("A1 gamma(byrow)", t(a1$coef$gamma))

# A2: SUR on equations 1..3, regressors 1, rp1..rp3, lxr (homogeneity by
# relative prices), symmetry gamma_ij = gamma_ji among the 3x3 block by
# restrict.matrix; residual covariance from the unrestricted (hom-only) OLS
# with no df correction.
eqs <- list()
for (i in 1:(n - 1)) eqs[[i]] <- as.formula(paste0("wFood", i, " ~ rp1 + rp2 + rp3 + lxr"))
names(eqs) <- paste0("e", 1:(n - 1))
k <- 5
Rsym <- NULL
for (i in 1:2) for (j in (i + 1):3) {
  r <- rep(0, k * 3); r[(i - 1) * k + 1 + j] <- 1; r[(j - 1) * k + 1 + i] <- -1
  Rsym <- rbind(Rsym, r)
}
a2 <- systemfit(eqs, method = "SUR", data = B, restrict.matrix = Rsym,
  control = systemfit.control(residCovRestricted = FALSE, methodResidCov = "noDfCor"))
cat("== A2 systemfit SUR, hom by relative prices, sym by restrict.matrix, residCovRestricted = FALSE\n")
pr("A2 coef (eq1: const rp1 rp2 rp3 lxr; eq2; eq3)", coef(a2))
pr("A2 se", sqrt(diag(vcov(a2))))

cat("== A3 aidsEst LA, Ls, no restrictions (OLS per equation)\n")
a3 <- aidsEst(pN, sN, "xFood", data = B, method = "LA", priceIndex = "Ls", pxBase = 1:32, hom = FALSE, sym = FALSE)
pr("A3 alpha", a3$coef$alpha); pr("A3 beta", a3$coef$beta); pr("A3 gamma(byrow)", t(a3$coef$gamma))

cat("== B IL (iterated AIDS), no IV\n")
b1 <- aidsEst(pN, sN, "xFood", data = B, method = "IL", priceIndex = "Ls", pxBase = 1:32, hom = FALSE, sym = FALSE, ILtol = 1e-10, ILmaxiter = 500)
pr("B1 (no restrictions) alpha", b1$coef$alpha); pr("B1 beta", b1$coef$beta); pr("B1 gamma(byrow)", t(b1$coef$gamma))
cat("B1 iterations:", b1$ILiter, "\n")
b2 <- aidsEst(pN, sN, "xFood", data = B, method = "IL", priceIndex = "Ls", pxBase = 1:32, ILtol = 1e-10, ILmaxiter = 500)
pr("B2 (hom+sym) alpha", b2$coef$alpha); pr("B2 beta", b2$coef$beta); pr("B2 gamma(byrow)", t(b2$coef$gamma))
cat("B2 iterations:", b2$ILiter, "\n")

cat("== C endogeneity test, LA-AIDS, control function\n")
fs <- lm(lx ~ lp1 + lp2 + lp3 + lp4 + lxAgg, data = B)
B$u <- resid(fs)
eqsC <- list()
for (i in 1:(n - 1)) eqsC[[i]] <- as.formula(paste0("wFood", i, " ~ rp1 + rp2 + rp3 + lxr + u"))
names(eqsC) <- paste0("e", 1:(n - 1))
kC <- 6
RsymC <- NULL
for (i in 1:2) for (j in (i + 1):3) {
  r <- rep(0, kC * 3); r[(i - 1) * kC + 1 + j] <- 1; r[(j - 1) * kC + 1 + i] <- -1
  RsymC <- rbind(RsymC, r)
}
cC <- systemfit(eqsC, method = "SUR", data = B, restrict.matrix = RsymC,
  control = systemfit.control(residCovRestricted = FALSE, methodResidCov = "noDfCor"))
cf <- coef(cC)
iu <- grep("_u$", names(cf))
pr("C u coefficients (eq1..3)", cf[iu])
pr("C u se (plain SUR)", sqrt(diag(vcov(cC)))[iu])
W <- as.numeric(t(cf[iu]) %*% solve(vcov(cC)[iu, iu]) %*% cf[iu])
pr("C Wald (plain SUR covariance)", W)
lh <- linearHypothesis(cC, paste0(names(cf)[iu], " = 0"), test = "Chisq")
pr("C car::linearHypothesis Chisq", lh$Chisq[2]); pr("C p", lh[2, "Pr(>Chisq)"])
pr("C first-stage u[1:3]", B$u[1:3])

weak <- function(lbl, d, f_full, f_restr, hyp, cl = NULL, w = NULL) {
  if (is.null(w)) { m <- lm(f_full, data = d); m0 <- lm(f_restr, data = d) }
  else { d$.w <- w; m <- lm(f_full, data = d, weights = .w); m0 <- lm(f_restr, data = d, weights = .w) }
  L <- length(hyp)
  Fc <- linearHypothesis(m, paste0(hyp, " = 0"))$F[2]
  Fh <- linearHypothesis(m, paste0(hyp, " = 0"), vcov. = vcovHC(m, type = "HC1"))$F[2]
  ssr <- sum(weighted.residuals(m)^2); ssr0 <- sum(weighted.residuals(m0)^2)
  pr(paste(lbl, "partial F classical"), Fc)
  pr(paste(lbl, "partial F HC1"), Fh)
  if (!is.null(cl)) {
    Fcl <- linearHypothesis(m, paste0(hyp, " = 0"), vcov. = vcovCL(m, cluster = cl, type = "HC1"))$F[2]
    pr(paste(lbl, "partial F CR1"), Fcl)
  }
  pr(paste(lbl, "partial R2"), (ssr0 - ssr) / ssr0)
  pr(paste(lbl, "pi2"), coef(m)[hyp])
}
cat("== D weak IV\n")
B$cl <- rep(1:8, each = 4)
weak("D1 Blanciforti L=1", B, lx ~ lp1 + lp2 + lp3 + lp4 + lxAgg, lx ~ lp1 + lp2 + lp3 + lp4, "lxAgg", cl = B$cl)
S <- read.csv("weakiv_synth_L3.csv")
weak("D2 synth L=3", S, lx ~ s1 + lp1 + lp2 + lp3 + z1 + z2 + z3, lx ~ s1 + lp1 + lp2 + lp3, c("z1", "z2", "z3"), cl = S$cl)
weak("D3 synth L=3 weighted", S, lx ~ s1 + lp1 + lp2 + lp3 + z1 + z2 + z3, lx ~ s1 + lp1 + lp2 + lp3, c("z1", "z2", "z3"), cl = S$cl, w = S$wt)

cat("== C2 endogeneity test, LA-AIDS, no restrictions (OLS per equation), plain covariance\n")
eqsC2 <- list()
for (i in 1:(n - 1)) eqsC2[[i]] <- as.formula(paste0("wFood", i, " ~ lp1 + lp2 + lp3 + lp4 + lxr + u"))
names(eqsC2) <- paste0("e", 1:(n - 1))
c2 <- systemfit(eqsC2, method = "SUR", data = B, control = systemfit.control(methodResidCov = "noDfCor"))
cf2 <- coef(c2); iu2 <- grep("_u$", names(cf2))
pr("C2 u coefficients (eq1..3)", cf2[iu2])
lh2 <- linearHypothesis(c2, paste0(names(cf2)[iu2], " = 0"), test = "Chisq")
pr("C2 car::linearHypothesis Chisq (plain SUR covariance)", lh2$Chisq[2])
