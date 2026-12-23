# generate_r_robust_reference.R
#
# Reproduces the R reference numbers hardcoded into
# tests/quaids_robust_reference_test.e (0.6.1 robust-SE scaling fix).
# Requires the R package sandwich (CRAN): install.packages("sandwich").
#
# Run from this directory (tests/fixtures/published/):
#   Rscript generate_r_robust_reference.R
#
# Independent of src/: every regressor is rebuilt here from the raw CSV.
#
# Model: LA-AIDS with the control-function IV treatment of log food
# expenditure that quaidsFit() uses, aCtl.homogenous = 0 (no
# restrictions), so quaidsFit()'s point estimate is plain equation-by-
# equation OLS of each share on
#     [1, ln p1..ln p4, lx, (lx^2 for the quadratic case), u]
# where
#     lx = ln xFood - sum_j mean(w_j) ln p_j      (Stone index, mean shares)
#     u  = residual of ln xFood on [1, ln p1..ln p4, ln xAgg]
# The robust covariance is then the per-equation sandwich, conditional on
# u (no generated-regressor correction; same as quaidsRobustFit()).
#
#   HC1:  sandwich::vcovHC(fit, type = "HC1")        T/(T-k)
#   CR1:  sandwich::vcovCL(fit, cluster = ~cl, type = "HC1")
#         (G/(G-1)) * ((T-1)/(T-k))
# with k = number of regressors in ONE equation.
#
# Clusters: 8 blocks of 4 consecutive years, cl = floor((year-1947)/4).

library(sandwich)

d <- read.csv("blanciforti86_food32.csv")
stopifnot(nrow(d) == 32)

pn <- c("pFood1", "pFood2", "pFood3", "pFood4")
wn <- c("wFood1", "wFood2", "wFood3", "wFood4")
lp <- log(as.matrix(d[, pn]))
W  <- as.matrix(d[, wn])
x  <- log(d$xFood)
z  <- log(d$xAgg)
cl <- floor((d$year - 1947) / 4)

u     <- resid(lm(x ~ lp + z))
stone <- as.vector(lp %*% colMeans(W))
lx    <- x - stone

run <- function(quadratic) {
    se_hc1 <- NULL
    se_cl  <- NULL
    for (i in 1:4) {
        if (quadratic) {
            lx2 <- lx^2
            f <- lm(W[, i] ~ lp + lx + lx2 + u)
        } else {
            f <- lm(W[, i] ~ lp + lx + u)
        }
        se_hc1 <- cbind(se_hc1, sqrt(diag(vcovHC(f, type = "HC1"))))
        se_cl  <- cbind(se_cl,  sqrt(diag(vcovCL(f, cluster = ~cl, type = "HC1"))))
    }
    list(hc1 = se_hc1, cl = se_cl)
}

fmt <- function(m) {
    for (r in 1:nrow(m)) cat("    ", formatC(m[r, ], digits = 12, format = "e"), "\n")
}

for (q in c(FALSE, TRUE)) {
    res <- run(q)
    cat(if (q) "QUADRATIC (QUAIDS, maxiter = 1)" else "LINEAR (LA-AIDS)", "\n")
    cat("  HC1 SE (rows: const, lp1..lp4, lx, [lx2], u; cols: equations 1..4)\n")
    fmt(res$hc1)
    cat("  CR1 SE (vcovCL type HC1, 8 clusters)\n")
    fmt(res$cl)
}
