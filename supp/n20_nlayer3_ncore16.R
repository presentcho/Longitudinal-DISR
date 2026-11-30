rm(list = ls())

library(devtools)
library(BPST)
library(TPST)
library(dplyr)
library(Triangulation)
library(pracma)
library(MASS)
library(mgcv)
library(splines2)
require(MGLM)
library(Matrix)
library(gghilbertstrings)
library(parallel)
library(prodlim)



source("~/Longitudinal-DISR/funcs/simul2.data.gen.R")
source("~/Longitudinal-DISR/funcs/basis.tensor.R")
source("~/Longitudinal-DISR/funcs/energy.tensor.R")
source("~/Longitudinal-DISR/funcs/gc.fit.R")
source("~/Longitudinal-DISR/funcs/gc.fit.ho.R")
source("~/Longitudinal-DISR/funcs/gc.fit.dc.R")
source("~/Longitudinal-DISR/funcs/sampling.HC.R")
source("~/Longitudinal-DISR/funcs/ring.dc.R")
source("~/Longitudinal-DISR/funcs/basis.tensor.local.R")
source("~/Longitudinal-DISR/funcs/local.fit.R")
source("~/Longitudinal-DISR/funcs/gc.fit.cv.R")

simulation <- function(iter) {
  set.seed(iter)
  
  dat <- simul.data.gen(n, Tr, Ver, V.all)
  X <- dat$X
  Y <- dat$Y
  V <- dat$V
  M <- dat$M.vec
  tij <- dat$tij
  bivar.true <- cbind(dat$bivar.alpha, dat$bivar.beta)
  trivar.true <- dat$tri.alpha
  
  cv.fit <- gc.fit.cv(
    nfold = 5,
    X = X,
    Y = Y,
    V = V,
    M = M,
    tij = tij,
    Ver = Ver,
    Tr = Tr,
    d = d,
    r = r,
    L = L,
    rho = rho
  )
  
  lambda11.optimal <- cv.fit$lambda11
  lambda12.optimal <- cv.fit$lambda12
  lambda2.optimal <- cv.fit$lambda2
  
  sampling.res <- sampling.HC(n.samp, Ver, Tr, n.layer)
  TV <- tdata(Ver, Tr)$TV
  idx.sample.tri <- sampling.res$sample.tri
  n.subregions <- length(idx.sample.tri)
  
  start.time <- Sys.time()
  fit.dc <- gc.fit.dc(
    idx.sample.tri = idx.sample.tri,
    Tr = Tr,
    Ver = Ver,
    TV = TV,
    n.layer = n.layer,
    X = X,
    Y = Y,
    V = V,
    M = M,
    tij = tij,
    d = d,
    r = r,
    L = L,
    rho = rho,
    lambda11 = lambda11.optimal,
    lambda12 = lambda12.optimal,
    lambda2 = lambda2.optimal,
    n.core = n.core
  )
  fit.time <- as.numeric(difftime(Sys.time(), start.time, units = "secs"))
  
  bivar.est <- as.matrix(fit.dc$bivar.est)
  trivar.est <- as.matrix(fit.dc$trivar.est)
  
  boot_trivar <- list()
  boot_beta <- array(NA_real_, dim = c(nrow(bivar.est), ncol(bivar.est), nboot))
  for (b in seq_len(nboot)) {
    sampling <- sample(nrow(X), replace = TRUE)
    X.s <- X[sampling, ]
    Y.s <- Y[sampling, ]
    M.s <- M[sampling]
    t.s <- tij[sampling]
    
    fit.b <- gc.fit.dc(
      idx.sample.tri = idx.sample.tri,
      Tr = Tr,
      Ver = Ver,
      TV = TV,
      n.layer = n.layer,
      X = X.s,
      Y = Y.s,
      V = V,
      M = M.s,
      tij = t.s,
      d = d,
      r = r,
      L = L,
      rho = rho,
      lambda11 = lambda11.optimal,
      lambda12 = lambda12.optimal,
      lambda2 = lambda2.optimal,
      n.core = n.core
    )
    boot_beta[, , b] <- as.matrix(fit.b$bivar.est)
    boot_trivar[[b]] <- as.matrix(fit.b$trivar.est)
  }
  
  bivar.se.mat <- apply(boot_beta, c(1, 2), sd, na.rm = TRUE)
  bivar.var.mat <- apply(boot_beta, c(1, 2), var, na.rm = TRUE)
  trivar.var.mat <- apply(simplify2array(boot_trivar), c(1, 2), var)
  var.res <- round(c(mean(trivar.var.mat), colMeans(bivar.var.mat)), 4)
  
  bivar.coverage.lower.95 <- bivar.est + qnorm(0.05 / 2) * bivar.se.mat
  bivar.coverage.upper.95 <- bivar.est + qnorm(1 - 0.05 / 2) * bivar.se.mat
  bivar.covered.95 <- (bivar.true >= bivar.coverage.lower.95) & (bivar.true <= bivar.coverage.upper.95)
  covered.bivar.95 <- colMeans(bivar.covered.95)
  
  trivar.all <- c()
  trivar.bias <- c()
  for (i in seq_len(nrow(trivar.est))) {
    trivar.all[i] <- mean((trivar.est[i, ] - trivar.true[i, ])^2, na.rm = TRUE)
    trivar.bias[i] <- mean((trivar.est[i, ] - trivar.true[i, ]), na.rm = TRUE)
  }
  
  MISE.res <- c(round(c(mean(trivar.all), apply((bivar.true - bivar.est)^2, 2, mean, na.rm = TRUE)), 4))
  names(MISE.res)[1] <- "alpha0"
  bias.res <- c(round(c(mean(trivar.bias), apply((bivar.true - bivar.est), 2, mean, na.rm = TRUE)), 4))
  
  return(list(
    bias = bias.res,
    MISE = MISE.res,
    bivar.covered.95 = bivar.covered.95,
    variance = var.res,
    runtime = fit.time,
    n.subregions = n.subregions
  ))
}

L <- 3
rho <- 3
nT <- 6
n <- 5
nboot <- 20        # bootstrap reps for SE estimation (updated from 5 -> 20)
d <- 2
r <- 1

xm <- seq(-1, 3.5, length = 101)
yn <- seq(-1, 1, length = 101)
xy_grid <- pracma::meshgrid(xm, yn)
uu <- c(xy_grid$X)
vv <- c(xy_grid$Y)
V.all <- as.matrix(cbind(uu, vv))

bb <- Triangulation::hs
VT <- TriMesh(bb, n = nT)
Tr <- as.matrix(VT$Tr)
Ver <- as.matrix(VT$V)

n.samp <- 20
n.layer <- 3
n.core <- 16
n_iterations <- 100   # Monte Carlo reps for MISE / bias / coverage (updated from 1 -> 100)

cat("Single configuration run\n")
cat(sprintf("n.samp = %d, n.layer = %d, n.core = %d, nboot = %d, n_iterations = %d\n",
            n.samp, n.layer, n.core, nboot, n_iterations))
cat("========================\n")

res <- lapply(seq_len(n_iterations), function(iter) {
  cat(sprintf("Iteration %d/%d\n", iter, n_iterations))
  simulation(iter)
})

# ----------------------------------------------------------------------------
# Aggregate results across all n_iterations Monte Carlo reps
# (previously only res[[1]] was used; now all iterations are pooled)
# ----------------------------------------------------------------------------
bias_mat         <- do.call(rbind, lapply(res, `[[`, "bias"))
MISE_mat         <- do.call(rbind, lapply(res, `[[`, "MISE"))
CP_mat           <- do.call(rbind, lapply(res, `[[`, "bivar.covered.95"))
runtime_vec       <- unlist(lapply(res, `[[`, "runtime"))
n_subregions_vec  <- unlist(lapply(res, `[[`, "n.subregions"))

# Per-coefficient MISE and bias (alpha0, plus each bivariate coefficient
# function e.g. bivar.alpha, bivar.beta), instead of collapsing to alpha0 only
MISE_coef_names <- colnames(MISE_mat)
bias_coef_names <- colnames(bias_mat)

MISE_mean_by_coef <- setNames(colMeans(MISE_mat), paste0("MISE_mean_", MISE_coef_names))
MISE_sd_by_coef   <- setNames(apply(MISE_mat, 2, sd), paste0("MISE_sd_", MISE_coef_names))
bias_mean_by_coef <- setNames(colMeans(abs(bias_mat)), paste0("bias_mean_", bias_coef_names))
bias_sd_by_coef   <- setNames(apply(abs(bias_mat), 2, sd), paste0("bias_sd_", bias_coef_names))

# Overall MISE/bias summary across all coefficient functions (mean of means)
MISE_overall_mean <- mean(MISE_mat)
bias_overall_mean <- mean(abs(bias_mat))

summary_df <- data.frame(
  n.samp             = n.samp,
  n.layer            = n.layer,
  n.core             = n.core,
  n.subregions       = mean(n_subregions_vec),
  runtime_sec_mean   = mean(runtime_vec),
  runtime_sec_sd     = sd(runtime_vec),
  MISE_overall_mean  = MISE_overall_mean,
  bias_overall_mean  = bias_overall_mean,
  as.list(MISE_mean_by_coef),
  as.list(MISE_sd_by_coef),
  as.list(bias_mean_by_coef),
  as.list(bias_sd_by_coef),
  coverage_mean      = mean(CP_mat),
  coverage_sd        = sd(CP_mat),
  check.names        = FALSE
)

print(summary_df, row.names = FALSE)
