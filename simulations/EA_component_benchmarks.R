# Analytic EA versus benchmarks built from the same marginal and adjusted p-values.
# Tables S6.1 and S6.2 use run_component_benchmarks(). Table S7.1 uses
# run_power_comparison(). Sourcing this file runs no simulations.

component_designs <- function() {
  equicor <- function(b, rho) (1 - rho) * diag(b) + matrix(rho, b, b)
  block <- function(correlation, d) {
    Sigma <- diag(d)
    index <- seq_len(nrow(correlation))
    Sigma[index, index] <- correlation
    Sigma
  }
  design <- function(Sigma, mu) {
    d <- nrow(Sigma)
    list(Sigma = Sigma, mu = c(mu, rep(0, d - length(mu))), n = 10L * d - 1L)
  }

  rho <- .9
  matched <- design(block(equicor(2, rho), 50),
                    3.5 * c(1, rho / (1 + sqrt(1 - rho^2))))
  module <- design(block(equicor(5, .75), 50), 3.5 * c(1, rep(.5, 4)))

  ma <- diag(50)
  ma[abs(row(ma) - col(ma)) == 1] <- 20/41
  ma_mean <- numeric(50)
  ma_mean[25:27] <- 3.5 * c(1/3, 1, 1/3)

  pairs <- kronecker(diag(25), equicor(2, rho))
  separate <- design(pairs, c(3.2, 3.2, 3.4 * sqrt(1 - rho^2), 0))

  star <- diag(5)
  star[1, 2:5] <- star[2:5, 1] <- .45
  star_peak <- design(block(star, 100), 3.7 * c(1, rep(.32, 4)))

  list(D1 = matched, D2 = module, D3 = design(ma, ma_mean),
       D4 = separate, D5 = star_peak)
}

# P and Q are the marginal and precision-adjusted coordinatewise p-values.
component_pvalues <- function(P, Q) {
  d <- length(P)
  p_min <- min(P)
  q_min <- min(Q)
  raw_min <- min(p_min, q_min)
  ea_pairs <- pmin(2 * pmin(P, Q), pmax(P, Q))
  c(EA = min(1, d * min(ea_pairs)),
    Bonf_P = min(1, d * p_min),
    Bonf_Q = min(1, d * q_min),
    Pooled = min(1, 2 * d * raw_min),
    Raw_min = min(1, d * raw_min),
    Simes_P = min(1, min(d * sort(P) / seq_len(d))))
}

# X has two columns, one under the null and one under the alternative.
known_component_inputs <- function(X, Sigma, Omega) {
  marginal <- X / sqrt(diag(Sigma))
  adjusted <- (Omega %*% X) / sqrt(diag(Omega))
  list(P = 2 * pnorm(-abs(marginal)), Q = 2 * pnorm(-abs(adjusted)))
}

sample_component_inputs <- function(X, A, n) {
  nu <- n - nrow(A) + 1L
  inverse <- chol2inv(chol(A))
  u <- inverse %*% X
  q <- colSums(X * u)
  denominator <- outer(diag(inverse), 1 + q) - u^2
  marginal <- sqrt(n) * X / sqrt(diag(A))
  adjusted <- sqrt(nu) * u / sqrt(denominator)
  list(P = 2 * pt(-abs(marginal), df = n), Q = 2 * pt(-abs(adjusted), df = nu))
}

run_component_benchmarks <- function(R = 1000L, alpha = .05, seed = 20261119L) {
  stopifnot(R >= 2, R == floor(R), alpha > 0, alpha < 1)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  designs <- component_designs()
  methods <- names(component_pvalues(1, 1))
  panels <- c("known", "sample")
  comparisons <- c("Bonf_P", "Bonf_Q", "Pooled", "Simes_P")
  power <- type1 <- paired_gain <- list()

  for (id in names(designs)) {
    g <- designs[[id]]
    d <- nrow(g$Sigma)
    root <- chol(g$Sigma)
    Omega <- chol2inv(root)
    null_X <- crossprod(root, matrix(rnorm(d * R), nrow = d))
    alt_X <- sweep(null_X, 1L, g$mu, "+")
    decisions <- array(FALSE, c(R, length(methods), 2L, 2L),
      dimnames = list(NULL, methods, c("null", "alternative"), panels))

    for (r in seq_len(R)) {
      # Common observations across methods. Under the alternative, only the
      # Gaussian mean changes. Scatter is independent of the Gaussian draws.
      X <- cbind(null_X[, r], alt_X[, r])
      A <- rWishart(1L, df = g$n, Sigma = g$Sigma)[, , 1L]
      inputs <- list(known = known_component_inputs(X, g$Sigma, Omega),
                     sample = sample_component_inputs(X, A, g$n))
      for (panel in panels) {
        p <- inputs[[panel]]$P
        q <- inputs[[panel]]$Q
        decisions[r, , "null", panel] <- component_pvalues(p[, 1], q[, 1]) <= alpha
        decisions[r, , "alternative", panel] <- component_pvalues(p[, 2], q[, 2]) <= alpha
      }
    }

    # Check the pointwise rejection-region orderings on every simulated draw.
    stopifnot(all(!decisions[, "Pooled", , ] | decisions[, "EA", , ]),
              all(!decisions[, "EA", , ] | decisions[, "Raw_min", , ]),
              all(!decisions[, "Bonf_P", , ] | decisions[, "Simes_P", , ]))
    for (panel in panels) {
      key <- paste(id, panel)
      base <- data.frame(design = id, covariance = panel)
      power[[key]] <- cbind(base, as.list(colMeans(decisions[, , "alternative", panel])))
      type1[[key]] <- cbind(base, as.list(colMeans(decisions[, , "null", panel])))

      ea <- as.integer(decisions[, "EA", "alternative", panel])
      paired_gain[[key]] <- do.call(rbind, lapply(comparisons, function(method) {
        difference <- ea - decisions[, method, "alternative", panel]
        gain <- mean(difference)
        mcse <- sd(difference) / sqrt(R)
        data.frame(base, comparator = method, gain = gain, mcse = mcse,
                   lower95 = gain - qnorm(.975) * mcse,
                   upper95 = gain + qnorm(.975) * mcse)
      }))
    }
    message("Completed ", id, " (d = ", d, ", n = ", g$n, ")")
  }

  list(power = do.call(rbind, unname(power)), type1 = do.call(rbind, unname(type1)),
       paired_gain = do.call(rbind, unname(paired_gain)),
       designs = designs, R = R, alpha = alpha, seed = seed)
}

# In RStudio, source this file and run these lines in the Console:
# results <- run_component_benchmarks()
# print(results$power, row.names = FALSE)
# print(results$type1, row.names = FALSE)

# Table S7.1. Power with an independent Wishart scatter matrix.
# The two terms in the bound are maxima of individual rejection probabilities.
# The bound concerns the analytic EA rule, before any Monte Carlo calibration.
wishart_power_bound <- function(mu, Sigma, n, alpha = .05) {
  d <- length(mu)
  stopifnot(d >= 2L, all(dim(Sigma) == c(d, d)), n >= d, alpha > 0, alpha < 1)
  nu <- n - d + 1L
  Omega <- chol2inv(chol(Sigma))
  m <- mu / sqrt(diag(Sigma))
  b <- drop(Omega %*% mu) / sqrt(diag(Omega))
  cutoff <- alpha / (2 * d)
  hm <- qf(cutoff, 1, n, lower.tail = FALSE)
  ha <- qf(cutoff, 1, nu, lower.tail = FALSE)
  marginal <- pf(hm, 1, n, ncp = m^2, lower.tail = FALSE)

  # Mix the squared adjusted statistic's noncentral F tail over V/(U + V).
  # Conditional on Poisson count j this ratio is beta. Omitted mass <= 1e-13.
  adjusted <- rep(cutoff, d)
  for (i in which(b != 0)) {
    lambda_minus <- drop(crossprod(mu[-i], solve(Sigma[-i, -i, drop = FALSE], mu[-i])))
    j <- 0:qpois(1e-13, lambda_minus / 2, lower.tail = FALSE)
    mass <- dpois(j, lambda_minus / 2)
    integrand <- function(z) {
      density <- vapply(z, function(y) {
        sum(mass * dbeta(y, (nu + 1) / 2, (d - 1) / 2 + j))
      }, numeric(1))
      density * pf(ha, 1, nu, ncp = b[i]^2 * z, lower.tail = FALSE)
    }
    adjusted[i] <- integrate(integrand, 0, 1, abs.tol = 1e-11, rel.tol = 1e-10)$value
  }
  c(marginal_bound = max(marginal), adjusted_bound = max(adjusted),
    EA_bound = max(marginal, adjusted))
}

# Locate the saved input relative to this script when sourced from another folder.
.ea_component_dir <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  if (length(files)) dirname(normalizePath(tail(files, 1L))) else getwd()
})

run_power_comparison <- function(bundle_dir = .ea_component_dir,
                                 designs = c("M5", "C1", "C3")) {
  # The fixed study uses separate streams from the D1-D5 benchmarks above.
  # Reuse its calibrated counts and replay only its observed samples for analytic EA.
  sys.source(file.path(bundle_dir, "EA_simulations.R"), envir = environment())
  fixed <- readRDS(file.path(bundle_dir, "results", "fixed_R1000_B99.rds"))
  alpha <- fixed$alpha
  stopifnot(fixed$master_seed == 20261118L, fixed$R == 1000L, fixed$B == 99L,
            alpha == .05, length(designs) > 0, all(designs %in% names(fixed$designs$groups)))

  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")

  rows <- list()
  for (id in designs) {
    g <- fixed$designs$groups[[id]]
    mu <- g$means[[id]]
    S <- g$Sigma
    root <- chol(S)
    n <- g$n
    d <- nrow(S)
    nu <- n - d + 1L
    stopifnot(length(mu) == d)
    bounds <- wishart_power_bound(mu, S, n, alpha)

    # Exact unconditional power of classical Hotelling's test.
    lambda <- drop(crossprod(mu, solve(S, mu)))
    critical <- qf(alpha, d, nu, lower.tail = FALSE)
    exact <- pf(critical, d, nu, ncp = lambda, lower.tail = FALSE)

    # Each setting has one observed-data substream and one reference substream.
    # The null comes first. The stride skips the other settings in the same group.
    seed <- fixed$seeds[fixed$seeds$group == id, ]
    stopifnot(nrow(seed) == 1L, seed$master_seed == fixed$master_seed,
              seed$substreams_per_replicate == 2L * (1L + length(g$means)))
    state <- as.integer(unlist(seed[paste0("state", 1:7)]))
    for (k in seq_len(2L * match(id, names(g$means)))) {
      state <- parallel::nextRNGSubStream(state)
    }
    reject <- logical(fixed$R)
    for (r in seq_len(fixed$R)) {
      assign(".Random.seed", state, envir = .GlobalEnv)
      Y <- draw_gaussian_rows(n + 1L, S, root)
      A <- crossprod(sweep(Y, 2L, colMeans(Y), "-"))
      X <- drop(draw_gaussian_rows(1L, S, root)) + mu
      pq <- sample_component_inputs(matrix(X, ncol = 1L), A, n)
      reject[r] <- component_pvalues(pq$P[, 1], pq$Q[, 1])["EA"] <= alpha
      for (k in seq_len(seed$substreams_per_replicate)) {
        state <- parallel::nextRNGSubStream(state)
      }
    }

    # In Setting W the saved "Quadratic" score is n X' A^(-1) X.
    # Its conditional rank test and the classical F test use different cutoffs.
    methods <- c("EA", "MinP", "Z-Max", "Quadratic")
    a <- fixed$estimates
    a <- a[a$group == id & a$setting == id & a$panel == "unknown" &
             a$method %in% methods, ]
    a <- a[order(match(a$method, methods)), ]
    stopifnot(nrow(a) == 4L, all(a$method == methods), all(a$failed_calibrations == 0L),
              all(a$R == fixed$R), all(a$B == fixed$B), all(a$alpha == alpha),
              all(a$rejections / fixed$R == a$estimate))
    power <- a$rejections / fixed$R
    rows[[id]] <- data.frame(design = id, as.list(bounds), analytic_EA = mean(reject),
                             exact_Hotelling = exact, rank_EA = power[1],
                             rank_MinP = power[2], rank_ZMax = power[3],
                             rank_Hotelling = power[4])
  }
  do.call(rbind, unname(rows))
}

# From the simulations folder, reproduce Table S7.1 in manuscript order.
# source("EA_component_benchmarks.R")
# power <- run_power_comparison()
# table_s7 <- power[, c("design", "EA_bound", "analytic_EA", "exact_Hotelling",
#                       "rank_EA", "rank_MinP", "rank_ZMax", "rank_Hotelling")]
# print(table_s7, digits = 4, row.names = FALSE)
# write.csv(table_s7, "results/supplement/Table_S7_1.csv", row.names = FALSE)
