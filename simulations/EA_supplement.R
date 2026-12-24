# Tables S8.1 (diagonal and ridge) and S9.1 (marginal comparisons).
# Run from simulations/ with Rscript --vanilla EA_supplement.R
# Use --replay to regenerate every rank from the original design streams.
# Add --fast to skip unused Gaussian draws with the optional Rcpp helper.
if (!file.exists("EA_simulations.R") && file.exists("simulations/EA_simulations.R"))
  setwd("simulations")
source("EA_simulations.R")
fixed <- readRDS("results/fixed_R1000_B99.rds")
out <- "results/supplement"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
R <- fixed$R
B <- fixed$B
alpha <- fixed$alpha
stopifnot(R == 1000L, B == 99L, alpha == .05, fixed$master_seed == 20261118L)
seeds <- fixed$seeds
ranks_file <- file.path(out, "conditional_ranks.rds")
replay <- "--replay" %in% args || !file.exists(ranks_file)
stopifnot(nrow(seeds) == 14L, !anyDuplicated(seeds$group))

# One column per observation or reference. Larger scores favour rejection.
marginal_scores <- function(P, Q) {
  d <- nrow(P)
  S <- pmin(2 * pmin(P, Q), pmax(P, Q))
  j <- seq_len(floor(d / 2))
  p <- apply(P, 2, sort.int, method = "quick")[j, , drop = FALSE]
  h <- sqrt(d) * (j / d - p) / sqrt(p * (1 - p))
  star <- apply(h, 2, max)
  h[1, ] <- -Inf
  h[p < 1 / d] <- -Inf
  rbind(EA = -apply(S, 2, min), MinP = -p[1, ], HCstar = star,
        HCplus = apply(h, 2, max), CCT = colMeans(1 / tanpi(P)))
}

# All columns share a = A + XX'. The matrix for column x is A_x = a - xx'.
scores <- function(X, a, n, omega) {
  d <- nrow(X)
  nu <- n - d + 1
  X2 <- X^2
  # The fixed designs all have unit population marginal variances.
  K <- marginal_scores(2 * pnorm(-abs(X)),
                       2 * pnorm(-abs(omega %*% X) / sqrt(diag(omega))))

  # Sherman-Morrison gives the adjusted t scores without B separate inversions.
  inv <- chol2inv(chol(a))
  u <- inv %*% X
  t_adj <- sqrt(nu) * u / sqrt(outer(diag(inv), 1 - colSums(X * u)))
  w <- 1 / (diag(a) - X2)
  W <- marginal_scores(2 * pt(-sqrt(n * w * X2), n), 2 * pt(-abs(t_adj), nu))
  rownames(K) <- paste0(rownames(K), "_K")
  rownames(W) <- paste0(rownames(W), "_W")

  # At fixed a, the raw Chen-Qin score has the ranks of the squared norm.
  CQ <- colSums(X2)
  # Expand sum_ij (a_ij - x_i*x_j)^2 w_i w_j for tr(C^2) in Srivastava-Du.
  xw <- X * w
  q <- colSums(X2 * w)
  trC2 <- colSums(w * (a^2 %*% w)) - 2 * colSums(xw * (a %*% xw)) + q^2
  SD <- (n * q - n * d / (n - 2)) /
        sqrt(2 * (trC2 - d^2 / n) * (1 + trC2 / d^1.5))

  # For each fixed ridge, r/(1-r/n) is increasing in r = x'(a/n + lambda I)^(-1)x.
  ev <- eigen(a / n, symmetric = TRUE)
  weights <- 1 / outer(c(.01, .1, 1, 10), ev$values, "+")
  ridge <- weights %*% (crossprod(ev$vectors, X)^2)
  rownames(ridge) <- c("ridge_0.01","ridge_0.1","ridge_1","ridge_10")
  rbind(K, W, CQ = CQ, SD = SD, ridge)
}

# Reproduce the archived null and alternatives in their original order.
replay_group <- function(id) {
  g <- fixed$designs$groups[[id]]
  n <- g$n
  d <- nrow(g$Sigma)
  root <- chol(g$Sigma)
  omega <- chol2inv(root)
  means <- c(list(null = numeric(d)), g$means)
  state <- as.integer(unlist(seeds[seeds$group == id, paste0("state", 1:7)]))
  ranks <- array(0L, c(R, length(means), 16L), list(NULL, names(means), NULL))
  for (r in seq_len(R)) for (key in names(means)) {
    assign(".Random.seed", state, .GlobalEnv)
    Y <- draw_gaussian_rows(n + 1, g$Sigma, root)
    A <- crossprod(sweep(Y, 2, colMeans(Y), "-"))
    x <- drop(draw_gaussian_rows(1, g$Sigma, root)) + means[[key]]
    a <- A + tcrossprod(x)

    state <- parallel::nextRNGSubStream(state)
    assign(".Random.seed", state, .GlobalEnv)
    if ("--fast" %in% args) {
      bank <- ea_bank(d, n, B)
    } else {
      bank <- replicate(B, {
        z <- rnorm(d)
        v <- rchisq(1, n - d + 1)
        # Original QCQ/ZWS orientation draws must be consumed before the next z.
        invisible(rnorm((n + 1) * d))
        z / sqrt(sum(z^2) + v)
      })
    }
    X <- cbind(x, crossprod(chol(a), bank))
    T <- scores(X, a, n, omega)
    ranks[r, key, ] <- 1L + rowSums(T[, -1] >= T[, 1])
    state <- parallel::nextRNGSubStream(state)
  }
  storage.mode(ranks) <- "integer"
  dimnames(ranks)[[3]] <- rownames(T)
  message("Completed ", id)
  ranks
}

if (replay) {
  if ("--fast" %in% args) Rcpp::sourceCpp("EA_reference_bank.cpp")
  streams <- simulation_seeds(fixed$designs, fixed$master_seed)
  for (id in seeds$group) {
    saved <- as.integer(unlist(seeds[seeds$group == id, paste0("state", 1:7)]))
    stopifnot(identical(streams[[id]], saved))
  }
  workers <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("EA_WORKERS", "1"))
  ranks <- parallel::mclapply(seeds$group, replay_group, mc.cores = workers,
                              mc.set.seed = FALSE, mc.preschedule = FALSE)
  names(ranks) <- seeds$group
} else {
  ranks <- readRDS(ranks_file)
}

# Each method rejects at conditional rank 1 to 5. Verify all EA and MinP counts.
rows <- list()
paired <- list()
for (id in seeds$group) {
  g <- fixed$designs$groups[[id]]
  x <- ranks[[id]]
  stopifnot(all(diag(g$Sigma) == 1), is.array(x), dim(x)[1] == R,
            identical(dimnames(x)[[2]], c("null", names(g$means))),
            dim(x)[3] == 16L, all(x >= 1 & x <= B + 1))
  for (key in dimnames(x)[[2]]) {
    hit <- x[, key, ] <= floor(alpha * (B + 1))
    counts <- colSums(hit)
    old <- subset(fixed$estimates, group == id & setting == key & method %in% c("EA","MinP"))
    cols <- paste0(old$method, ifelse(old$panel == "known", "_K", "_W"))
    stopifnot(nrow(old) == 4L, all(counts[cols] == old$rejections))
    rows[[length(rows)+1L]] <- data.frame(group = id, setting = key, t(counts / R))
    if (key == "null") next
    for (p in c("K","W")) {
      dif <- hit[, paste0("EA_", p)] - hit[, c("SD",paste0(c("HCstar_","HCplus_","CCT_"),p),"CQ")]
      paired[[length(paired)+1L]] <- data.frame(group = id, setting = key, panel = p,
        comparator = colnames(dif), EA_minus_comparator = colMeans(dif),
        paired_MCSE = apply(dif, 2, sd) / sqrt(R))
    }
  }
}
z <- do.call(rbind, rows)
stopifnot(nrow(z) == 36L, sum(z$setting == "null") == 14L)
# Keep the archive order and put all null groups below the power rows.
z <- z[order(z$setting == "null"), ]
write.csv(z[,c("group","setting","EA_K","EA_W","SD","ridge_0.01","ridge_0.1","ridge_1","ridge_10")],
          file.path(out,"Table_S8_1.csv"), row.names=FALSE)
write.csv(z[,c("group","setting","EA_K","HCstar_K","HCplus_K","CCT_K",
               "EA_W","HCstar_W","HCplus_W","CCT_W","CQ")],
          file.path(out,"Table_S9_1.csv"), row.names=FALSE)
write.csv(do.call(rbind,paired), file.path(out,"paired_differences.csv"), row.names=FALSE)
write.csv(seeds, file.path(out,"seeds.csv"), row.names=FALSE)
if (replay) saveRDS(ranks, ranks_file)
message("All 144 EA and MinP counts match the fixed archive. Tables written to ", out)

