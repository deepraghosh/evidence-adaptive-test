# Reproducing the main and supplementary tables and figures

The model is $`X \sim N_d(\mu, \Sigma)`$ and an independent
$`A \sim Wishart_d(n, \Sigma)`$, with null hypothesis $`\mu = 0`$. Here $`n`$ is the
Wishart degrees of freedom, and the signal vectors specify the mean of
$`X`$. Setting K uses the known covariance in its scores. Setting W uses
the scatter matrix and quantities fitted from it.

## Files and execution order

| File | Purpose |
|---|---|
| `EA_run.R` | RStudio setup, table and figure functions, and example commands |
| `EA_methods.R` | EA and comparator scores |
| `EA_simulations.R` | Fixed design registry, conditional reference sampler, estimates, and Wilson intervals |
| `EA_fast.cpp` | Optional C++ acceleration |
| `EA_component_benchmarks.R` | Analytic component tests for S6.1 and S6.2, power bound and estimates for S7.1 |
| `EA_supplement.R` | Paired comparisons for S8.1 and S9.1 |
| `EA_reference_bank.cpp` | Optional acceleration for the supplementary replay |
| `results/` | Saved simulations and the PDFs for Figures 1 and S5.1 |

Open `EA_run.R` in RStudio, select **Session → Set Working Directory →
To Source File Location**, then click **Source**, or run the following
from the `simulations` folder.

```r
source("EA_run.R")
```

Sourcing defines the functions and the full design registry. Use `View()`
in RStudio or `print()` in a terminal. The saved results let you inspect
the tables without rerunning the simulations. The archived conditional
runs used `backend = "cpp"`, which requires Rcpp and a C++ compiler. Use
`backend = "R"` for the base R implementation. Set `workers = 1L` to run
serially.

## Conditional calibration and budgets

For each observed $`(X,A)`$, the code fixes $`A^{\ast}=A+XX^\top`$.
It draws independent $`Z_b\sim N_d(0,I_d)`$ and
$`V_b\sim\chi^2_{n-d+1}`$, and forms

```math
\begin{aligned}
X_b^0 &= \frac{(A^{\ast})^{1/2}Z_b}{\sqrt{Z_b^\top Z_b+V_b}}, \\
A_b^0 &= A^{\ast}-X_b^0(X_b^0)^\top.
\end{aligned}
```

The conditional reference distribution does not need the true covariance.
All methods share the observed dataset and its reference draws within a
replicate. Estimated quantities are refit on each reference draw. Larger
scores give stronger evidence. With observed score $`T_{\mathrm{obs}}`$
and reference scores $`T_b^0`$, the rank p-value is

```math
p_{\mathrm{MC}} =
\frac{1+\sum_{b=1}^{B}\mathbf{1}\{T_b^0\ge T_{\mathrm{obs}}\}}{B+1}.
```

All tests use nominal level `.05`. The conditional table runs use
`R = 1000` outer replicates per setting and `B = 99` conditional draws
per observation. The figure runs use `R = 200` and `B = 99`. Table 7
applies the analytic EA cutoff to the same observations as Tables 4
and 5, and uses their conditionally calibrated comparator powers.
Tables S6.1 and S6.2 use a separate set of `R = 1000` replicates for
the analytic procedures. Table S7.1 uses the observations from Table 3
for M5, C1 and C3 in Setting W. It reports both analytic and conditionally
calibrated EA power.

## Table and figure index

| Manuscript item | What to reproduce | Source in this directory |
|---|---|---|
| Table 1 | The nine matched designs M1–M9 | `simulation_designs()` |
| Tables 2 and 3 | Fixed-design power for the 16 alternatives, known and estimated covariance | `results/fixed_R1000_B99.rds` |
| Tables 4 and 5 | Correlated module and moving-average peak, three amplitudes each | `results/fixed_R1000_B99.rds` |
| Table 6 | Wilson null intervals for the module and moving-average designs | `result$type1` from the fixed run |
| Table 7 | Analytic EA power and the best conditionally calibrated comparator from Tables 4 and 5 | `make_table_7(result)` below |
| Figure 1 | Matched-pair robustness | `results/figure_R200_B99.rds`, `results/figures/Figure_1.pdf` |
| Table S1.1 | Two TCGA protein-expression comparisons | [Real-data guide](../real%20data%20analysis/README.md) |
| Tables S3.1 and S3.2 | Wilson null intervals for 12 matched and control groups in the two covariance settings | `result$type1` from the fixed run |
| Table S4.1 | Fourteen broader designs O1–O14 | `simulation_designs()` |
| Tables S5.1 and S5.2 | Power in the broader designs, known and estimated covariance | `results/broader_R1000_B99.rds` |
| Figure S5.1 | Correlation, dimension and amplitude in the broader designs | `results/figure_R200_B99.rds`, `results/figures/Figure_S1.pdf` |
| Tables S6.1 and S6.2 | Analytic power and Wilson null intervals for D1–D5 | `results/components_R1000.rds` |
| Table S7.1 | EA power bound, analytic EA, classical Hotelling and four conditional tests | [Table_S7_1.csv](results/supplement/Table_S7_1.csv) |
| Table S8.1 | EA, Srivastava–Du and four ridge choices | [Table_S8_1.csv](results/supplement/Table_S8_1.csv) |
| Table S9.1 | EA, marginal HC*, HC+, Cauchy combination and one-sample Chen–Qin | [Table_S9_1.csv](results/supplement/Table_S9_1.csv) |
| Section S10.4 | Exact-size Gaussian comparisons for one pair and repeated pairs | Deterministic integration in the last R example below |

The functions use short keys for some outputs. In `make_tables()`,
`"S4"` and `"S5"` give the power estimates in Tables S5.1 and S5.2.
The keys `"S1"`, `"S2"` and `"S6"` give point estimates for the groups in
Tables S3.1, S3.2 and 6, respectively. Use `result$type1` and the Wilson
interval example below for those three tables. The file `Figure_S1.pdf`
contains Figure S5.1.

Display Tables 2–7, S3.1, S3.2, S5.1, S5.2, S7.1, S8.1 and S9.1 to three
decimal places and Tables S6.1 and S6.2 to four. Estimated-covariance
rows of Tables 4–6 display unavailable IHC values as dashes. For Table
S1.1, retain the reported strings or log-scale values in `EXPECTED_VALUES.csv`
to avoid underflow for the smallest p-values.

## Fixed designs for Tables 2–7, S3.1 and S3.2

Choose one of these ways to assign `result`.

```r
# Read the saved manuscript run.
result <- readRDS(file.path(bundle_dir, "results", "fixed_R1000_B99.rds"))
```

Or rerun the fixed designs. Use backend = "R" for base R.

```r
result <- run_simulations(
  designs, families = c("matched", "module", "moving_average"),
  R = 1000L, B = 99L, alpha = .05, master_seed = 20261118L,
  workers = 4L, backend = "cpp", bundle_dir = bundle_dir
)
```

The `matched` family contains 16 alternatives in 12 groups. It includes
the nine matched-pair alternatives M1–M9, four complementary alternatives
B1–B4, and three controls C1–C3. The `module` and `moving_average`
families use `d = 50`, `n = 499`, and `a = 3, 3.5, 4`. Within each
family, the three alternatives share a null setting because they have
the same covariance and degrees of freedom. Observations at different
alternative amplitudes are drawn separately. The value `"unknown"`
identifies estimated covariance in the code.

```r
tables <- make_tables(result)
Table2 <- tables[["2"]]
Table3 <- subset(tables[["3"]], select = -IHC)
Table4 <- tables[["4"]]
Table5 <- tables[["5"]]
View(Table2)
View(Table3)
View(Table4)
View(Table5)
```

In a terminal, use `print(Table2, row.names = FALSE)`, and likewise
for the other tables. For Tables 4 and 5 the `setting` column is the
amplitude and the `panel` column identifies the covariance setting.
IHC is evaluated only in the known-covariance panel.

## Null rejection intervals for Tables 6, S3.1 and S3.2

Use the same `result`. The object `result$type1` keeps point estimates
and the lower and upper pointwise 95% Wilson endpoints at full
precision. The following commands put those intervals in manuscript
order. Displayed endpoints use three decimal places.

```r
null_methods <- c(EA = "EA", ZM = "Z-Max", ZK = "Z-TopK", IHC = "IHC",
                  FC = "Feng-COM", QCQ = "QCQ", ZWS = "ZWS",
                  MP = "MinP", Q = "Quadratic")
null_table <- function(rows, settings, methods = null_methods) {
  out <- data.frame(Setting = settings)
  for (label in names(methods)) {
    z <- rows[rows$method == methods[[label]], ]
    i <- match(settings, z$setting)
    entries <- sprintf("[%.3f,%.3f]", z$lower[i], z$upper[i])
    out[[label]] <- ifelse(is.na(i), NA_character_, entries)
  }
  out
}

fixed_labels <- c("M1", "M2", "M3", "M4", "M5/M6/M7", "M8", "M9",
                  "B1/B2", "B3/B4", "C1", "C2", "C3")
TableS3_1 <- null_table(subset(result$type1, family == "matched" & panel == "known"),
                     fixed_labels)
TableS3_2 <- null_table(subset(result$type1, family == "matched" & panel == "unknown"),
                     fixed_labels, null_methods[names(null_methods) != "IHC"])

additional_labels <- c("Correlated module", "Moving average peak")
additional <- subset(result$type1, family %in% c("module", "moving_average"))
Table6 <- rbind(
  cbind(Panel = "Known", null_table(subset(additional, panel == "known"),
                                   additional_labels)),
  cbind(Panel = "Estimated", null_table(subset(additional, panel == "unknown"),
                                       additional_labels))
)
View(TableS3_1)
View(TableS3_2)
View(Table6)
```

## Design parameters for Tables 1 and S4.1

The design registry `designs <- simulation_designs()` supplies all
means, covariance matrices, and degrees of freedom. To view the
parameters displayed in the two design tables, run the following commands.

```r
matched_ids <- paste0("M", 1:9)
matched_groups <- c("M1", "M2", "M3", "M4", "M5", "M5", "M5", "M8", "M9")
matched_offsets <- c(0, 0, 0, 0, 0, -.05, .05, 0, 0)
Table1 <- do.call(rbind, lapply(seq_along(matched_ids), function(i) {
  g <- designs$groups[[matched_groups[i]]]
  data.frame(Setting = matched_ids[i], d = nrow(g$Sigma), n = g$n,
             rho = g$Sigma[1, 2], a = g$means[[matched_ids[i]]][1],
             eta = matched_offsets[i])
}))

points <- subset(designs$display, study == "broader")
points <- points[match(paste0("O", 1:14), points$setting), ]
TableS4_1 <- do.call(rbind, lapply(seq_len(nrow(points)), function(i) {
  point <- points[i, ]
  g <- designs$groups[[point$group]]
  variable <- c(rho = "Correlation", dimension = "Dimension", amplitude = "Amplitude")
  data.frame(Setting = point$setting, Variable = unname(variable[point$sweep]),
             d = nrow(g$Sigma), n = g$n, rho = g$Sigma[1, 2],
             a = g$means[[point$setting]][1])
}))
View(Table1)
View(TableS4_1)
```

The alternative O5 is also the amplitude-two point in the figure.
It appears once in the design and power tables.

## Power in the broader designs for Tables S5.1 and S5.2

```r
# Read the saved broader study.
broader <- readRDS(file.path(bundle_dir, "results", "broader_R1000_B99.rds"))
```

Or rerun it.

```r
broader <- run_simulations(
  designs, families = "broader",
  R = 1000L, B = 99L, alpha = .05, master_seed = 20261118L,
  workers = 4L, backend = "cpp", bundle_dir = bundle_dir
)
```

Then display the two panels.

```r
broader_tables <- make_tables(broader)
TableS5_1 <- broader_tables[["S4"]]
TableS5_2 <- subset(broader_tables[["S5"]], select = -IHC)
View(TableS5_1)
View(TableS5_2)
```

## The twelve panels of Figures 1 and S5.1

Use the saved `R = 200` estimates to match the plots in the manuscript.

```r
figure_result <- readRDS(file.path(bundle_dir, "results", "figure_R200_B99.rds"))

plot_figure(figure_result, 1)  # Choose 1 through 12.
plot_six_panels(figure_result, "main")     # Figure 1.
plot_six_panels(figure_result, "broader")  # Figure S5.1.
```

Panels 1–6 refer to the matched-pair comparison, and panels 7–12 refer
to the sparse-design comparison. In each group of six, known covariance
comes first. Each row varies correlation, dimension and signal strength,
in that order. Optional settings include `label_size`, `tick_size`,
`line_width`, `point_size`, and `show_legend`.

The following call regenerates the power estimates for the figures.

```r
figure_result <- run_simulations(
  designs, families = c("main_curves", "broader"),
  R = 200L, B = 99L, alpha = .05, master_seed = 20261118L,
  workers = 4L, backend = "cpp", bundle_dir = bundle_dir
)
```

These commands save vector versions of the two figures.

```r
pdf("Figure_1.pdf", width = 16, height = 10)
tryCatch(plot_six_panels(figure_result, "main"), finally = dev.off())

pdf("Figure_S1.pdf", width = 16, height = 10)
tryCatch(plot_six_panels(figure_result, "broader"), finally = dev.off())
```

The PDFs in `results/figures/` are the exact figure assets used in the manuscript.
Their saved run records the original driver and engine checksums.
Graphics devices and systems can differ in font metrics and PDF
metadata, so a regenerated PDF can differ in bytes.

## Analytic EA and the strongest comparator in Table 7

Use the `result` from Tables 4 and 5. The code below replays the recorded
observation streams and applies `P_EA <= .05`. It reads the largest
non-EA power estimate in each covariance panel from the saved comparator
results. `B = 99` applies to those comparators.

```r
make_table_7 <- function(result) {
  labels <- c(module = "Correlated module",
              moving_average = "Moving average peak")
  panels <- c("known", "unknown")
  if (!isTRUE(result$R == 1000L && result$B == 99L && result$alpha == .05) ||
      !all(names(labels) %in% result$power$family)) {
    stop("Use the completed Tables 4 and 5 result at R=1000, B=99, alpha=.05.")
  }

  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  })
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")

  rows <- list()
  null_rows <- list()
  for (id in names(labels)) {
    g <- result$designs$groups[[id]]
    seed <- result$seeds[result$seeds$group == id, paste0("state", 1:7)]
    if (nrow(seed) != 1L) stop("Missing recorded seed for ", id)
    stream <- as.integer(unlist(seed, use.names = FALSE))
    root <- chol(g$Sigma)
    omega <- chol2inv(root)
    means <- c(list(null = numeric(nrow(g$Sigma))), g$means)
    counts <- matrix(0L, nrow = length(means), ncol = length(panels),
                     dimnames = list(names(means), panels))

    for (r in seq_len(result$R)) {
      for (setting in names(means)) {
        assign(".Random.seed", stream, envir = .GlobalEnv)
        Y <- draw_gaussian_rows(g$n + 1L, g$Sigma, root)
        A <- crossprod(sweep(Y, 2L, colMeans(Y), "-"))
        X <- drop(draw_gaussian_rows(1L, g$Sigma, root)) + means[[setting]]
        scores <- c(ea_statistic(X, Sigma = g$Sigma, inverse = omega),
                    ea_statistic(X, A = A, n = g$n))
        counts[setting, ] <- counts[setting, ] + (scores >= -log(result$alpha))

        # Reserve the conditional reference substream used by the comparator run.
        stream <- parallel::nextRNGSubStream(parallel::nextRNGSubStream(stream))
      }
    }

    null_rows[[id]] <- data.frame(
      Setting = labels[[id]], Known = counts["null", "known"] / result$R,
      Estimated = counts["null", "unknown"] / result$R
    )
    for (a in names(g$means)) {
      z <- subset(result$power, family == id & setting == a & method != "EA")
      known <- z$estimate[z$panel == "known"]
      unknown <- z$estimate[z$panel == "unknown"]
      if (!length(known) || !length(unknown)) {
        stop("Missing comparator powers for ", id, " at a = ", a)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        Setting = labels[[id]], a = as.numeric(a),
        Known_EA = counts[a, "known"] / result$R,
        Known_best = max(known),
        Estimated_EA = counts[a, "unknown"] / result$R,
        Estimated_best = max(unknown)
      )
    }
  }
  table <- do.call(rbind, rows)
  attr(table, "analytic_null") <- do.call(rbind, unname(null_rows))
  table
}

Table7 <- make_table_7(result)
View(Table7)
View(attr(Table7, "analytic_null"))
```

## Analytic component comparisons in Tables S6.1 and S6.2

These five designs use the same marginal and precision-adjusted input
p-values for each comparator. The tables display EA, marginal and
precision-adjusted Bonferroni, pooled Bonferroni, and marginal Simes.

Read the saved `R = 1000` component analysis.

```r
components <- readRDS(file.path(bundle_dir, "results", "components_R1000.rds"))
```

Or rerun it with base R.

```r
source(file.path(bundle_dir, "EA_component_benchmarks.R"))
components <- run_component_benchmarks(R = 1000L, alpha = .05, seed = 20261119L)
```

Then prepare the two tables.

```r
methods <- c("EA", "Bonf_P", "Bonf_Q", "Pooled", "Simes_P")
columns <- c("design", "covariance", methods)
TableS6_1 <- components$power[, columns]
TableS6_1 <- TableS6_1[order(match(TableS6_1$covariance, c("known", "sample")),
                        TableS6_1$design), ]

TableS6_2 <- components$type1[, columns]
TableS6_2 <- TableS6_2[order(match(TableS6_2$covariance, c("known", "sample")),
                        TableS6_2$design), ]
z <- qnorm(.975)
total <- components$R
for (method in methods) {
  p <- TableS6_2[[method]]
  center <- (p + z^2 / (2 * total)) / (1 + z^2 / total)
  half <- z * sqrt(p * (1 - p) / total + z^2 / (4 * total^2)) /
    (1 + z^2 / total)
  TableS6_2[[method]] <- sprintf("[%.4f,%.4f]",
                               pmax(0, center - half), pmin(1, center + half))
}
View(TableS6_1)
View(TableS6_2)
```

The value `"sample"` in the component result identifies estimated
covariance. Point estimates of the null rejection probabilities are
available in `components$type1`. To save any table to your chosen
directory, call `write.csv(TableS6_1, "Table_S6_1.csv", row.names = FALSE)`,
substituting the table object and file name as needed.

## EA power with estimated covariance in Table S7.1

Start in the `simulations` directory and read the saved comparison.

```r
saved_S7_1 <- read.csv("results/supplement/Table_S7_1.csv")
print(saved_S7_1, row.names = FALSE)
```

To reproduce the comparison from `results/fixed_R1000_B99.rds`, run the
following commands in the same session. They compare each entry with the
saved result at the three decimal places used in the table.

```r
source("EA_component_benchmarks.R")
power_comparison <- run_power_comparison()
columns <- c("design", "EA_bound", "analytic_EA", "exact_Hotelling",
             "rank_EA", "rank_MinP", "rank_ZMax", "rank_Hotelling")
TableS7_1 <- power_comparison[, columns]
stopifnot(identical(names(saved_S7_1), columns),
          identical(TableS7_1$design, saved_S7_1$design),
          all(round(TableS7_1[-1], 3) == round(saved_S7_1[-1], 3)))
print(data.frame(design = TableS7_1$design, round(TableS7_1[-1], 3)),
      row.names = FALSE)
print(power_comparison[c("design", "marginal_bound", "adjusted_bound")],
      row.names = FALSE)
```

The rows use `d = 50`, `n = 249` and correlation `.95` in the first pair.
The two component bounds in the last command are the largest marginal
and adjusted rejection probabilities at cutoff `.05 / (2 * d)`.
`wishart_power_bound()` integrates the adjusted noncentral F tail over
a beta mixture with Poisson weights. The larger of the two bounds,
`EA_bound`, applies to the analytic EA rule.

`run_power_comparison()` replays the 1,000 observed datasets per design
using the saved streams from Table 3 (master seed `20261118`). It applies
the analytic EA rule to those observations and reads the four conditional
powers from the saved rejection counts. The `rank_` columns use 99 reference
draws per dataset. `rank_Hotelling` is the `Quadratic` column in Setting W
of Table 3. `exact_Hotelling` evaluates the classical F test's power
directly from the noncentral F distribution.

## Tables S8.1 and S9.1

The two comparisons share observations and reference draws. In a terminal
in the `simulations` directory, run the first command to rebuild both tables
from the saved ranks. Use the second command for a complete replay from
the saved streams.

```sh
Rscript --vanilla EA_supplement.R
Rscript --vanilla EA_supplement.R --replay
```

The [replay guide](results/supplement/README.md) explains the optional `--fast` flag, worker settings and output columns.
The script reads the fixed-design archive and writes only to
`results/supplement/`. It uses the master seed `20261118`, the 14 saved
stream states and the original ordering of draws.

The 22 power rows precede the 14 null groups. The first two columns
identify the group and the alternative or null. K denotes known
covariance and W denotes estimated covariance. The sample-based diagonal
and ridge tests in Table S8.1 and the CQ statistic in Table S9.1 each
have one column per statistic shared by K and W.

```r
supp_dir <- file.path(bundle_dir, "results", "supplement")
TableS8_1 <- read.csv(file.path(supp_dir, "Table_S8_1.csv"))
TableS9_1 <- read.csv(file.path(supp_dir, "Table_S9_1.csv"))
paired <- read.csv(file.path(supp_dir, "paired_differences.csv"))
stopifnot(nrow(TableS8_1) == 36, nrow(TableS9_1) == 36,
          identical(TableS8_1[c("group", "setting", "EA_K", "EA_W")],
                    TableS9_1[c("group", "setting", "EA_K", "EA_W")]))
print(TableS8_1, row.names = FALSE)
print(TableS9_1, row.names = FALSE)
```

The paired differences are EA minus the comparator. Their standard errors
use the variation of within-replicate differences in rejection indicators.
Both tables use conditional ranks for EA. The additional tests in S8.1
and S9.1 do not enter the selection of the strongest comparator in Table 7.

## Table S1.1

From the repository root, run `Rscript "real data analysis/RUN_data_analysis.R"`
to apply the two TCGA analyses to the supplied inputs and check the results
against `EXPECTED_VALUES.csv`. The calibration is described in the
[real-data guide](../real%20data%20analysis/README.md).

## Gaussian calculations for Section S10.4

This example reproduces the power comparisons in the text of Section S10.4.
Run it in a fresh R session. The first pair has the M5 signal in both
designs. The remaining 48 coordinates are independent in `M5` and form
24 further correlated pairs in `M5_repeated`. Integrating over one standard
normal variable conditional on the other gives the block probabilities.
The code multiplies the acceptance probabilities of independent blocks
and solves for the cutoff of each test at size .05.

The exact-size powers in the text are the `EA`, `MinP`, `Z-Max` and `Pool`
columns. The `Analytic_EA` column instead uses the fixed local cutoff
`0.05 / 50`. The null rows, C1, C3 and Mahalanobis powers provide checks.

```r
# Deterministic Gaussian probabilities for Section S10.4.
rho <- .95
s <- sqrt(1 - rho^2)
alpha <- .05
d <- 50L
zero <- c(0, 0)
M5 <- 3.5 * c(1, rho / (1 + s))

# The four scores in a block are X1, X2, Z1 and Z2.
# Given U = u, X1 = mu[1] + u is fixed. The other three are affine in V.
# t is a single-input p-value cutoff, or the local Simes cutoff for EA.
accept_pair <- function(t, mu, test) {
  b <- (mu - rho * rev(mu)) / s
  # Flipping the sign of Z2 changes its correlation with Z1 to +rho.
  if (test == "Z-Max") mu <- c(b[1], -b[2])
  small <- qnorm(t / 2, lower.tail = FALSE)
  large <- if (test == "EA") qnorm(t / 4, lower.tail = FALSE) else small
  integrand <- function(u) {
    x2 <- mu[2] + rho * u
    if (test %in% c("MinP", "Z-Max")) {
      return(dnorm(u) * (pnorm((small - x2) / s) - pnorm((-small - x2) / s)))
    }
    z1 <- b[1] + s * u
    limit <- ifelse(abs(mu[1] + u) <= small, large, small)
    # P(|Z1| <= limit, |X2| <= h, |Z2| <= k | U = u)
    rectangle <- function(h, k) {
      lo <- pmax((z1 - limit) / rho, (-h - x2) / s, -k - b[2])
      hi <- pmin((z1 + limit) / rho, ( h - x2) / s,  k - b[2])
      pmax(0, pnorm(hi) - pnorm(lo))
    }
    # For EA, at least one score in each coordinate must be within small.
    mass <- rectangle(small, large)
    if (test == "EA") mass <- mass + rectangle(large, small) - rectangle(small, small)
    dnorm(u) * mass
  }
  cuts <- unique(c(-large, -small, 0, small, large)) - mu[1]
  # Split where the lines bounding V intersect, so each piece is smooth.
  if (test %in% c("Pool", "EA")) {
    v <- unique(c(-large, -small, small, large))
    base <- c((v - mu[2]) / s, (b[1] - v) / rho, v - b[2])
    m <- rep(c(-rho/s, s/rho, 0), each = length(v))
    cross <- -outer(base, base, "-") / outer(m, m, "-")
    cuts <- sort(unique(c(cuts, cross[is.finite(cross) & abs(cross + mu[1]) < large])))
    cuts <- cuts[c(TRUE, diff(cuts) > 1e-12)]
  }
  sum(vapply(seq_len(length(cuts) - 1L), function(i) {
    integrate(integrand, cuts[i], cuts[i+1L], abs.tol = 1e-13,
              rel.tol = 1e-12, subdivisions = 500L)$value
  }, numeric(1)))
}

# 'pairs' includes the first pair. Any remaining coordinates are singletons.
reject <- function(t, mu, test, pairs) {
  other <- (1 - t)^(d - 2L * pairs)
  if (pairs > 1L) other <- other * accept_pair(t, zero, test)^(pairs - 1L)
  1 - accept_pair(t, mu, test) * other
}
tests <- c("EA", "MinP", "Z-Max", "Pool")
cutoffs <- sapply(c(1L, 25L), function(pairs) {
  sapply(tests, function(test) {
    uniroot(function(t) reject(t, zero, test, pairs) - alpha,
            c(1e-5, .01), tol = 1e-12)$root
  })
})
colnames(cutoffs) <- c("one_pair", "repeated_pairs")
one_row <- function(mu, pairs = 1L) {
  t <- cutoffs[, if (pairs == 1L) 1L else 2L]
  exact <- sapply(tests, function(test) reject(t[[test]], mu, test, pairs))
  lambda <- sum(mu * (mu - rho * rev(mu))) / s^2
  mahal <- pchisq(qchisq(1 - alpha, d), d, ncp = lambda, lower.tail = FALSE)
  c(Analytic_EA = reject(alpha / d, mu, "EA", pairs), exact, Mahalanobis = mahal)
}
gaussian_power <- rbind(
  Null = one_row(zero), Null_repeated = one_row(zero, 25L),
  M5 = one_row(M5), M5_repeated = one_row(M5, 25L),
  C1 = one_row(c(3.5, 3.5)), C3 = one_row(c(1.25, 0))
)
print(formatC(gaussian_power, format = "f", digits = 4), quote = FALSE)
# EA rejects for a single input below half its local cutoff,
# or both inputs at one coordinate below the full local cutoff.
thresholds <- rbind(EA_single = cutoffs["EA", ] / 2,
                    EA_both = cutoffs["EA", ],
                    Pool_single = cutoffs["Pool", ])
print(formatC(thresholds, format = "f", digits = 7), quote = FALSE)
```

## Seeds, saved results and reproducibility

- The conditional runs use master seed `20261118` with
  L'Ecuyer-CMRG, Inversion and Rejection. A separate stream is assigned
  to each group in the full design registry. Within a group, the
  observed data and conditional reference draws use separate
  substreams. Filter via `families` to retain the original streams.
- The component study for S6.1 and S6.2 uses seed `20261119` with Mersenne-Twister,
  Inversion and Rejection.
- To inspect per-group seed states and runtime information, use
  `result$seeds` and `result$session` for the fixed run, and the
  corresponding fields of `broader` and `figure_result`. The figure run
  records the earlier driver and simulation-engine revisions that
  produced the archived estimates. Its score and C++ source checksums
  match the distributed source. The broader figure and tables use the same
  registered streams, with different values of `R`.
- `export_results(result, "my_results")` is an explicit export for a
  conditional run. Use the dedicated commands above for manuscript
  Wilson intervals and vector figures. In particular, export the
  manuscript plots from the `R = 200` figure result.
- Saved results provide reference estimates and do not enter score or
  cutoff calculations. Numerical libraries and graphics devices can
  introduce small cross-platform differences.
