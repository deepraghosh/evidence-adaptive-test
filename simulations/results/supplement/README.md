# Power and paired comparisons

Run the examples from the `simulations` directory. The saved CSV files have one row per design or null group. Round the power estimates to three decimal places for comparison with the printed tables.

## Table S7.1

[Table_S7_1.csv](Table_S7_1.csv) reports the results for M5, C1 and C3 with estimated covariance. This example rebuilds the table in R and checks it against the saved version.

```r
source("EA_component_benchmarks.R")
power <- run_power_comparison()
saved <- read.csv("results/supplement/Table_S7_1.csv")
result <- power[names(saved)]
stopifnot(isTRUE(all.equal(result, saved, tolerance = 1e-9)))
print(result, digits = 4, row.names = FALSE)
```

The bound is the larger of the two single-input maxima, available as `power$marginal_bound` and `power$adjusted_bound`. It applies to the analytic rule. The code integrates the noncentral F tail for the adjusted input and evaluates classical Hotelling power directly. It replays the observed data from Table 3 for analytic EA and uses the saved conditional rejection counts for EA, MinP, Z-Max and the quadratic statistic. The last column is the conditionally calibrated Hotelling test.

## Tables S8.1 and S9.1

Run this command in a terminal to rebuild both tables.

```sh
Rscript --vanilla EA_supplement.R
```

The script reads the saved conditional ranks, verifies all 144 EA and MinP rejection counts against `results/fixed_R1000_B99.rds`, and writes the two tables, seed ledger and paired differences under `results/supplement/`. The default run uses base R. Table S7.1 is computed separately by the example above.

To regenerate all ranks and outputs from the archived seed states, run

```sh
Rscript --vanilla EA_supplement.R --replay
```

The full replay uses 36,000 evaluation datasets and 3,564,000 reference draws. To accelerate it, the optional command below requires Rcpp and a working C++ compiler.

```sh
Rscript --vanilla EA_supplement.R --replay --fast
```

The default is one worker. On macOS and Linux you can set the environment variable `EA_WORKERS` to use several workers. Each group starts from its own saved state. Windows uses a single worker. The saved run used R 4.5.1.

### Sampling and checks

The 22 fixed alternatives and 14 null groups use the original master seed `20261118` and L'Ecuyer-CMRG with Inversion and Rejection. Each row of `seeds.csv` records the group's seven state integers and its substream count per replicate. The script verifies these states against the original design order during replay. For each replicate it generates the null and the group's alternatives in the original order, using successive substreams for each evaluation dataset and its references.

For each observed pair (X,A), set `A* = A + XX'`. Conditional on this matrix, draw Z from the standard d-dimensional normal distribution and V independently from a chi-square distribution with n-d+1 degrees of freedom. Put `X0 = LZ / sqrt(Z'Z + V)` for `LL' = A*` and `A0 = A* - X0 X0'`. All scores use the same 99 reference pairs. The code accounts for the auxiliary orientation draws between successive references in the original sampler. Base R draws and discards these normals. The optional helper advances the same generator by the corresponding number of uniforms.

Rank is one plus the number of reference scores at least as large as the observed score. A rank of 5 or less rejects at level 0.05. EA here uses the untruncated score under conditional calibration. The original analytic EA comparisons are separate.

### Saved outputs

* `Table_S8_1.csv` compares EA with the diagonal Srivastava–Du statistic and four fixed-ridge Hotelling statistics.
* `Table_S9_1.csv` compares EA with marginal `HC*`, `HC+`, Cauchy combination and the one-sample Chen–Qin statistic. The latter has the same conditional ranks in both settings.
* `conditional_ranks.rds` contains one array per group with dimensions replicate, setting and score. Its 16 scores include both EA and MinP checks. Suffixes K and W denote known and estimated covariance.
* `paired_differences.csv` reports EA minus comparator power and the sample standard deviation of the paired rejection differences divided by the square root of 1,000.
* `seeds.csv` is a readable copy of the seed table in the fixed-design archive. The script uses the archived states directly, so no new seed is needed.

The first 22 rows of each of Tables S8.1 and S9.1 are power estimates. The last 14 rows are null rejection proportions. The null groups M5, B1 and B3 represent M5–M7, B1–B2 and B3–B4, respectively. For the module and moving-average designs, the setting column gives the amplitude. The separate broader designs and figures retain their original runs.
