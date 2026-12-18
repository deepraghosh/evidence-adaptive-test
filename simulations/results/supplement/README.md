# Reproducing Tables S9.1 and S10.1

From the simulations directory, run the following command in a terminal.

```sh
Rscript --vanilla EA_supplement.R
```

This reads the saved conditional ranks, checks all 144 EA and MinP rejection counts against `results/fixed_R1000_B99.rds`, and writes both tables, the seed ledger and the paired differences under `results/supplement/`. The original simulation files are read only. The default run needs base R and the standard parallel package.

To regenerate all ranks and outputs from the archived seed states, run

```sh
Rscript --vanilla EA_supplement.R --replay
```

The full replay uses 36,000 evaluation datasets and 3,564,000 reference draws. To accelerate it, the optional command below requires Rcpp and a working C++ compiler.

```sh
Rscript --vanilla EA_supplement.R --replay --fast
```

The default is one worker. On macOS and Linux you can set the environment variable `EA_WORKERS` to use several workers. Each group starts from its own saved state. Windows uses a single worker. The saved run used R 4.5.1.

## Sampling and checks

The 22 fixed alternatives and 14 null groups use the original master seed `20261118` and L'Ecuyer-CMRG with Inversion and Rejection. Each row of `seeds.csv` records the group's seven state integers and its substream count per replicate. The script verifies these states against the original design order during replay. For each replicate it generates the null and the group's alternatives in the original order, using successive substreams for each evaluation dataset and its references.

For each observed pair (X,A), set A* = A + XX'. Given A*, draw Z from the standard d-dimensional normal distribution and V independently from chi-square with n-d+1 degrees of freedom. Put X0 = LZ / sqrt(Z'Z + V) for LL' = A* and A0 = A* - X0 X0'. All scores use the same 99 reference pairs. The code accounts for the auxiliary orientation draws between successive references in the original sampler. Base R draws and discards these normals. The optional helper advances the same generator by the corresponding number of uniforms.

Rank is one plus the number of reference scores at least as large as the observed score. A rank of 5 or less rejects at level 0.05. EA here uses the untruncated score under conditional calibration. The original analytic EA comparisons are separate.

## Saved outputs

* `Table_S9_1.csv` compares EA with the diagonal Srivastava–Du statistic and four fixed-ridge Hotelling statistics.
* `Table_S10_1.csv` compares EA with marginal HC*, HC+, Cauchy combination and the one-sample Chen–Qin statistic. The latter has the same conditional ranks in both settings.
* `conditional_ranks.rds` contains one array per group with dimensions replicate, setting and score. Its 16 scores include both EA and MinP checks. Suffixes K and W denote known and estimated covariance.
* `paired_differences.csv` reports EA minus comparator power and the sample standard deviation of the paired rejection differences divided by the square root of 1,000.
* `seeds.csv` is a readable copy of the seed table in the fixed-design archive. The script uses the archived states directly, so no new seed is needed.

The first 22 rows of each table are power estimates. The last 14 rows are null rejection proportions. The null groups M5, B1 and B3 represent M5–M7, B1–B2 and B3–B4, respectively. For the module and moving-average designs, the setting column gives the amplitude. The separate broader designs and figures retain their original runs.
