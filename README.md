# Evidence-adaptive global test (EA)

The **evidence-adaptive test (EA)** combines marginal and precision-adjusted evidence to test whether a multivariate mean vector is zero. Correlation adjustment can reveal a signal by removing predictable noise, but it can also attenuate changes shared by correlated coordinates. EA retains both representations and allows either, or their agreement at a coordinate, to support the global decision.

The canonical model is

$$\boldsymbol{X} \sim N_d(\boldsymbol{\mu} ,\boldsymbol{\Sigma}),\qquad H_0:\boldsymbol \mu = \boldsymbol 0,\qquad H_1:\boldsymbol \mu \ne \boldsymbol 0,$$

with positive-definite covariance $\boldsymbol \Sigma$. The repository considers **known covariance** (Setting K) and **estimated covariance** (Setting W), in which an independent scatter matrix satisfies $\boldsymbol A\sim W_d(n,\boldsymbol \Sigma)$ with $n\ge d$.

EA combines the marginal and adjusted two-sided p-values $P_j,Q_j$ at each coordinate through a local Simes rule, then applies a Bonferroni correction across coordinates:

$$S_j=\min \lbrace 2\min(P_j,Q_j),\max(P_j,Q_j) \rbrace,\qquad P_{\mathrm{EA}}=\min\lbrace 1,d\min_j S_j\rbrace.$$

The analytic rule rejects when $P_{\mathrm{EA}}\le\alpha$. Under the stated Gaussian model and the appropriate known-covariance or independent-Wishart construction of the inputs, this rule controls the global Type I error in finite samples at level $\alpha$. The guarantee uses the model's dependence structure within each pair.

The real-data examples test $H_0: \boldsymbol \mu_1 = \boldsymbol \mu_2$ for two groups of protein profiles. Under independent Gaussian sampling with a common covariance, their scaled mean difference and pooled within-group scatter give the same canonical model.

| Folder | Contents |
|---|---|
| [`simulations/`](simulations/README.md) | Conditional Monte Carlo simulations, analytic EA comparisons, and instructions for reproducing tables and figures. |
| [`real data analysis/`](real%20data%20analysis/README.md) | Frozen TCGA measurements, p-value calculations, reference verification, and model/calibration notes. |

For each conditionally calibrated comparison, the code generates a fresh set of null reference draws conditional on the observed augmented scatter matrix. All methods share these reference draws within the replicate, and estimated quantities are refitted on each draw. The reference sampler requires only the observed pair and the Wishart degrees of freedom. In Setting K, the test scores can use the known covariance. The real-data analyses use the analytic and asymptotic calibrations described in the real-data guide.

## Reproduce the results

The [simulation guide](simulations/README.md) and its [plain-text version](simulations/README.txt) give the R commands for each table and figure. The [TCGA guide](real%20data%20analysis/README.md) covers the two protein-profile comparisons. The saved results and reference checks require only base R.

### Main paper

| Item | What it reports | Where to start |
|---|---|---|
| Table 1 | Parameters for the nine matched-pair designs | `simulation_designs()` in [EA_simulations.R](simulations/EA_simulations.R) |
| Tables 2 and 3 | Power in matched pairs, two-block alternatives and controls with known and estimated covariance | [Fixed-design results](simulations/results/fixed_R1000_B99.rds), keys `2` and `3` from `make_tables()` |
| Tables 4 and 5 | Power for a correlated module and a moving-average peak | Same fixed run, keys `4` and `5` |
| Table 6 | Wilson intervals for null rejection probabilities in the module and moving-average designs | Fixed-run null estimates and the [interval calculation](simulations/README.md) |
| Table 7 | Analytic EA versus the strongest conditionally calibrated comparator in Tables 4 and 5 | `make_table_7()` in the [simulation guide](simulations/README.md) |
| Figure 1 | Matched-pair power as correlation, dimension and amplitude vary | [Figure 1](simulations/results/figures/Figure_1.pdf) |

### Supplement

| Item | What it reports | Where to start |
|---|---|---|
| Table S1.1 | Colorectal and stomach cancer protein profiles | [TCGA inputs and analysis](real%20data%20analysis/README.md) |
| Section S2 | Statistics, estimators and calibration | [EA_methods.R](simulations/EA_methods.R) and [EA_simulations.R](simulations/EA_simulations.R) |
| Tables S3.1 and S3.2 | Wilson intervals for 12 fixed-design null groups | [Fixed-design results](simulations/results/fixed_R1000_B99.rds) |
| Table S4.1 | Fourteen broader designs, O1–O14 | `simulation_designs()` in [EA_simulations.R](simulations/EA_simulations.R) |
| Tables S5.1 and S5.2 | Power for the broader designs in the two covariance settings | [Broader results](simulations/results/broader_R1000_B99.rds), keys `S4` and `S5` from `make_tables()` |
| Figure S5.1 | Power curves for the broader designs | [Figure S5.1](simulations/results/figures/Figure_S1.pdf) |
| Tables S6.1 and S6.2 | Analytic EA, its components, pooled Bonferroni and marginal Simes in D1–D5 | [Component results](simulations/results/components_R1000.rds) and `run_component_benchmarks()` |
| Table S7.1 | Analytic EA power bound, simulated powers and exact Hotelling power in M5, C1 and C3 | [Power comparison](simulations/results/supplement/Table_S7_1.csv) and `run_power_comparison()` |
| Table S8.1 | EA, the Srivastava–Du test and four ridge choices | [Diagonal and ridge comparisons](simulations/results/supplement/Table_S8_1.csv) |
| Table S9.1 | EA, two marginal higher criticism tests, Cauchy combination and Chen–Qin | [Marginal comparisons](simulations/results/supplement/Table_S9_1.csv) |
| Section S10.4 | Gaussian power at equal size for one pair and repeated pairs | Final integration example in the [simulation guide](simulations/README.md) |

### Run from the repository root

In R, the following example displays Table 3 and reproduces Table S7.1. The power bound applies to analytic EA. The two Hotelling columns use the classical F calibration and the conditional rank calibration of the same quadratic statistic.

```r
source("simulations/EA_run.R")
fixed <- readRDS("simulations/results/fixed_R1000_B99.rds")
print(make_tables(fixed)[["3"]])

source("simulations/EA_component_benchmarks.R")
power <- run_power_comparison()
cols <- names(read.csv("simulations/results/supplement/Table_S7_1.csv"))
print(power[cols], digits = 4, row.names = FALSE)
```

In a terminal, run the first command to check all 14 TCGA p-values. The second rebuilds Tables S8.1 and S9.1 from the saved conditional ranks and checks 144 EA and MinP rejection counts.

```sh
Rscript --vanilla "real data analysis/RUN_data_analysis.R"
Rscript --vanilla simulations/EA_supplement.R
```

### Random-number streams and saved results

The conditional runs use master seed `20261118` and 99 reference draws per observed dataset. The table runs use 1,000 evaluation replicates per setting. The two figures use [200 replicates per setting](simulations/results/figure_R200_B99.rds). Tables 7 and S7.1 reuse the fixed study's observed datasets. The separate analytic component study in Tables S6.1 and S6.2 uses seed `20261119` and 1,000 replicates. All studies use level .05.

See the [replay instructions](simulations/results/supplement/README.md) for the saved seed states, paired differences and full regeneration of the reference draws. The [TCGA source notes](real%20data%20analysis/SOURCE_DATA.txt) describe data attribution and checksums.
