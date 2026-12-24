Evidence-adaptive global test (EA)

The test combines two-sided marginal and precision-adjusted p-values at
each coordinate by the two-input Simes rule. If the inputs are P and Q,
the local p-value is min(2 min(P,Q), max(P,Q)). The analytic global rule
rejects if any local p-value is at most alpha/d.

In Setting K the covariance is known. In Setting W a separate Wishart
scatter matrix with n degrees of freedom supplies the covariance estimate.
The conditional simulations hold A* = A + XX^T fixed and use the same
reference pairs for all scores within a replicate. The TCGA calculations
use the calibrations described in real data analysis/README.md.

REPRODUCE THE RESULTS

The simulation guide (simulations/README.md) and its plain-text version (simulations/README.txt) give the R commands for each table and figure. The TCGA guide (real data analysis/README.md) covers the two protein-profile comparisons. The saved results and reference checks require only base R.

MAIN PAPER

Table 1  Parameters for the nine matched-pair designs
    simulation_designs() in EA_simulations.R (simulations/EA_simulations.R)

Tables 2 and 3  Power in matched pairs, two-block alternatives and controls with known and estimated covariance
    Fixed-design results (simulations/results/fixed_R1000_B99.rds), keys 2 and 3 from make_tables()

Tables 4 and 5  Power for a correlated module and a moving-average peak
    Same fixed run, keys 4 and 5

Table 6  Wilson intervals for null rejection probabilities in the module and moving-average designs
    Fixed-run null estimates and the interval calculation (simulations/README.md)

Table 7  Analytic EA versus the strongest conditionally calibrated comparator in Tables 4 and 5
    make_table_7() in the simulation guide (simulations/README.md)

Figure 1  Matched-pair power as correlation, dimension and amplitude vary
    Figure 1 (simulations/results/figures/Figure_1.pdf)


SUPPLEMENT

Table S1.1  Colorectal and stomach cancer protein profiles
    TCGA inputs and analysis (real data analysis/README.md)

Section S2  Statistics, estimators and calibration
    EA_methods.R (simulations/EA_methods.R) and EA_simulations.R (simulations/EA_simulations.R)

Tables S3.1 and S3.2  Wilson intervals for 12 fixed-design null groups
    Fixed-design results (simulations/results/fixed_R1000_B99.rds)

Table S4.1  Fourteen broader designs, O1–O14
    simulation_designs() in EA_simulations.R (simulations/EA_simulations.R)

Tables S5.1 and S5.2  Power for the broader designs in the two covariance settings
    Broader results (simulations/results/broader_R1000_B99.rds), keys S4 and S5 from make_tables()

Figure S5.1  Power curves for the broader designs
    Figure S5.1 (simulations/results/figures/Figure_S1.pdf)

Tables S6.1 and S6.2  Analytic EA, its components, pooled Bonferroni and marginal Simes in D1–D5
    Component results (simulations/results/components_R1000.rds) and run_component_benchmarks()

Table S7.1  Analytic EA power bound, simulated powers and exact Hotelling power in M5, C1 and C3
    Power comparison (simulations/results/supplement/Table_S7_1.csv) and run_power_comparison()

Table S8.1  EA, the Srivastava–Du test and four ridge choices
    Diagonal and ridge comparisons (simulations/results/supplement/Table_S8_1.csv)

Table S9.1  EA, two marginal higher criticism tests, Cauchy combination and Chen–Qin
    Marginal comparisons (simulations/results/supplement/Table_S9_1.csv)

Section S10.4  Gaussian power at equal size for one pair and repeated pairs
    Final integration example in the simulation guide (simulations/README.md)


RUN FROM THE REPOSITORY ROOT

In R, the following example displays Table 3 and reproduces Table S7.1. The power bound applies to analytic EA. The two Hotelling columns use the classical F calibration and the conditional rank calibration of the same quadratic statistic.

source("simulations/EA_run.R")
fixed <- readRDS("simulations/results/fixed_R1000_B99.rds")
print(make_tables(fixed)[["3"]])

source("simulations/EA_component_benchmarks.R")
power <- run_power_comparison()
cols <- names(read.csv("simulations/results/supplement/Table_S7_1.csv"))
print(power[cols], digits = 4, row.names = FALSE)

In a terminal, run the first command to check all 14 TCGA p-values. The second rebuilds Tables S8.1 and S9.1 from the saved conditional ranks and checks 144 EA and MinP rejection counts.

Rscript --vanilla "real data analysis/RUN_data_analysis.R"
Rscript --vanilla simulations/EA_supplement.R

RANDOM-NUMBER STREAMS AND SAVED RESULTS

The conditional runs use master seed 20261118 and 99 reference draws per observed dataset. The table runs use 1,000 evaluation replicates per setting. The two figures use 200 replicates per setting (simulations/results/figure_R200_B99.rds). Tables 7 and S7.1 reuse the fixed study's observed datasets. The separate analytic component study in Tables S6.1 and S6.2 uses seed 20261119 and 1,000 replicates. All studies use level .05.

See the replay instructions (simulations/results/supplement/README.md) for the saved seed states, paired differences and full regeneration of the reference draws. The TCGA source notes (real data analysis/SOURCE_DATA.txt) describe data attribution and checksums.
