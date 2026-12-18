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

Start here

Use the simulation guide (simulations/README.md) or plain-text guide (simulations/README.txt) for the full table index and executable R examples. Base R is sufficient for the saved results. Acceleration with Rcpp and a C++ compiler is optional.

Main paper

* Tables 1–5 and Figure 1 cover design parameters, fixed-design power and the matched-pair curves. Start in R with source("simulations/EA_run.R") from the repository root.
* Table 6 reports null rejection intervals for the module and moving-average designs. Table 7 compares analytic EA with the best conditionally calibrated comparator in Tables 4 and 5.

Supplement

* Table S1.1 gives Gaussian probabilities by deterministic integration. The simulation guide includes a self-contained R calculation.
* Table S2.1 gives the two TCGA comparisons. Run Rscript "real data analysis/RUN_data_analysis.R" from the repository root to check the 14 values against the frozen references.
* Tables S4.1 and S4.2 report the fixed-design null intervals. Table S5.1 gives the broader designs. Tables S6.1 and S6.2 and Figure S6.1 show their power.
* Tables S7.1 and S7.2 compare analytic EA, its components and pooled procedures in D1–D5.
* Tables S9.1 and S10.1 use the shared conditional calibration described in Section S8. Run Rscript --vanilla simulations/EA_supplement.R from the repository root to rebuild the two tables (simulations/results/supplement/) from saved ranks. Add --replay to regenerate the ranks from the archived seed states. The replay guide (simulations/results/supplement/README.md) explains both modes.


evidence-adaptive-test/
├── README.md
├── README.txt
├── simulations/
│   ├── README.md
│   ├── README.txt
│   ├── EA_run.R
│   ├── EA_methods.R
│   ├── EA_simulations.R
│   ├── EA_fast.cpp
│   ├── EA_component_benchmarks.R
│   ├── EA_supplement.R
│   ├── EA_reference_bank.cpp
│   └── results/
│       ├── figures/
│       └── supplement/
└── real data analysis/
    ├── README.md
    ├── RUN_data_analysis.R
    ├── EA_unknown_covariance_realdata.R
    ├── EA_manuscript_simulations.R
    ├── TCGA_Datahub_navigation_instructions.txt
    ├── data/
    └── [reference values, checksums, and source attribution]


Reproducibility

The conditional runs use master seed 20261118 and B = 99 reference draws per observed dataset. The table runs use R = 1000 evaluation replicates per setting, and the figure runs use R = 200. The analytic component study uses seed 20261119 and R = 1000. All studies use level .05.

The simulations/results/ folder contains the saved simulation results and the PDFs for Figures 1 and S6.1. The conditional-run results record the simulation settings and random-number streams.

The real-data folder includes frozen TCGA measurements with checksum verification and upstream attribution in SOURCE_DATA.txt (real data analysis/SOURCE_DATA.txt). Data terms are recorded there separately from the analysis code.
