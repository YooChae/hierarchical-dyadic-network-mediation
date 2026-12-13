# Hierarchical Dyadic Network Mediation Model with Zero-Inflated Ordinal Friendship Transitions

**Chaewon Yoo, Mireu Lee, Gwanghee Kim, Seungju Lee, Minjeong Jeon, and Ick Hoon Jin**

This repository contains the replication code accompanying the manuscript.

The code includes the R and Rcpp implementation of the proposed hierarchical dyadic network mediation model, the empirical application, the simulation study, and sensitivity analyses.

| Directory | Contents |
| --- | --- |
| `analysis/` | Entry points for the synthetic example, RECENS analysis, and simulation |
| `R/`, `src/` | Data preparation, Rcpp samplers, posterior g-computation, and diagnostics |
| `config/` | Simulation conditions and case IDs |
| `figures/` | Statistical visualizations and table exports |

Run all commands from the repository root.

## Setup

Use R with a C++ toolchain that can build R packages and run `Rcpp::sourceCpp()`. Install the R dependencies once.

```r
install.packages(c("Rcpp", "RcppArmadillo", "HDInterval", "posterior", "coda"))
```

Figure and table rendering uses Python 3.11 and the packages in `requirements.txt`.

```text
python -m pip install -r requirements.txt
```

The reference environment was Ubuntu 22.04, R 4.3.1, and GCC 11.4.0, with Rcpp 1.0.14, RcppArmadillo 14.4.3.1, HDInterval 0.2.4, posterior 1.6.0, and coda 0.19.4.1.

## Run the synthetic example

```text
Rscript --vanilla analysis/synthetic.R
```

This generates a small synthetic network, compiles both samplers, runs short joint MCMC fits, and evaluates mediation contrasts over the disturbance-correlation grid. It also runs the friendship-transition predictive check and compares two implementations of the risk integral. CSV files and a plot are written to `results/synthetic/`. The short chains are for checking installation and execution.

## Empirical application

### Data availability

The empirical application uses the RECENS *Wired into Each Other* data. The UK Data Service distributes the safeguarded files to registered users for noncommercial use under its End User Licence. [ReShare study 855460](https://reshare.ukdataservice.ac.uk/855460/) · [End User Licence](https://ukdataservice.ac.uk/app/uploads/cd137-enduserlicence.pdf)

- Vörös, A., Boda, Z., Néray, B., Pál, J., Kisfalusi, D., Samu, F., Vit, E., Radó, M., Habsz, L., Csaba, Z., Lőrincz, L., Mandácskó, E., Panyik, B., Varga, K., Mezei, G., Makovi, K., Boldvai-Pethes, L., Havelda, A., Bartus, T., and Takács, K. (2022). *Wired into Each Other: Network Dynamics of Adolescents in Hungarian Secondary Schools: 2010–2013*. Data collection, UK Data Service. [DOI 10.5255/UKDA-SN-855460](https://doi.org/10.5255/UKDA-SN-855460)
- Vörös, A., Boda, Z., Csaba, Z. L., Kisfalusi, D., Radó, M., Varga, K., and Takács, K. (2024). Studying school communities as multiplex dynamic networks: The “RECENS Wired into Each Other” dataset, 2010–2013. *Connections*, 44(1), 246–251. [DOI 10.21307/connections-2019.045](https://doi.org/10.21307/connections-2019.045)

### Run the RECENS analysis

Extract the data outside the repository. Set `RECENS_DATA_DIR` to the directory containing these files and subdirectory, or to its parent if the directory is named `RECENS_Wired_into_each_other-Data_files`.

```text
RECENS_students_dataset_w1234.csv
RECENS_teachers_dataset_w1234.csv
RECENS_networks_dataset_w1234/
```

For example, set the variable in a POSIX shell with `export RECENS_DATA_DIR="/path/to/extracted/data"` or in PowerShell with `$env:RECENS_DATA_DIR = 'C:\path\to\extracted\data'`.

```text
Rscript --vanilla analysis/recens.R
python figures/render.py recens
```

The first command prepares the sample, fits the primary ordering and the New–Kept exchange with classroom-specific additional-zero intercepts, fits the common-intercept model for the predictive comparison, and writes estimates and diagnostics under `results/recens/`. It uses four chains per model with 100,000 iterations per chain, discards 50,000 iterations, and retains every twentieth draw. Class-level, upper-level, and equal-class contrasts use the stored joint draws. The upper-level risks are standardized over the outcome dyads. The equal-class risks average the classroom risks within each draw.

To run stages separately, prepare the data first. Each `fit` command accepts a variant (`primary`, `swapped`, or `common`) and one chain number (1–4). Run all four chains of all three variants before summarizing. Successful chain files are reused on rerun.

```text
Rscript --vanilla analysis/recens.R prepare
Rscript --vanilla analysis/recens.R fit primary 1
Rscript --vanilla analysis/recens.R summarize
```

## Simulation study

The design crosses five ordinary-component profiles and six target mean additional-zero probabilities, with 100 replications per condition. Each simulated dataset contains 20 classrooms. Each case uses one 100,000-iteration joint MCMC chain with 50,000 burn-in iterations and thinning by 20. `config/simulation_design.csv` records the case identifiers and their conditions. Generation and fitting retain the original seeds by replication and condition.

```text
Rscript --vanilla analysis/simulation.R
python figures/render.py simulation
```

The full study runs 3,000 fits and needs substantial computing time and storage for posterior draws. The following commands show how to run one case or an inclusive range. Independent sessions can work on disjoint ranges. Completed postprocessing files and completed fits are reused. Once all cases are complete, run `summarize` to generate the coverage, accuracy, and sensitivity tables under `results/simulation/`.

```text
Rscript --vanilla analysis/simulation.R fit 1
Rscript --vanilla analysis/simulation.R fit 2 10
Rscript --vanilla analysis/simulation.R summarize
```

## Figures and tables

The figure commands generate statistical plots under `results/figures/` and numeric table CSVs under `results/tables/`. Run `python figures/render.py all` after completing both analyses. The table shows the plots provided and the data available for checking supplementary simulation intervals.

To render Figure S17 alone, run `python figures/render.py s17` after the simulation summary step. It reads `results/simulation/rho_conditions.csv` and writes one sensitivity plot per ordinary-component profile to `results/figures/supplementary/figS17/`.

| Manuscript result | Repository output |
| --- | --- |
| Observed sample patterns (Fig. 2, Figs. S1–S2) | Descriptive plots and summaries in `results/recens/` |
| Classroom and upper-level effects (Fig. 4, Fig. S6) | Effect and interval plots and `results/recens/{primary,swapped}/figure_stats.csv` |
| Posterior predictive checks (Fig. 5, Figs. S3–S4) | Network and outcome predictive plots and summaries in `results/recens/` |
| RECENS sensitivity analysis (Fig. 6, Fig. S5) | Upper-level and equal-class sensitivity plots and `results/recens/primary/{upper_rho,equal_class_rho}.csv` |
| Simulation performance and sensitivity (Figs. 7–8, Fig. S17) | Performance and sensitivity plots, `results/simulation/metrics.csv`, and `results/simulation/rho_conditions.csv` |
| Simulation intervals underlying Figs. S7–S16 | Interval endpoints in `results/simulation/class_effects.csv.gz` and verified coverage counts in `results/tables/interval_plot_coverage.csv` |
| Tables 1–2 and S1–S5 | Numeric exports in `results/tables/` |

Code and output paths are relative to the repository root. Keep the extracted RECENS files and the local `results/` directory out of public distribution.

## Notation in saved objects

`D` is the observed friendship transition, `M` the continuous mediator, `C` the dyadic covariates, and `U` the student positions. The saved `cutpoints` are the three finite ordinal thresholds. `m_k` and `Sigma_k` are the classroom position mean and covariance. `theta_k` holds classroom outcome coefficients, and `theta` and `Sigma_theta` are their upper-level mean and covariance. `b_pi` holds classroom additional-zero intercept deviations and `sigma_pi` their standard deviation. `tau_alpha2` and `tau_delta2` are between-classroom variances, and `phi` is the mediator residual precision.

The readers in `R/settings.R` recognize earlier field names in saved classroom inputs and posterior files.

## Methodological references

- Albert, J. H., and Chib, S. (1993). Bayesian analysis of binary and polychotomous response data. *Journal of the American Statistical Association*, 88(422), 669–679. [DOI 10.1080/01621459.1993.10476321](https://doi.org/10.1080/01621459.1993.10476321)
- Hoff, P. D. (2005). Bilinear mixed-effects models for dyadic data. *Journal of the American Statistical Association*, 100(469), 286–295. [DOI 10.1198/016214504000001015](https://doi.org/10.1198/016214504000001015)
- Polson, N. G., Scott, J. G., and Windle, J. (2013). Bayesian inference for logistic models using Pólya–Gamma latent variables. *Journal of the American Statistical Association*, 108(504), 1339–1349. [DOI 10.1080/01621459.2013.829001](https://doi.org/10.1080/01621459.2013.829001)
- Imai, K., Keele, L., and Yamamoto, T. (2010). Identification, inference and sensitivity analysis for causal mediation effects. *Statistical Science*, 25(1), 51–71. [DOI 10.1214/10-STS321](https://doi.org/10.1214/10-STS321)

The Devroye Pólya–Gamma sampler follows the BayesLogit reference implementation, copyright Nicholas Polson, James Scott, and Jesse Windle (2012–2019), distributed under GPL-3.0-or-later. [BayesLogit source](https://github.com/jwindle/BayesLogit/blob/main/src/PolyaGamma.cpp)
