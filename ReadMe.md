# Uplift Modeling & Heterogeneous Treatment Effect Estimation

Estimating conditional average treatment effects (CATE / uplift) on a **1.4M-user digital advertising incrementality experiment** to guide cost-efficient, incrementality-based user targeting.

> **Repository Status:** This repository is currently being refactored from our original 2022 R implementation (co-authored with Heqiao Ruan) into clean, reproducible scripts with corrected off-policy evaluation and Qini/AUUC benchmarks. Core findings from the original study are summarized below; cleaned code and validation plots will be pushed shortly.

---

## Business Problem

In marketing and CRM growth campaigns, predicting *who is likely to convert* (response modeling) wastes budget on **Sure Things** (users who would visit/convert organically) and risks irritating **Sleeping Dogs** (users negatively affected by exposure).

This project estimates the **incremental lift** of ad exposure for each user:

$$\tau(x) = \mathbb{E}\big[Y(1) - Y(0) \mid X = x\big]$$

so that treatment budget can be prioritized toward **Persuadables**—users with the highest net positive response to treatment.

---

## Dataset

* **Source:** [Criteo AI Lab Uplift Modeling Dataset](https://ailab.criteo.com/criteo-uplift-prediction-dataset/) (13M total rows; ~1.40M random subset sampled: `1,397,959` users)
* **Design:** Large-scale randomized ad experiment observed over a 2-week test window with an imbalanced treatment allocation (~85% treated, ~15% control)
* **Features:** 12 anonymized pre-treatment covariates (`f0`–`f11`)
* **Target Outcome:** Binary `visit` indicator (~4.7% overall visit rate; `conversion` ~0.3% and `exposure` ~3.1% also present in raw data)

---

## Methodology

We compared interpretable subgroup partitioning, nonparametric causal forests, and meta-learner approaches for CATE estimation under imbalanced treatment assignment:

1. **Honest Causal Tree** (`causalTree`)
   * 40% / 40% / 20% split for tree construction ($\mathcal{S}^{tr}$), unbiased leaf-effect estimation ($\mathcal{S}^{est}$), and holdout evaluation ($\mathcal{S}^{te}$)
   * Cross-validated pruning via Transformed Outcome Tree (TOT) criterion with robust linear regression inference (`estimatr::lm_robust`) and covariate heterogeneity F-tests across leaves
2. **Causal Forest** (`grf`)
   * Nonparametric honest ensemble (200 trees) with out-of-bag CATE estimates, asymptotic variance estimation, and propensity score overlap diagnostics
   * Variable importance ranking to identify primary drivers of treatment effect heterogeneity
3. **Meta-Learners & Sensitivity Analysis** (`xgboost`, `grf`)
   * T-Learner vs. X-Learner comparisons designed to handle the 85/15 treatment imbalance by imputing counterfactual treatment effects and combining stage-2 estimators via propensity weighting
   * Leave-one-covariate-out sensitivity analysis (`1 - corr(tau_full, tau_-j)`) to verify feature stability
4. **Uplift Evaluation Framework**
   * Prioritization ranking and cumulative uplift / Qini curve evaluation against random targeting (plus planned Doubly Robust / IPS off-policy evaluation)

---

## Key Findings

### 1. Interpretable Targeting Segments (Honest Causal Tree)

The pruned Honest Causal Tree cleanly segmented users into three distinct uplift tiers using only two features (`f3` and `f6`):

| Segment Rule | Population Share | Estimated Uplift (CATE) | Std. Error | Targeting Interpretation |
| :--- | :---: | :---: | :---: | :--- |
| `f3 < 2.8` | **10%** | **0.064** (+6.4 pp) | 0.0039 | **High-value Persuadables** (~6.4× weighted average lift) |
| `f3 >= 2.8` and `f6 < -9.5` | **9%** | **0.014** (+1.4 pp) | 0.0027 | Moderate incremental lift |
| `f3 >= 2.8` and `f6 >= -9.5` | **81%** | **0.0028** (+0.28 pp) | 0.0007 | Near-zero lift (low ROI under budget constraints) |

*Note: Weighted average CATE across the three segments is ~0.0099 (~0.99 pp), making the top 10% segment roughly **6.4×** the population-average incremental lift.*

### 2. Heterogeneity Drivers (Causal Forest)

Causal Forest variable importance reinforced the tree splits, identifying **`f3`**, **`f9`**, **`f8`**, and **`f6`** as the dominant features driving treatment effect heterogeneity.

---

## Planned Refactoring & Next Steps

* [ ] Clean, reproducible pipeline (R & Python / `econml` / `scikit-uplift`) with fixed random seeds and strict train/val/test separation
* [ ] Verified **T-Learner**, **X-Learner**, **DR-Learner**, and **Causal Forest** benchmark table
* [ ] Corrected **Qini / Uplift Curve**, **AUUC**, and decile-level lift bar charts
* [ ] **Off-Policy Evaluation (IPS / Doubly Robust)** comparing learned targeting policies against global and random baselines

---

## References

* Athey, S., & Imbens, G. (2016). *Recursive partitioning for heterogeneous causal effects.* PNAS, 113(27), 7353–7360.
* Athey, S., Tibshirani, J., & Wager, S. (2019). *Generalized random forests.* The Annals of Statistics, 47(2), 1148–1178.
* Künzel, S. R., Sekhon, J. S., Bickel, P. J., & Yu, B. (2019). *Metalearners for estimating heterogeneous treatment effects using machine learning.* PNAS, 116(10), 4156–4165.
* Gutierrez, P., & Gérardy, J. Y. (2017). *Causal inference and uplift modelling: A review of the literature.* JMLR Workshop and Conference Proceedings, 67, 1–13.

## Acknowledgments

Original course project collaborated with Heqiao Ruan (University of Pittsburgh, Dec. 2022).