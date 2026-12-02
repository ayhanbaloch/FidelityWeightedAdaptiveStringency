# fwas <img src="https://img.shields.io/badge/R-%3E%3D4.2-blue?logo=r&logoColor=white" align="right"/> <img src="https://img.shields.io/badge/license-GPL--3-green" align="right"/> <img src="https://img.shields.io/badge/version-0.1.0-orange" align="right"/>

> **Fidelity-Weighted Adaptive Stringency** — decision-theoretically optimal significance thresholds for biomedical research

---

## Overview

Classical significance thresholds (α = 0.05, 5 × 10⁻⁸) are fixed conventions that ignore the specific context of each study. **FWAS** replaces them with a threshold derived from first principles:

> *How much evidence should I require before I act — given what I know about the probability this hypothesis is true, how well my study measures what it claims to measure, and the consequences of being wrong?*

The answer is the **Field Equation**:

$$\Lambda(z^*) = K, \quad \text{where} \quad \Lambda(z) = \int \ell(\theta) \cdot \exp\!\left(z\theta\nu - \tfrac{\theta^2\nu^2}{2}\right) g(\theta)\, d\theta$$

| Symbol | Meaning |
|--------|---------|
| K = (1−π)/π | Prior odds against a true effect |
| ν = F · √(e · I_n) | Fidelity-adjusted statistical information |
| ℓ(θ) | Loss-ratio: cost of a false positive vs. false negative |
| g(θ) | Prior distribution over true effect sizes |
| α\* = 1 − Φ(z\*) | **The FWAS threshold** |

---

## Key Features

- **Full integral-based Field Equation** solved via 40-point Gauss-Hermite quadrature + bisection
- **Empirical Prior Plausibility Model (EPPM)** — per-hypothesis π estimated from replication data, not assumed
- **Fidelity via Wright path-tracing** on a causal DAG with composite reliability correction
- **Loss function** grounded in Net Health Benefit with asymmetric κ_FP / κ_FN error weights
- **g_ref** fitted as a BIC-selected zero-mean normal mixture from historical effect sizes
- **g_MAP** via REML random-effects meta-analysis — no ad-hoc hyperpriors
- **Joint uncertainty** via trial-level cluster bootstrap (not parametric approximation)
- **GWAS mode** with per-SNP π override and LD-attenuation of F_DAG
- **Shiny app** (FWAS Studio) for interactive threshold exploration

---

## Installation

```r
# Install dependencies first
install.packages(c("igraph", "survival", "lme4", "Matrix"))

# Install fwas from GitHub
# install.packages("remotes")
remotes::install_github("ayhanbaloch/fwas")
```

---

## Quick Start

### RCT workflow

```r
library(fwas)

# Define your study inputs
inp <- fwas_inputs(
  n              = 400,          # total sample size
  endpoint_type  = "continuous",
  pi_prior       = 0.20,         # prior plausibility (or use fit_eppm())
  r              = 0.05,         # discount rate
  kappa_FP       = 0.10,         # false-positive error weight
  kappa_FN       = 0.30,         # false-negative error weight
  lambda         = 15,           # expected benefit duration (years)
  F_DAG          = 0.85,         # DAG structural fidelity
  F_CR           = 0.90          # composite reliability
)

# Run the full FWAS pipeline
result <- fwas_rct(inp)

# Your study-specific α threshold
result$alpha_point   # e.g. 0.021

# See the full output
print(result)
summary(result)
plot(result)
```

### Point calculation (no data needed)

```r
# Compute α* directly from parameters
alpha_point(
  nu         = 10,       # ν = F·√(e·I_n)
  loss_fn_vec = loss_fn(
    benefit_fn = function(theta) theta,
    r = 0.05, kappa_FP = 0.1, kappa_FN = 0.3,
    h = 0, c = 0, lambda = 15
  ),
  g_params   = list(mu = 0.5, tau = 0.0, eta0 = Inf, eta1 = 0),
  pi_prior   = 0.20
)
# $alpha_star  →  0.021
# $zstar       →  2.04
```

### GWAS workflow

```r
result_gwas <- fwas_gwas(
  inputs = inp,
  gwas_params = list(
    pi_gwas        = 1e-4,    # per-SNP prior (overrides EPPM)
    sigma_ref_gwas = 0.10,    # log-OR reference scale
    ld_r2          = 0.85     # LD proxy attenuation
  )
)
result_gwas$alpha_point   # much smaller than 5e-8 or much larger, context-dependent
```

---

## Package Structure

```
fwas/
├── R/
│   ├── core/           # Field equation, quadrature, root-finding, robust threshold
│   ├── effect_dist/    # g_ref (EM mixture), g_MAP (REML), mixture weights
│   ├── eppm/           # EPPM deconvolution, evidence dimensions, DAG scoring
│   ├── fidelity/       # Wright path-tracing, composite reliability, G-theory
│   ├── loss/           # NHB, loss function, error lifetime, κ estimation
│   ├── simulation/     # Golden tests, scenario simulation, coverage
│   ├── uncertainty/    # Cluster bootstrap, parametric sensitivity
│   ├── utils/          # Constants, input validation, warnings
│   ├── workflows/      # fwas_rct(), fwas_gwas() — full pipelines
│   └── fwas.R          # Main entry point + plotting helpers
├── app/                # FWAS Studio Shiny app
│   ├── app.R
│   ├── ui.R
│   └── server.R
└── tests/testthat/     # 56 unit tests including 8 golden cases
```

---

## Golden Tests

All results verified analytically to tolerance 10⁻⁴:

| Scenario | π | ν | z\* | α\* |
|----------|---|---|-----|-----|
| Point mass, ℓ̄=1, μ=0.5 | 0.50 | 10 | 2.5000 | 6.21×10⁻³ |
| Point mass, ℓ̄=1, μ=0.5 | 0.05 | 10 | 3.0889 | 1.00×10⁻³ |
| Normal g, ℓ̄=2, μ=0.3, τ=0.20 | 0.30 | 8 | 1.3698 | 0.085 |
| Normal g, ℓ̄=1, μ=0.4, τ=0.15 | 0.10 | 6 | 2.2366 | 0.013 |
| Normal g, ℓ̄=0.5, μ=0.2, τ=0.10 | 0.60 | 12 | 1.3770 | 0.084 |

```r
# Run all golden tests yourself
fwas_golden_tests(tol = 1e-4)
```

---

## Running the Shiny App (FWAS Studio)

```r
shiny::runApp("app/")
```

Requires: `shiny`, `bslib`, `DT`, `plotly`, `shinyWidgets`

---

## Mathematical Reference

The full derivation is in:

> Murtaza, M. A. (2026). *Fidelity-Weighted Adaptive Stringency: A Decision-Theoretic Framework for Optimal Significance Thresholds in Biomedical Research.* (Manuscript in preparation.)

---

## Citation

```bibtex
@software{fwas2026,
  author  = {Murtaza, Muhammad Ayhan},
  title   = {{fwas}: Fidelity-Weighted Adaptive Stringency},
  year    = {2026},
  url     = {https://github.com/ayhanbaloch/fwas},
  version = {0.1.0}
}
```

---

## License

GPL-3 © Muhammad Ayhan Murtaza
