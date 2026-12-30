# didgpu

<!-- badges: start -->
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![r-universe](https://joshuaammons.r-universe.dev/badges/didgpu)](https://joshuaammons.r-universe.dev/didgpu)
[![Lifecycle: maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html#maturing)
<!-- badges: end -->

A GPU-capable, checkpointed hub for causal inference on panel and cross-sectional data.
Currently includes **several estimator families plus a sensitivity layer**:

- **DIDmultiplegtDYN-style** dynamic difference-in-differences (de Chaisemartin & D'Haultfoeuille 2024) — `didgpu()`. Bit-for-bit numerical equivalence with the reference [DIDmultiplegtDYN](https://cran.r-project.org/package=DIDmultiplegtDYN) package across every commonly-used option.
- **Callaway & Sant'Anna (2021)** staggered DiD with group-time ATT(g, t) — `didgpu_cs()`. All three inner estimators (OR / IPW / DR-doubly-robust), both control groups (never- / not-yet-treated), covariate adjustment, pre-treatment placebos with joint test, four aggregations (event-study / group / calendar / overall), cluster or multiplier wild bootstrap. Cross-validated against the reference [did](https://cran.r-project.org/package=did) package.
- **fect** counterfactual-prediction estimators (Liu, Wang & Xu 2024) — `didgpu_fect()` with `method = "fe"` (two-way FE), `"ife"` (interactive fixed effects, Bai 2009), and `"mc"` (matrix completion, Athey et al. 2021). Placebo + equivalence tests + CV-based lambda for MC.
- **TestMechs** (Kwon & Roth 2026) sharp test of full mediation — `didgpu_test_sharp_null()`, with the Cox-Shi method, for two or more mediator levels and clustered data.
- **HonestDiD** (Rambachan & Roth 2023) sensitivity analysis — `didgpu_honest_did()`. Bounds post-treatment effects under user-specified restrictions on pre-trend violations; reports the "breakdown" parameter at which the conclusion flips. Both `"M"` (smoothness) and `"RM"` (relative magnitudes) methods. Wraps the reference [HonestDiD](https://cran.r-project.org/package=HonestDiD) package.

Plus the **naive TWFE baseline** every applied paper reports for comparison — `didgpu_twfe()`, a two-way fixed-effects dynamic event study (distributed-lag form) with cluster-robust SEs. Its `Effect_k` / `Placebo_j` output mirrors `didgpu()` so the bias-prone TWFE estimate sits right next to the robust one. (Point estimates are equal to `lm()` to numerical precision (the help page lists two differences from `fixest`); intended as a baseline — TWFE is biased under heterogeneous effects.) And `didgpu_bacon()` — the **Goodman-Bacon (2021) decomposition** — shows *why*: it splits that TWFE estimate into its 2×2 timing-group comparisons and reports the weight resting on "forbidden" already-treated controls (the bias channel).

Pre-trends robustness, beyond the built-in placebo test: `didgpu_equivalence()` runs a TOST equivalence test (positive evidence that pre-trends are within a margin, not just "failed to reject zero"), `didgpu_joint_placebo()` runs the joint placebo test over a chosen pre-treatment window, and `didgpu_honest_did()` is the Rambachan-Roth (2023) sensitivity analysis.

Four further DiD designs round out the toolkit, each a **native reimplementation cross-checked against its reference package** (or, where none exists, validated by simulation):

- **de Chaisemartin & D'Haultfoeuille (2020)** instantaneous DID_M — `didgpu_did_static()`. Unlike the staggered-adoption methods it allows treatment to switch **on *and* off** (non-absorbing): it compares each switcher's period-over-period outcome change to same-baseline stayers and averages over all switch events, with a cluster bootstrap SE. Matches [DIDmultiplegt](https://cran.r-project.org/package=DIDmultiplegt).
- **Freyaldenhoven, Hansen & Shapiro (2019)** pre-event proxy event study — `didgpu_freyaldenhoven()`. `estimator = "OLS"` is the two-way FE event study; `estimator = "FHS"` adds an auxiliary proxy covariate and 2SLS-instruments it with a far policy lead to purge a confound that generates pre-trends. Coefficients match [eventstudyr](https://cran.r-project.org/package=eventstudyr) (OLS and FHS) to machine precision.
- **Callaway, Goodman-Bacon & Sant'Anna (2024)** continuous-treatment DiD — `didgpu_cs_continuous()`. Estimates the dose-response: level effect ATT(d) and causal response ACRT(d) = ATT′(d), via a B-spline regression of the within-unit outcome change on the dose vs a never-treated comparison; multiplier-bootstrap SEs. On two-period panels ATT(d)/ACRT(d) match [contdid](https://cran.r-project.org/package=contdid) exactly; with more periods after treatment contdid averages over them and didgpu uses the first (see its help page).
- **de Chaisemartin & D'Haultfoeuille (2024)** continuous treatment with **no stayers** — `didgpu_did_continuous()`. When the dose changes for (almost) every unit there is no pure control group, so identification is in first differences: the common trend `E[dY|dD=0]` is recovered from "quasi-stayers" (units with `dD ≈ 0`), giving the level effect `effect(d)` and the average causal response `ACR(d)`. A `"parametric"` (√n polynomial) and an experimental `"nonparametric"` (local-linear, n^{2/5}) estimator; validated by simulation against a known dose-response.

Designed for long-running econometric work: per-cell checkpointing to disk, resumable runs after crash or OOM, configurable backends (pure R, optional CUDA), and bit-for-bit numerical equivalence with the reference packages.

## Status

| Feature                                   | Status   |
|-------------------------------------------|----------|
| Binary treatment, on/off                  | ✅ done  |
| Multiple post-treatment event-times       | ✅ done  |
| Pre-treatment placebos                    | ✅ done  |
| Both switcher directions (in + out)       | ✅ done  |
| `switchers = "in"` / `"out"` restriction  | ✅ done  |
| ATE (`Av_tot_eff`, per unit of treatment) | ✅ done  |
| Cluster bootstrap (group or custom)       | ✅ done  |
| `weight=` column (weighted DiD)           | ✅ done (bit-identical to reference) |
| Per-cell checkpoint + resume              | ✅ done  |
| Reference-compatible output structure     | ✅ done  |
| Multivalued discrete treatment (3+ levels) | ✅ done (bit-identical, no extra arg needed) |
| Continuous treatment (`continuous=K`)     | ✅ done (bit-identical, k = 1, 2 tested) |
| `controls=` (covariates) — point estimates + bootstrap SEs | ✅ done (bit-identical to reference) |
| `trends_nonparam=` (per-cohort trend column) | ✅ done (bit-identical) |
| `only_never_switchers=` (strict control set) | ✅ done (bit-identical) |
| `same_switchers=` (require valid controls at every event-time) | ✅ done (bit-identical) |
| `dont_drop_larger_lower=` (non-monotone group handling) | ✅ done (bit-identical) |
| `weight=` (weighted DiD)                  | ✅ done (bit-identical) |
| `normalized=TRUE` (per-unit-of-treatment effects) | ✅ done (bit-identical; binary, multivalued, continuous; placebos too) |
| `trends_lin=TRUE` (group-specific linear trends) | ✅ done (bit-identical to reference; effects + placebos + weight + controls + normalized + sample-size columns) |
| `predict_het` (heterogeneity regression) | ✅ done (bit-identical to reference; HC1 robust SEs + joint F-test) |
| `same_switchers_pl` (placebo-side same-switchers gate) | ✅ done (bit-identical to reference) |
| `didgpu_by()` (subgroup-by-subgroup estimation) | ✅ done (wraps didgpu(); per-subgroup checkpoints) |
| `didgpu_by_path()` (treatment-trajectory subgroup analysis) | ✅ done (mirrors reference's by_path argument) |
| `n_workers=` (parallel bootstrap)         | ✅ done (bit-identical to sequential) |
| CUDA backend                              | ✅ live on **Windows and Linux/WSL** (built + verified end-to-end on an RTX 4000 Ada — Windows needs no admin rights; see GPU acceleration below) |
| Rcpp+Eigen CPU backend                    | ✅ done (binary-no-controls inner kernel in C++; bit-identical to `r`; falls back to `r` for complex options) |

For the supported subset (binary, no controls), the r-backend's output matches the reference bit-for-bit on point estimates, standard errors (analytic, from the estimator's asymptotic linear representation -- not a bootstrap approximation), the ATE, the joint nullity tests, and the four sample-size columns. See `tests/testthat/test-r-backend.R`, `test-bidirectional.R`, and `test-reference-parity.R` (100+ assertions, all green).

## GPU acceleration

The CUDA backend is built and verified end-to-end on **Windows** (native
R 4.4 + Rtools44 + a user-local CUDA toolkit — **no admin rights needed**)
and **Linux/WSL2**, on an NVIDIA RTX 4000 Ada (CUDA 12.6); results are
bit-identical across both. Set `backend = "cuda"` on a supported call to
use it; every GPU path falls back transparently to the R implementation
when CUDA is unavailable **or when the GPU would be slower** (see the
fect note below), so `backend = "cuda"` is always safe.

On Windows the GPU half ships as a separate `didgpu_cuda.dll` (built by
nvcc/MSVC) that the R-facing `didgpu.dll` (Rtools/MinGW) calls across a
pure-C ABI — see [`WINDOWS_BUILD_STATUS.md`](https://github.com/JoshuaAmmons/didgpu/blob/main/WINDOWS_BUILD_STATUS.md). A
prebuilt Windows binary (so end users skip the toolchain entirely) is in
progress.

### Where the GPU helps

- **The bootstrap of `didgpu_cs()`.** Without a GPU didgpu is much slower there
  than 'did'; with one it is about as fast, and faster from 100,000 units.

`didgpu_fect()` always runs on the CPU, whatever the backend: its GPU kernels
did not reproduce fect's iterations exactly (they stopped about 1e-6 away) and
were no faster at sizes where they could be checked.

Elsewhere the GPU makes no real difference, and `didgpu()` is often a little
slower on it. See [Performance](#performance) for the numbers. GPU results are
tested against the R code in `tests/testthat/test-cuda-equivalence-grid.R`.

## Install

**Windows + NVIDIA GPU.** There is a prebuilt binary that bundles the CUDA
runtime: no CUDA Toolkit, no compiler and no admin rights, only an NVIDIA
driver. It is **version 0.1.0 and out of date**. Many estimates and standard
errors have been corrected since (see `NEWS.md`), so use it only to try the
GPU code, and install from source for real results:

```r
install.packages(
  "https://github.com/JoshuaAmmons/didgpu/releases/download/v0.1.0/didgpu_0.1.0.zip",
  repos = NULL, type = "win.binary")
```

**Any platform, CPU baseline (always works).** From r-universe — a source
build with no GPU; every `backend = "cuda"` call transparently falls back to
the R implementation:

```r
install.packages("didgpu", repos = "https://joshuaammons.r-universe.dev")
```

**From source.** Linux/macOS pick up the GPU automatically when `nvcc` is on
PATH. Windows source GPU builds use Rtools44 + VS Build Tools + a user-local
CUDA toolkit (no admin) — see [`WINDOWS_BUILD_STATUS.md`](https://github.com/JoshuaAmmons/didgpu/blob/main/WINDOWS_BUILD_STATUS.md):

```r
install.packages("didgpu", repos = NULL, type = "source",
                 INSTALL_opts = "--no-multiarch")
```

The CUDA backend is verified on Windows and Linux/WSL (RTX 4000 Ada, CUDA
12.6); see [GPU acceleration](#gpu-acceleration) below. On any machine
without a GPU/CUDA, didgpu still works — the GPU paths fall back to R.

## Quick start

```r
library(didgpu)

# A simulated panel with known event-time profile.
p <- didgpu_simulate_panel(n_units = 100L, n_periods = 20L,
                            frac_treated = 0.6,
                            tau_profile = c(0.5, 1.0, 1.2, 1.0),
                            seed = 17L)

# Estimate ATT at horizons 1..4 with one placebo, 100 bootstrap reps,
# saving each iter to disk so we can resume if anything blows up.
fit <- didgpu(
  df = p,
  outcome   = "Y", group = "unit", time = "period", treatment = "D",
  effects   = 4L, placebo = 1L,
  bootstrap_reps = 100L,
  checkpoint_dir = "checkpoints/example",
  backend   = "r"
)

print(fit)
```

```
----------------------------------------------------------------------
       Estimation of treatment effects: Event-study effects
----------------------------------------------------------------------
             Estimate SE      LB CI   UB CI   N   Switchers
Effect_1     0.44881  0.09772 0.25728 0.64033 807 60       
Effect_2     0.97629  0.08222 0.81514 1.13744 752 60       
Effect_3     1.25838  0.09693 1.06840 1.44836 701 60       
Effect_4     1.00268  0.09319 0.82003 1.18533 657 60       

Test of joint nullity of the effects : p-value = 0.0000
----------------------------------------------------------------------
    Average cumulative (total) effect per treatment unit
----------------------------------------------------------------------
 Estimate        SE     LB CI     UB CI         N Switchers 
  0.92154   0.07082   0.78273   1.06035     1,107       240 
Average number of time periods over which a treatment effect is accumulated: 2.5000

----------------------------------------------------------------------
     Testing the parallel trends and no anticipation assumptions
----------------------------------------------------------------------
 Estimate        SE     LB CI     UB CI         N Switchers 
  0.02132   0.11009  -0.19445   0.23709       807        60
```

## Checkpoint & resume

A long bootstrap on a real panel might take an hour or more. If it crashes (OOM, power loss, kernel panic), the checkpoint directory holds every completed iter:

```
checkpoints/example/
├── meta.json         # the run's config + panel hash
├── manifest.csv      # one row per committed cell
└── cells/
    ├── b0000.rds     # point estimate
    ├── b0001.rds     # bootstrap rep 1
    └── ...
```

Re-invoking with the same call resumes:

```r
fit <- didgpu(p, ..., checkpoint_dir = "checkpoints/example", resume = TRUE)
# [didgpu] resuming checkpoints/example: 47/101 cells already done
# [didgpu] cell b=47    1.71s   (48/101 total)
# ...
```

Re-running with the same seed and config produces identical aggregated output (locked in by `test-reference-parity.R::resume yields identical aggregate`).

You can also extend an existing checkpoint with more bootstrap reps:

```r
# Started with 100 reps; want 200 without re-running the first 100.
didgpu_bootstrap_more("checkpoints/example", df = p, extra_reps = 100L)
```

Or simply re-invoke without re-stating every argument:

```r
# Reads outcome/group/time/treatment/effects/placebo/... from meta.json,
# validates that `p` has the same panel hash, resumes from where it left off.
didgpu_resume("checkpoints/example", df = p)
```

## Working with results

`didgpu()` returns a `didgpu_result` object that plays well with the
standard R model-accessor methods:

```r
fit <- didgpu(p, "Y", "unit", "period", "D",
               effects = 4L, placebo = 2L, bootstrap_reps = 100L)

coef(fit)                       # named vector of estimates
confint(fit)                    # 2-column CI matrix at the stored ci_level
vcov(fit)                       # covariance of (effects, placebos), as DIDmultiplegtDYN's
tidy(fit); glance(fit)          # broom-compatible
plot(fit)                       # base-R event-study plot with error bars
```

## Backends

```r
didgpu_backend_info()
#     backend available                                                                                notes
# 1 reference      TRUE                                                               DIDmultiplegtDYN 2.4.2
# 2         r      TRUE binary; full reference parity (controls, weight, trends_*, normalized, predict_het, ...)
# 3       cpu      TRUE                binary-no-controls effects in C++; placebos + complex options fall back to r
# 4      cuda      TRUE                                  effects only (binary, no controls); placebos use r-backend
```

- `"reference"` — delegates to `DIDmultiplegtDYN::did_multiplegt_dyn`. Always available if the reference is installed. Used as the parity oracle.
- `"r"` — standalone pure-R port using `data.table` primitives. **Bit-identical** to the reference across every commonly-used DIDmultiplegtDYN option (binary / multivalued / continuous treatment; `controls`, `weight`, `trends_nonparam`, `trends_lin`, `normalized`, `predict_het`, switcher restrictions, `only_never_switchers`, `same_switchers`, `same_switchers_pl`, `dont_drop_larger_lower`, all sample-size columns, cluster-bootstrap SEs at the same seed).
- `"cpu"` — Rcpp port of the per-event-time inner kernel for the binary-no-controls case. **Bit-identical** to the `"r"` backend. Falls back to `"r"` transparently for unsupported feature combinations (controls, weight, normalized, trends_lin, same_switchers, predict_het, continuous, trends_nonparam).
- `"cuda"` — CUDA port (nvcc + cuBLAS / cuSOLVER) of the bootstrap-heavy paths, **live** on Windows (no-admin user-local toolkit) and Linux/WSL. See [GPU acceleration](#gpu-acceleration) for where it helps. Falls back to `"r"` transparently when CUDA is unavailable **or when the GPU would be slower** (size-gated paths), so it is always safe to request.

`backend = "auto"` picks the best available, preferring cuda > cpu > r > reference.

## Performance

| Task (staggered panel, 12 periods) | Original package | didgpu, no GPU | didgpu, GPU |
|---|---|---|---|
| `didgpu()`, 1,000 units | 1.9 s, 6.6 GB | 0.5 s, 0.6 GB | 0.5 s, 0.9 GB |
| `didgpu()`, 20,000 units | 5.4 s, 9.0 GB | 4.1 s, 0.7 GB | 7.1 s, 1.0 GB |
| `didgpu()`, 100,000 units | 20 s, 22 GB | 26 s, 1.3 GB | 29 s, 1.8 GB |
| `didgpu()`, 1,000 units, 100 bootstrap draws | 538 s | 28 s (5.6 s with 12 workers) | 49 s |
| `didgpu()`, `continuous = 1`, 400 units | 8.3 s, 25 GB | 0.6 s, 0.6 GB | - |
| `didgpu_cs()`, 100,000 units | 4.0 s | 11 s | 11 s |
| `didgpu_cs()`, 5,000 units, 1,000 bootstrap draws | 0.8 s | 27 s | 1.4 s |
| `didgpu_cs()`, 100,000 units, 1,000 bootstrap draws | 15 s | 689 s | 9.3 s |
| `didgpu_cs_continuous()`, 100,000 units, 1,000 draws | 54 s | 6.8 s | - |
| `didgpu_fect()`, `mc`, 5,000 units, 30 periods | 587 s | 11 s | - |
| `didgpu_fect()`, `ife`, 5,000 units, 30 periods | 1.2 s | 2.0 s | - |

Median times on one laptop (Core Ultra 9 275HX, RTX PRO 5000 Blackwell, R 4.6.0,
December 2026) against 'DIDmultiplegtDYN' 2.4.1, 'did' 2.5.1, 'fect' 2.4.1 and
'contdid' 0.1.3, at matched settings. GB is the peak memory the R process
reserved. The packages gave the same estimates in every comparison.

In short: against 'DIDmultiplegtDYN', didgpu needs a fraction of the memory at
every size and is faster up to about 20,000 units, above all with a bootstrap or
a continuous treatment. Against 'did', `didgpu_cs()` is two to three times
slower. `didgpu(..., n_workers = N)` runs the bootstrap in `N` processes with the
same results.

## Numerical equivalence with the reference

For every commonly-used DIDmultiplegtDYN option, the r-backend agrees with `DIDmultiplegtDYN::did_multiplegt_dyn` on:

- Per-event-time DID estimates (`Effects[, 1]`) — exact match (max abs diff `< 1e-10` across all tested seeds, panel shapes, and option combinations)
- Per-event-time placebo estimates (`Placebos[, 1]`) — exact match
- ATE (`Av_tot_eff`) — match to within a few machine epsilon
- Standard errors, CIs and joint nullity tests — analytic, matching to within a few machine epsilon (clustered and unclustered)
- Sample size columns (`N`, `Switchers`, `N.w`, `Switchers.w`) — exact match
- `predict_het` regression block (`Estimate`, `SE`, `t`, `LB`, `UB`, `N`, `pF`) — exact match within 1e-10
- Bootstrap SEs — `didgpu(..., bootstrap_reps = B, seed = s)` draws the same replicates as `did_multiplegt_dyn(..., bootstrap = list(B, s))`, so the bootstrap SEs match too (clustered or not)

This is enforced by a test suite (about 2,800 tests across 86 files) plus an adversarial fuzz harness (`tests/testthat/test-fuzz.R`) that compares both backends on randomized panels across many shapes and option combinations. Run with `Sys.setenv(DIDGPU_FUZZ_N = "100")` for a deep local validation pass.

The other estimators are held to their reference packages the same way: `didgpu_cs()` to 'did' (GitHub 2.5.1.906), `didgpu_fect()` and its placebo test to 'fect' 2.4.5 (bootstrap SEs included), `didgpu_freyaldenhoven()` to 'eventstudyr', `didgpu_bacon()` to 'bacondecomp', `didgpu_cs_continuous()` to 'contdid', `didgpu_did_static()` to 'DIDmultiplegt', `didgpu_twfe()` to `lm()`, `didgpu_honest_did()` to 'HonestDiD' and `didgpu_test_sharp_null()` to 'TestMechs'. Where didgpu departs from a reference on purpose, NEWS.md says why.

## Internals

The package design (call graph, kernel formulas, where bugs would hide) is documented in [`inst/doc/reference_internals.md`](https://github.com/JoshuaAmmons/didgpu/blob/main/inst/doc/reference_internals.md). That document was derived from a careful read of every line of the reference package source; it doubles as the spec for any future backend port.

## Citation

```r
citation("didgpu")
```

didgpu is a reimplementation of published estimators. Please cite the package
**and** the original method paper(s) you use — de Chaisemartin &
D'Haultfoeuille (2020, 2024); Callaway & Sant'Anna (2021); Callaway,
Goodman-Bacon & Sant'Anna (2024); Liu, Wang & Xu (2024); Goodman-Bacon (2021);
Freyaldenhoven, Hansen & Shapiro (2019); Rambachan & Roth (2023); Kwon & Roth
(2026). See `?<function>` for the relevant reference in each estimator's help
page.

## License

GPL-3. Some code is adapted from
[DRDID](https://cran.r-project.org/package=DRDID) (GPL-3) and
[DIDmultiplegtDYN](https://cran.r-project.org/package=DIDmultiplegtDYN) (MIT);
the installed file `COPYRIGHTS` lists what and whose.
