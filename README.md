<!-- Generated from README.Rmd by knitr::knit("README.Rmd"); edit that file. Numbers come from the package, paper/benchmarks/results.csv and the tests. -->


# didgpu

didgpu estimates difference-in-differences models in R: it compares how
outcomes changed for units that received a treatment with how they changed
for units that did not, when units start treatment at different times or
effects change over time. It implements six published estimators behind one
interface, and checks five of them against the R packages written by their
authors. In benchmarks, R reserved a tenth as much memory or less for its
dynamic estimator as for the original package, and long bootstraps can save
their progress to disk and resume after a crash.

## When to use it, and when not

Use didgpu if `DIDmultiplegtDYN` runs out of memory, if a crash during a long
bootstrap would cost you hours, or if you want several estimators with one
interface.

Use the original package for features didgpu lacks (such as covariates in
`fect`), if a referee asks for it, or for speed on large panels without a
bootstrap, where `DIDmultiplegtDYN` and `did` were faster; without a GPU, the
bootstrap of `didgpu_cs()` is also much slower than `did`'s.

## Install

didgpu is not on CRAN yet (checked on 1 January 2027). Install it from r-universe, which builds the latest version on GitHub:

```r
install.packages("didgpu", repos = c("https://joshuaammons.r-universe.dev",
                                     "https://cloud.r-project.org"))
```

This gives a binary on macOS and Windows; on Linux it compiles from source, so
a C++ compiler is needed (r-universe's [Ubuntu binaries](https://docs.r-universe.dev/install/binaries.html)
avoid that). No GPU is needed; see the [installation chapter](https://didgpu.joshuadammons.com/chapters/01-installation.html).

## Example

A simulated panel of 60 units over 12 periods; the true effects are 0.5, 1.0,
1.2, 1.0 and 0.8 in the first five periods of treatment:


``` r
library(didgpu)
panel <- didgpu_simulate_panel(n_units = 60, n_periods = 12, frac_treated = 0.6,
                               min_treat_period = 4, max_treat_period = 9,
                               tau_profile = c(0.5, 1.0, 1.2, 1.0, 0.8),
                               sigma = 0.4, seed = 17)
fit <- didgpu(panel, "Y", "unit", "period", "D", effects = 5, placebo = 3,
              graph_off = TRUE)
didgpu_tidy(fit)[, c("term", "estimate", "conf.low", "conf.high")]
#>        term estimate  conf.low conf.high
#> 1  Effect_1   0.4683  0.243153    0.6935
#> 2  Effect_2   1.0367  0.824348    1.2491
#> 3  Effect_3   1.2897  1.059233    1.5202
#> 4  Effect_4   1.0948  0.920008    1.2696
#> 5  Effect_5   0.8500  0.605456    1.0945
#> 6       ATE   0.9519  0.783105    1.1207
#> 7 Placebo_1   0.0412 -0.134155    0.2166
#> 8 Placebo_2   0.2234  0.024853    0.4219
#> 9 Placebo_3   0.2371  0.003926    0.4703
```

`Effect_1` to `Effect_5` estimate the effect in the first to fifth period of
treatment, and all five
of their 95% intervals contain the true effect. The placebos repeat the
comparison before treatment, where the true effect is zero, yet
two
of their three intervals exclude zero; the
[documentation](https://didgpu.joshuadammons.com/chapters/11-bootstrap-and-clustering.html)
shows why this happens often in small panels.

## The estimators

| Function | Method | Checked against |
|---|---|---|
| `didgpu()` | de Chaisemartin and D'Haultfœuille (2024), event-study effects for binary, multivalued or continuous treatments that may switch on and off | `DIDmultiplegtDYN` |
| `didgpu_cs()` | Callaway and Sant'Anna (2021), group-time effects for staggered adoption | `did` |
| `didgpu_fect()` | Liu, Wang and Xu (2024), fixed effects, interactive fixed effects and matrix completion (Athey, Bayati, Doudchenko, Imbens and Khosravi 2021) counterfactual estimators | `fect` |
| `didgpu_did_static()` | de Chaisemartin and D'Haultfœuille (2020), instantaneous effects of a treatment that switches on and off | `DIDmultiplegt` |
| `didgpu_cs_continuous()` | Callaway, Goodman-Bacon and Sant'Anna (2024), dose-response with an untreated group | `contdid` |
| `didgpu_did_continuous()` | de Chaisemartin, D'Haultfœuille and Vazquez-Bare (2024), continuous treatment with no stayers | none; simulations only |

Also: `didgpu_honest_did()` (Rambachan and Roth 2023), `didgpu_freyaldenhoven()`
(Freyaldenhoven, Hansen and Shapiro 2019), `didgpu_bacon()` (Goodman-Bacon 2021).

## Speed and memory

| Task | Original package | didgpu on the CPU | didgpu on the GPU |
|---|---|---|---|
| `didgpu()`, 1,000 units | 1.9 s, 6.6 GB | 0.5 s, 0.6 GB (`"cpu"`) | 0.5 s, 0.9 GB |
| `didgpu()`, 100,000 units | 20 s, 22 GB | 25 s, 1.3 GB (`"cpu"`) | 29 s, 1.8 GB |
| `didgpu()`, 1,000 units, 100 bootstrap draws | 538 s | 28 s (`"r"`) | 49 s |
| `didgpu_cs()`, 100,000 units | 4.0 s | 11 s (`"r"`) | 11 s |
| `didgpu_cs()`, 5,000 units, 1,000 bootstrap draws | 0.8 s | 27 s (`"r"`) | 1.4 s |

Median times and peak memory reserved by R, on 20 December 2026 with a version
before 0.2.2, on one laptop (Core Ultra 9 275HX, RTX PRO 5000 Blackwell,
R 4.6.0), against `DIDmultiplegtDYN` 2.4.1 and `did` 2.5.1, on simulated panels
with 12 periods; `didgpu_cs()` and `did` used the doubly robust estimator and
a multiplier bootstrap. Script and results:
[`paper/benchmarks`](https://github.com/JoshuaAmmons/didgpu/tree/main/paper/benchmarks).

## What was checked, and what was not

- On the comparisons in the
  [agreement chapter](https://didgpu.joshuadammons.com/chapters/12a-verification.html),
  the estimates of five estimators agree with their reference packages to
  within 1e-14, which the docs build enforces. Standard errors are compared
  only for `didgpu()` and `didgpu_cs()`. On other panels `didgpu_fect()` can
  differ from `fect` by about 1e-7, more in some placebo tests. The package has 514 tests in
  86 files; the slow ones and those that run the reference
  packages are skipped on CRAN.
- Some of didgpu's code is adapted from the packages it is compared with (see
  below), so agreement shows a faithful implementation, not independent proof
  of the methods; the documentation's simulations with known true effects are
  separate evidence. `didgpu_did_continuous()` rests on simulations alone.
- In small panels the analytic standard errors can be too small: in the
  documentation's simulations, some 95% intervals cover the truth less than
  95% of the time.
- The benchmarks predate versions 0.2.2 and 0.2.3, and the GPU code was not
  rerun for 0.2.3.

## What the GPU does

The optional CUDA backend speeds up one computation, the bootstrap of
`didgpu_cs(backend = "cuda")`. For `didgpu()` the GPU was slower than the CPU,
yet `backend = "auto"` picks it when CUDA is built, so pass `backend = "cpu"`.
Without CUDA, `didgpu(backend = "cuda")` stops with an error and
`didgpu_cs(backend = "cuda")` runs in R. `didgpu_fect()` always uses the CPU.

## Code from other packages

Some code is adapted, with modifications, from `DIDmultiplegtDYN` (MIT),
`DRDID` (GPL-3), `fect` (MIT) and `TestMechs` (GPL-3 or later), and some message
text from `did` (GPL-3), `eventstudyr` (MIT) and `contdid` (GPL-3). Their
authors are in `DESCRIPTION`; [`inst/COPYRIGHTS`](https://github.com/JoshuaAmmons/didgpu/blob/main/inst/COPYRIGHTS)
lists the files and includes the MIT notices.

## Citation, licence and contact

Run `citation("didgpu")` for the citation, and cite the method paper of each
estimator you use. didgpu is licensed under GPL-3. Authors: Joshua Ammons
(maintainer) and George Agbesi. Report bugs and questions at
<https://github.com/JoshuaAmmons/didgpu/issues>. Documentation:
<https://didgpu.joshuadammons.com>.
