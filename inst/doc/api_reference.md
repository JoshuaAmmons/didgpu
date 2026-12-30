# didgpu API reference

One-page map of every exported function, grouped by the estimator it
belongs to, with the reference package each one is held to. The help page
of each function (`?didgpu_cs`, ...) has the full argument list; NEWS.md
says where and why didgpu departs from a reference on purpose.

## de Chaisemartin & D'Haultfoeuille (2024) dynamic DiD — `didgpu()`

Reference: 'DIDmultiplegtDYN' 2.4.2 (`did_multiplegt_dyn()`).

- `didgpu(df, outcome, group, time, treatment, effects, placebo, ...)` —
  event-study effects, placebos, the average total effect and their SEs.
  Takes DIDmultiplegtDYN's options: `cluster`, `controls`, `weight`,
  `continuous`, `trends_nonparam`, `trends_lin`, `predict_het`,
  `only_never_switchers`, `same_switchers`, `same_switchers_pl`,
  `switchers`, `normalized`, `effects_equal`, `less_conservative_se`,
  `dont_drop_larger_lower`, `drop_if_d_miss_before_first_switch`, `by`,
  `by_path`, `design`, `date_first_switch`, `save_sample`, ... With
  `bootstrap_reps = B, seed = s` it draws the same replicates as
  `did_multiplegt_dyn(..., bootstrap = list(B, s))`. Long runs can be
  checkpointed (`checkpoint_dir`) and spread over processes (`n_workers`).
- `didgpu_by(df, by_var, ...)`, `didgpu_by_path(...)`,
  `didgpu_compute_paths(...)` — the estimate per subgroup or per treatment
  path.
- `didgpu_joint_placebo(x, horizons)` — joint test of a subset of placebos.
- `didgpu_equivalence(x, delta, alpha)` — pre-trend equivalence (TOST) test.
- `didgpu_event_study_data(x)` — the event study as a long data frame.
- `didgpu_compare(...)` — run didgpu and DIDmultiplegtDYN on the same panel
  and report the differences.
- Checkpoints: `didgpu_resume()`, `didgpu_bootstrap_more()`,
  `didgpu_init_checkpoint()`, `didgpu_load_checkpoint()`,
  `didgpu_aggregate_cells()`.
- Planning: `didgpu_summarize_panel()` (the panel's design before fitting),
  `didgpu_estimate_runtime()`.
- Simulation: `didgpu_simulate_panel()`, `didgpu_simulate_panel_bidir()`
  (panels with a known effect profile).

Methods on `didgpu_result`: `print`, `summary`, `coef`, `vcov`, `confint`,
`plot`, and `tidy` / `glance` (also as `didgpu_tidy()`, `didgpu_glance()`).

## Callaway & Sant'Anna (2021) — `didgpu_cs()`

Reference: 'did' on GitHub (2.5.1.906; NEWS.md lists where CRAN 2.5.1
differs).

- `didgpu_cs(df, outcome, group, time, treatment, control_group,
  est_method, aggregation, covariates, ...)` — group-time ATT(g, t) and
  their aggregation. `est_method` "OR", "IPW" or "DR"; `control_group`
  "never" or "notyet"; `base_period`, `anticipation`, sampling `weight`,
  `first_treat`, `allow_unbalanced_panel` (repeated cross-section);
  covariates numeric, factor or text. Bootstrap SEs with
  `bootstrap_reps` (`bootstrap_kind` "cluster" or "multiplier").
- `didgpu_cs_aggregate(fit, aggregation, min_e, max_e, balance_e)` — another
  aggregation ("event", "group", "calendar", "overall") without refitting.

## Continuous treatments

- `didgpu_cs_continuous(df, yname, dname, gname, tname, idname, ...)` —
  Callaway, Goodman-Bacon & Sant'Anna (2024) dose-response ATT(d) and
  ACRT(d). Reference: 'contdid' 0.1.3.
- `didgpu_did_continuous(df, outcome, treatment, id, time, estimator, ...)` —
  de Chaisemartin & D'Haultfoeuille (2024) with no stayers, "parametric" or
  "nonparametric". No reference package; checked by simulation with a known
  dose-response.

## fect (Liu, Wang & Xu 2024) — `didgpu_fect()`

Reference: 'fect' 2.4.5.

- `didgpu_fect(df, outcome, group, time, treatment, method, ...)` —
  counterfactual estimators: "fe" (two-way fixed effects), "ife"
  (interactive fixed effects, `r` factors) and "mc" (matrix completion;
  `lambda` from fect's cross-validation when not given). Bootstrap SEs are
  fect's (`bootstrap_reps`, default 200 as fect's `nboots`; same replicates
  for the same `seed`).
- `didgpu_fect_placebo(df, ..., method, n_placebos, bootstrap_reps)` —
  fect's placebo test (`placeboTest = TRUE`).
- `didgpu_fect_equivalence(placebo_result, delta)` — TOST equivalence test
  on the placebo estimates.

## Two-way fixed effects and event studies

- `didgpu_twfe(df, outcome, group, time, treatment, effects, placebo, ...)` —
  the TWFE event study with leads and lags. Reference: `lm()` on the dummy
  specification (its help page lists the two differences from 'fixest').
- `didgpu_freyaldenhoven(df, outcome, policy, id, time, estimator, ...)` —
  Freyaldenhoven, Hansen & Shapiro (2019) event study, "OLS" or "FHS" (proxy
  instrumented by a lead). Reference: 'eventstudyr' 1.2.1.
- `didgpu_bacon(df, outcome, group, time, treatment)` — Goodman-Bacon
  decomposition of the TWFE estimate. Reference: 'bacondecomp'.
- `didgpu_did_static(df, outcome, group, time, treatment, ...)` —
  de Chaisemartin & D'Haultfoeuille (2020) DID_M. Reference: 'DIDmultiplegt'.

## Sensitivity and robustness

- `didgpu_honest_did(fit, event_post, method, Mbar, alpha)` — Rambachan &
  Roth (2023) bounds for a `didgpu()` or `didgpu_cs()` event study,
  "RM" (relative magnitudes) or "M" (smoothness). Reference: 'HonestDiD'.
- `didgpu_loo(fit, by, df)` — the estimate leaving out one cohort (or other
  unit) at a time; exact refits.
- `didgpu_test_sharp_null(df, d, m, y, method = "CS", ...)` — Kwon & Roth
  test of full mediation, Cox-Shi inference. Reference: 'TestMechs'
  (its other methods, ARP and FSST, are not in didgpu).

## Backends

- `didgpu_backend_info()`, `didgpu_has_cuda_support()` — which backends this
  installation has. The CUDA kernels compile when `nvcc` is on the path at
  install time; every estimator also runs in R. `didgpu(backend = "auto")`
  takes the fastest backend installed (CUDA, then the compiled CPU code,
  then R), with the same numbers; `didgpu_cs(backend = "auto")` runs in R
  ("cuda" on request), and `didgpu_fect()` always runs on the CPU.
- `didgpu_cpu_hello()`, `didgpu_run_saxpy()` — smoke tests of the compiled
  CPU and GPU code.
