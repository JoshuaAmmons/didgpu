# Testing plan until CRAN reopens (21 Dec 2026 – 7 Jan 2027)

Decided 21 Dec 2026: didgpu 0.2.2 is not submitted before CRAN's winter break
(22 Dec – 7 Jan). We test until CRAN accepts submissions again, then submit the
version that passed everything, with the maintainer's explicit go-ahead.

The rule stays the same: a number that differs from the original package is a
bug to fix, unless the original is wrong. Then didgpu follows the original's
own fix (on GitHub if it is not on CRAN yet), and NEWS says so.

All heavy runs: inside a memory-capped job (24–30 GB), at most two R processes,
below-normal priority.

## Open items

None. (21 Dec: the SE with `controls` and a missing `trends_nonparam` value on
a switcher's switch row is fixed; see NEWS.)

## Results so far

- 21 Dec, `didgpu()` vs GitHub 'DIDmultiplegtDYN', random panels with missing
  values, comparing estimates, SEs, counts, p-values, `coef$b` and `coef$vcov`:
  - Before the fix (3 h): 2,223 agree, 4 differ (1 fixed, see open items).
  - After the fix (2 h, 3,250 panels): 2,849 agree, 292 stop in both, 108 stop
    only in the reference, 1 stopped in didgpu for lack of memory under the
    cap (it agrees when rerun alone). 5 differ, and every one of them, like
    the 3 left from the first run, is a panel where no effect can be
    estimated: didgpu gives `NA`, the reference 0 with an SE of 0 (in NEWS).
- 21 Dec, the less common options vs GitHub 'DIDmultiplegtDYN' (`by`,
  `by_path` incl. `"all"`, `design`, `date_first_switch`,
  `normalized_weights`, `reset`, `save_sample`, `avg_time_periods`), with
  `coef`: 1,600 random panels, all agree.
- 21 Dec, exports:
  - `didgpu_honest_did()` on a `didgpu()` fit: same bounds as HonestDiD run on
    the reference's own `coef` (new test). The placebos have the sign of
    event-study coefficients before treatment, Y(F-1-l) - Y(F-1).
  - `didgpu_fect_equivalence()`: the same TOST formula as fect's `diagtest()`.
    `didgpu_equivalence()`: tested against the TOST formula;
    `didgpu_joint_placebo()`: against the reference's `p_jointplacebo` (every
    audit) and the Wald formula.
  - `didgpu_loo()` was wrong: its refits dropped most options of the fit.
    Fixed (NEWS); each estimate now equals the reference on the subset.
  - `didgpu_resume()` and `didgpu_bootstrap_more()` dropped or refused the
    options outside a fixed list, and resuming did not check `controls`,
    `cluster`, `weight`, `trends_nonparam`, `continuous`. Fixed (NEWS).
  - `confint()` at a level other than the fit's gave the fit's intervals with
    a warning, and `didgpu_tidy(conf.level=)` was ignored. Fixed (NEWS): the
    intervals are now those of a fit at that level.
- 21 Dec, `didgpu_cs()` without a bootstrap vs did 2.5.1, 72 configurations
  (control group, base period, OR/IPW/DR, covariates, unbalanced panels):
  - Each cell's SE was NA; the pre-test was not did's. Fixed (NEWS): the
    cell SEs, the pre-test Wald statistic and the pre-period event study now
    equal did's (largest difference 5.6e-16). On unbalanced panels this needs
    `first_treat = "G"`, as did reads the cohort from G, not from D.
- 21 Dec, `didgpu_cs_aggregate()` vs `did::aggte()`: 2,592 comparisons (4
  types, 7 windows, spaced periods, overall summaries) agree to 7e-16 after
  adding `min_e`/`max_e`/`balance_e` and the overall summary (NEWS). did counts
  `max_e` in periods for group/overall and in calendar units for the event
  study; didgpu does the same.
- 21 Dec, `continuous` and real-valued treatments vs GitHub DYN, with `coef`
  (90 min): 341 panels, 276 compared (208 with `continuous`), 57 stop in both,
  8 stop only in the reference. 1 differs (seed 25001027), and the cause is
  in the reference:
  - DYN recomputes each unit's status quo as a polars `mean()` over its rows
    after filling the panel's gaps (main.R, after the cross join). For a
    decimal such as 0.7 that mean is off by a few ULPs, by an amount that
    depends on the unit's number of rows, and DYN groups cohorts by exact
    equality. Units with a missing row are split from their cohort and lose
    their controls; a unit left with T_g < F_g gets a 0/0 = NaN post-switch
    average, which polars ranks above every number, so it is called a
    switcher-in.
  - The same panel with D × 10 (integers), or with exact binary decimals,
    gives DYN the result didgpu gives on the original (2e-16). CRAN 2.4.1 is
    the same as GitHub. The cause depends on polars' internal summation, so it
    cannot be matched in general. Decision (user, 21 Dec): keep didgpu's answer
    and document it in NEWS.
  - The next audit draws real-valued treatments on a 0.25 grid, so this
    effect doesn't hide other differences.
- 22 Dec, the 8 panels of that audit where only the reference stops (all have
  `trends_lin`). Every one is a reference problem; didgpu returns numbers:
  - 3 panels (25001460, 25001723, 25003575): "object 'coefs_sq_l_XX' not
    found", also with CRAN 2.4.1, also with `controls` alone. A status-quo
    level that is not residualised (one switch date, no control row, or NA)
    gets no `coefs_sq`/`inv_Denom`/`didmgt_*` (main.R:455-497), but
    main.R:769-785 collects them for every level. Patched with `mget(...,
    ifnotfound = NULL)`, 25003575 gives didgpu's estimates exactly, SEs within
    1.2e-4 (cause not isolated: the gap goes away without `controls`; removing
    the unresidualised level's groups changes the panel too much to compare;
    keeping its rows hits the next bug). The other two then stop on a missing
    column `E_y_hat_gt_int_<l>_XX` (core:271 loops over every level, the
    column exists only for residualised ones, main.R:542).
  - 1 panel (25003834): "residual df = 0" in `linearHypothesis` with
    `predict_het` + cluster + weight + `trends_nonparam`, also without
    `trends_lin` and with 2.4.1. didgpu gives the estimates with SE NaN and
    p-value NA.
  - 1 panel (25006427): "delta_D_4_global_XX not found". With `normalized`,
    `delta_D_<i>_global_XX` is set only for an effect with switchers
    (main.R:1373); the joint test (1729) and the vcov (1756, 2177, 2271, 2376)
    read it for every effect. Patched to NA when unset, DYN gives didgpu's
    estimates, SEs, N, vcov and p-values exactly.
  - 3 panels (25001300, 25002859, 25005548): `continuous = 2`. DYN's polars
    commits more than 20 GB on panels of 240 to 1,440 rows (in use: ~1.3 GB;
    the largest step is `compute_placebo_effects_polars`, the rest accumulates
    statement by statement) and fails under the cap, with or without
    `trends_lin`. The same panels with `continuous = 1` agree with didgpu to
    1.5e-16. Rerun once at degree 2 under a 40 GB cap (allowed by the user,
    22 Dec): 25005548 agrees to 2e-15; 25002859 agrees (only the
    `trends_lin` Switchers column of the reference differs, as in NEWS);
    25001300 ran out of memory in the reference even at 40 GB.
  - Decision (user, 22 Dec): where the reference stops on its own bug,
    didgpu keeps returning numbers, and NEWS lists those errors.
  - Along the way: under `trends_lin` DYN's `Switchers` column for effects 2
    to L repeats the last effect's count (each per-effect run overwrites the
    earlier counts); its `Switchers.w` and `N` are right, as are didgpu's.
    NEWS already said so for placebos; it now says it for effects too.

- 22 Dec, `continuous` audit on a 0.25 grid (90 min, GitHub DYN): 283
  panels, 226 compared (157 with `continuous`), none differ; 46 stop in
  both; 11 stop only in the reference. 8 of those are the known
  `coefs_sq`/`delta_D` errors; the other 3:
  - 26000820: the reference's "No treatment effect can be estimated", after
    it drops a status-quo level without a comparison row (main.R:531) and
    no switcher is left. didgpu returned `NA` effects. **Fixed**: the
    groups of such levels are left out of the horizon count, and didgpu
    stops with the same message (NEWS).
  - 26002489: reference error, missing column `distance_to_switch_3_XX`
    with `trends_lin` (NEWS).
  - 26002702: reference error, `predict_het` formula ending in "+" when no
    heterogeneity term varies (NEWS).
- 22 Dec, bootstrap with a seed vs GitHub DYN (60 min, 2–4 reps, cluster,
  controls, weight, trends_lin, normalized, ...): 127 panels, 114
  compared. Two didgpu bugs, both **fixed** (NEWS):
  - a resample reaching fewer horizons than the full sample was dropped for
    every horizon, and an SE needed min(30, reps/2) draws; DYN pads with NA
    and needs 2 (seed 27000004: SE 1.34 -> 1.16, DYN's);
  - `Av_tot_eff` when one direction's dose changes sum to 0 (seed
    27000074): DYN leaves that direction out (its own output shows 0 / SE 0
    from 0 * NaN); didgpu now reports the other direction's ATE and SE,
    checked against DYN's own sums (-0.194364, SE 1.034137).
  The other 112 agreed to 1e-15; the two now agree (the audit itself was
  not rerun). The rest: 13 reference-only
  stops (out of memory under the 8 GB cap in its bootstrap subprocesses,
  one `coefs_sq`), 4 stop in both.
- 22 Dec, `didgpu_did_static()`: DIDmultiplegt 2.1.0's old mode imports
  `lag()` from stats, so every first difference is 0 and it returns NaN,
  on its own `wagepan_mgt` example too; the cross-check test had been
  skipping itself. With dplyr's `lag()` put in its place, it equals
  didgpu exactly (wagepan: 0.0261226, 508 switchers). The test now does
  that.
  Random-panel audit (30 min, 5,609 panels: absorbing, on/off, i.i.d.
  switching, row gaps, calendar gaps, text ids, unsorted rows): 3,355
  binary panels agree (largest difference 2.6e-15, switcher counts
  identical). On the 2,254 with a multi-valued treatment didgpu stops
  ("requires a binary 0/1 treatment") where DIDmultiplegt estimates DID_M
  by baseline level: a missing feature, not a wrong number. Decision
  (user, 22 Dec): add it. Done (NEWS), and a rerun (20 min, 1,640 panels,
  644 of them with a three- or multi-valued treatment) agrees on every
  panel (largest difference 2.6e-15, switcher counts identical). Found
  along the way: with several rows per unit and period, didgpu took the
  change between rows inside a period (0.435 vs DIDmultiplegt's 0.450 on a
  random panel); fixed, and matched on plain cells, cells whose treatment
  varies, and a cell with a missing outcome. `didgpu()` (vs DYN, with and
  without controls, weight, placebos) and `didgpu_twfe()` (vs fixest)
  already handled such data.

- 22 Dec, panel variations vs GitHub DYN (90 min): text ids, factor ids,
  unsorted rows, a single cohort, plus no never-treated, always-treated
  and calendar gaps; missing values in a random column. 981 panels, 838
  compared (93-121 per design), 96 stop in both, 47 stop only in the
  reference (all known: `coefs_sq`, `delta_D` incl. its placebo form, the
  `predict_het` formula, the `trends_lin` column). 3 differ, all the
  documented case where no effect is estimable (reference `Av_tot_eff` 0
  with SE 0, didgpu NA). r-universe built the push of 22 Dec on every
  platform.

- 22 Dec, real data and fect:
  - `didgpu_cs()` on did's `mpdta`: 48 configurations (balanced or not,
    never/not-yet controls, both base periods, OR/IPW/DR, with or without
    `lpop`), cells and all four aggregations: 240 comparisons agree to
    1e-14.
  - `didgpu_fect()` on fect's `simdata` and `turnout`: "fe" and "ife"
    agreed to 1e-7 at a tight tolerance, but "mc" did not, for three
    reasons, all **fixed** (NEWS): `lambda` was on another scale (times
    N T); the default cross-validation was didgpu's own, so it picked
    another `lambda` (5.56 vs fect's 6.37 on simdata); the CV lambda stuck
    to the caller's data frame and was reused by the next call. At
    fect's default tolerance "fe" and "ife" also differed (ife by up to
    0.42 on random panels): didgpu's solvers take another path to the
    same fixed point. didgpu now runs fect's own iterations (ported from
    its MIT C++, credited in inst/COPYRIGHTS), fect's rolling 20-fold CV
    with the 1-SE rule from the session RNG, and fect's defaults (tol
    1e-3, max_iter 1000). Random-panel audit at default settings (60
    min, 2,476 panels with 0-2 factors, 30-100 units, 12-30 periods,
    missing cells): "fe", "ife" (r = 2), "mc" with cross-validation and
    "mc" at three fixed lambdas all agree to 1.5e-7, the CV lambda on
    every panel.
  - `didgpu_fect_placebo()` vs `fect(placeboTest = TRUE)`: "fe" already
    agreed; "mc" was off because of the lambda scale. Ported to the same
    fits; agrees to 2e-8; "mc" without lambda now stops as fect does.
  - Open, for the user: fect's default for "ife" is r = 0 (that is, the
    "fe" fit); didgpu's is r = 2.
- 22 Dec, the other references on their own data:
  - `didgpu_bacon()` vs bacondecomp on `castle`, `math_reform` and
    `divorce` (two treatments): every 2x2 estimate and weight and the
    TWFE coefficient agree (1e-14).
  - `didgpu_twfe()` vs fixest on the same data: coefficients agree; SEs
    are CR1 with all fixed effects counted, larger than fixest's default
    (nested unit FE not counted) by 2-5%. Left as is (user: didgpu_twfe
    stays as it is).
  - `didgpu_cs_continuous()` vs contdid `cont_did()` on its simulated data
    (60 draws): on the 22 two-period panels everything agrees (2e-16, both
    control groups, degree 1-3, 0-3 knots). The 38 with more periods stop
    in didgpu ("supports a single treated cohort"); contdid estimates them
    through ptetools. Open, for the user: whether to add staggered timing.
- 22 Dec, new reference versions on CRAN: fect 2.4.5, DIDmultiplegtDYN
  2.4.2, DRDID 1.4.1, fixest 0.14.2, eventstudyr 1.2.1 (found when
  r-universe failed the fect placebo test on all 13 platforms).
  - DIDmultiplegtDYN 2.4.2 is the GitHub commit didgpu already follows
    (same code, only line endings differ).
  - fect 2.4.5 changed its defaults to `tol = 1e-5`, `max.iteration =
    5000`; didgpu_fect() follows. Audit against 2.4.5 (1,676 panels): main
    fits to 1e-7, placebos off by up to 2e-5 (fe), 9e-6 (mc), 2e-4 (ife),
    all from the starting fit: fect's comes from fixest, which stops short
    of the exact least-squares fit. With fixest's start (1,684 new
    panels): every fit and placebo agrees to 2e-13 (ife placebo 4e-10),
    the CV lambda on every panel.
  - eventstudyr 1.2.1 changes only plot helpers; DRDID 1.4.x changes the
    improved DR and its bootstrap, which didgpu does not use; fixest
    0.14.2 fixes vcov's class. The test suite against all of them: 82
    files, 0 failures; 6 blocks that call DYN ran out of memory under the
    12 GB cap and run in the gate (30 GB).
  - The gate now checks against these versions (R_LIBS).
- 22 Dec, audits against the new references:
  - `favara_imbs` with random options against DIDmultiplegtDYN 2.4.2
    (1,006 runs): 700 compared, to 4e-13; 290 stop in both; 16 stop only
    in DYN (its bootstrap subprocesses, a contrasts error, memory).
  - Bootstrap with the same seed against DYN 2.4.2 (333 runs): 284
    compared, to 1e-14; the rest stop in DYN (callr subprocesses, its
    `coefs_sq_*` bug) or in both.
  - `didgpu_cs()` against did 2.5.1 with DRDID 1.4.1 (18,177 compared):
    estimates to 1e-10, but DR SEs with covariates on unbalanced panels
    differed on 1,031 (up to 2.4): DRDID 1.4.0 fixed a sign in
    `drdid_rc()`. Fixed (see NEWS); 12,162 new runs agree (DR to 7e-11).
  - `didgpu_cs_continuous()` against contdid 0.1.3: 17,926 compared, to
    2e-15.
  - did 2.5.1.906 (GitHub) fixes cohort dropping in balancing, the
    `aggte()` windows and the SE cutoff. Against it: ATT(g,t) on 9,937
    panels to 2e-9; aggregations with random `min_e`/`max_e`/`balance_e`
    differed on 767 of 11,147 panels. didgpu now follows did's GitHub
    rules (see NEWS); the 860 differing or one-sided panels rerun: 767
    agree to 1e-11, 93 stop in both. Tests compare with did when 2.5.1.906
    or later is installed and check the rules by hand otherwise.

- 23 Dec, real data:
  - mpdta against did 2.5.1.906: 48 configurations (OR/IPW/DR, both control
    groups, covariate, both base periods, balanced and with 150 rows
    dropped), every aggregation and window: 912 comparisons to 1e-14.
  - bacondecomp's castle (6 outcomes), math_reform and divorce (both
    sexes): every 2x2 estimate, weight and the TWFE coefficient to 1e-11.
  - eventstudyr's example data, 216 designs: FHS SEs were 1.5% too large
    (eventstudyr's extra small-sample factor); fixed, now 198 agree to
    2e-13, 17 stop in both, 1 is eventstudyr's `1:0` slip (documented).
  - eventstudyr on 56,138 random panels and designs (estimates and SEs):
    didgpu stopped on collinear designs where estimatr drops columns,
    named the shift-0 end point differently, and lacked eventstudyr's
    checks. Fixed; the 8,762 differing or one-sided designs rerun: all
    agree (relative 5e-7 at most) except eventstudyr's `1:0` slip. The
    reference must use estimatr 2.1.0 (the user's library has 1.0.6).
- 23 Dec, fect's own example data (simdata, sim_base, sim_gsynth,
  sim_linear, sim_trend, sim_region, turnout, hh2019) against fect 2.4.5:
  fe, ife (r = 1, 2), mc (two lambdas and CV), ATT and effects to 1e-12.
- 23 Dec, Monte Carlo with a known truth (95% intervals):
  `didgpu()` effects and placebos 94.1-95.4% (2,527 reps); `didgpu_cs()` DR
  event study 94.4-95.1% (4,898); `didgpu_fect()` fe bootstrap 94.5-95.7%
  (690); `didgpu_fect_placebo()` rejects a true null 5.4% and 5.9% (707);
  `didgpu_did_continuous()` parametric 94.5-94.6% (23,444), nonparametric
  effect 94.7-95.1% but ACR 89% at d = +/-1 (smoothing bias, now documented).
  Bias negligible and SEs equal to the sampling SD everywhere else.
- 23 Dec, castle-doctrine data: `didgpu()` against DIDmultiplegtDYN 2.4.2,
  7 option sets on l_homicide, to 1e-16 incl. vcov (DYN 2.4.2 needs
  `library(polars)` attached, or it fails with "object 'pl' not found").
  `didgpu_cs()` with the time-varying covariate l_pop was 0.0097 off did:
  didgpu took first-period covariates, did the earlier period of each cell.
  Fixed (4e-14). Random audit with time-varying covariates (13,606 panels):
  also found the overlap check near separation (glm.fit vs did's fastglm);
  fixed. The reference must use fastglm 0.1.5 (the user's library has 0.1.0).
- 23 Dec, `didgpu_did_static()` against DIDmultiplegt (lag() repaired) on
  castle (6 outcomes) and divorce: estimate and switchers to 1e-15. Its
  weights cannot be checked (DIDmultiplegt's old mode has none).
- 23 Dec, eventstudyr's two kernels differ for FHS SEs (~1.5%, fixest does
  not count nested unit FE); didgpu now has `kernel` and matches both.
- 23 Dec, GPU against R: 1,838 random panels (`didgpu()`, `didgpu_cs()`,
  `didgpu_fect()`, up to 2,500 units): cuda, cpu and r agree to 4e-15.
  On panels above fect's GPU size gate (2,500-4,000 units x 60-100
  periods) fe and mc on the GPU were 2e-7 to 1e-6 from fect and no faster;
  fect now always runs on the CPU. The opt-in CS GPU estimator
  (`didgpu.cs_cuda_inner`) is still wrong (known, off by default).
- 23 Dec, install without Suggests: `R CMD check` with
  `_R_CHECK_DEPENDS_ONLY_=true` (only data.table, jsonlite, Rcpp,
  RcppEigen, sandwich, zoo): install, examples and every check OK; the
  tests stopped at `library(testthat)`, now guarded. The test suite with
  only the hard dependencies and testthat: 81 files, 1,760 expectations,
  0 failures, 146 skipped.

- **`didgpu_test_sharp_null()` against TestMechs (23 Dec).** A wider random
  audit (two to five mediator levels, unequal arms, clusters, defiers, binned
  and continuous outcomes, several `alpha`, mediators coded with gaps or
  negative values) found:
  - GLPK cycled for ever in didgpu on data where TestMechs returned: the
    moments differed from TestMechs' by 5e-15, enough for the degenerate
    linear programs. quadprog likewise failed on one side only with two
    levels. Fixed by computing the moments in TestMechs' order of operations;
    the statistic is now bit-identical in all 32,947 data sets both ran.
  - TestMechs never returns on 14 of 33,000 (GLPK cycling; one waited 10
    minutes). didgpu retries a program that fails or runs over 1 s with GLPK's
    presolver, and returns.
  - Followed TestMechs: rejection with 0 degrees of freedom and T > 0;
    p-value `1 - pchisq()` with three or more levels.
  - Not followed, documented: TestMechs needs the mediator coded 0..K-1; its
    refinement indexing (takes non-positive denominators) and its division of
    rounding errors for an empty cell (3 cases); its `diag()` slip ("'a' is
    0-diml", 65 cases; didgpu equals TestMechs with that line repaired).
  - Under a true null (4,003 sets) both reject at about the same rate, above
    the nominal level at `alpha = 0.01` (5.6% / 5.0%) in these small, clustered
    designs.

- 23 Dec, `didgpu_honest_did()` against `honest_did()` of HonestDiD's README
  (the authors' function for 'did'; not exported by HonestDiD 0.2.8):
  - RM bounds on a CS fit differed by up to 0.02: honest_did() uses 100 grid
    points, didgpu used 1000. A single pre-period was refused; HonestDiD
    takes it. Both fixed (NEWS), with `...` passed on to HonestDiD.
  - 4,000 random panels (unbalanced, time-varying and missing covariates,
    always-treated, no never-treated, text ids, calendar gaps): 3,116
    agree with did's event study to 1e-12, bounds to 1e-14 (272 checked);
    577 refused by both (event times not consecutive). 16 two-period panels
    with a calendar step of 2: honest_did() treats the reference period
    (labelled -2 by did) as an estimate; didgpu stops (documented).
  - Found on the way: `didgpu_cs()` returned NA for "event", "overall" and
    "calendar" where did stops (no estimable post-treatment cell). Fixed.
  - Harness lesson: on unbalanced panels pass `first_treat`, as did reads
    cohorts from gname.
  - Gate passed and pushed (19af143).
- 23 Dec, `didgpu_bacon()` against bacondecomp 0.1.1 on 10,000 random
  panels (1-5 cohorts, cohorts adopting in the last period, always-treated
  and never-treated units or none, spaced and irregular calendars, outcome
  scales 1e-3 to 1e4, missing outcomes, dropped rows): 8,210 agree on every
  2x2 estimate (8e-14 of the outcome's scale), weight (3e-16) and type, and
  the TWFE coefficient (2e-11, also against `lm()`). The 1,790 others stop
  in both: missing values (533), unbalanced panels (483), a single cohort
  with nothing to compare (774; bacondecomp fails with "subscript out of
  bounds", didgpu says why).
- 24 Dec, `didgpu_twfe()` against its own definition (`lm()` on the same
  leads and lags, CR1 with every fixed effect counted) on 10,000 random
  panels (staggered and on/off treatments, up to 60% of rows dropped,
  missing outcomes and treatments, spaced calendars, text ids, clusters
  of units): 6,569 agree, coefficients to 5e-13 and SEs to 4e-9; 3,404
  collinear in both. 27 that `lm()` estimates are exactly collinear
  (smallest eigenvalue about 1e-31): `lm()` misses it by rounding and
  gives meaningless numbers, didgpu stops. With no residual degrees of
  freedom the SE is `Inf` (the formula's 0/0).
- 24 Dec, memory and time on large panels (1,000 to 64,000 units x 10
  periods, each run in a fresh R under a 16 GB cap): `didgpu()` (with and
  without bootstrap), `didgpu_cs()`, `didgpu_fect()`, `didgpu_bacon()`,
  `didgpu_twfe()`, `didgpu_freyaldenhoven()`, `didgpu_did_static()`: at
  640,000 rows every one peaks under 1 GB committed, and memory and time
  grow linearly. The bootstrap was slow (`didgpu_fect()` fe, 100 reps on
  4,000 units: 28 s, fect 12 s) because of the resampler; rewriting it
  (now 7 s) showed it gave a wrong bootstrap for text or factor ids
  (repeated draws relabelled to `NA`) in `didgpu()` and `didgpu_fect()`.
  Fixed (NEWS); now equal to DIDmultiplegtDYN 2.4.2 for integer, text and
  factor ids; numeric-id results unchanged to the last bit. `didgpu_cs()`,
  `didgpu_did_static()` and `didgpu_freyaldenhoven()` were not affected.
- 24 Dec, column types (each estimator against its reference, one R
  process per case): time as integers with gaps, negative numbers, Dates,
  date-times, padded and unpadded text, mixed-case text, and factors in
  label, numeric, reversed and ordered level order; ids of 7 kinds in the
  bootstrap; outcomes and treatments that are logical, integer, decimal,
  text or factors. Fixed (NEWS): `didgpu()` numbers periods as DYN does
  (polars dense rank; POSIXct had failed), `didgpu_fect()` reads a factor
  time by its labels, `didgpu_cs()` stops on non-numeric time like did,
  and `didgpu_twfe()` and `didgpu_freyaldenhoven()` give clear messages.
- 24 Dec, rows (same harness): missing outcomes, treatments, periods and
  ids, duplicated unit-period rows, shuffled rows, data.table and tibble
  input, unbalanced panels with missing outcomes, for `didgpu()`,
  `didgpu_cs()`, `didgpu_fect()`, `didgpu_bacon()`, `didgpu_twfe()`,
  `didgpu_freyaldenhoven()` and `didgpu_did_static()`. Fixed: duplicates
  in `didgpu_cs()` and `didgpu_fect()` now stop as in did and fect.
  Documented: DIDmultiplegt pools missing ids into one unit, eventstudyr
  fails on a missing period.
- 24 Dec, covariates of `didgpu_cs()` (OR, IPW, DR; 13 kinds: missing,
  time-varying, integer, logical, factor, text, ordered, unused levels,
  factor with missing values, mixed): 39/39 equal to did after the fix
  for factor and text covariates (`model.matrix()` as in did).
- 24 Dec, `didgpu_cs_continuous()` against contdid 0.1.3 (21 variants):
  fixed missing ids, duplicates, the dose's row, the base period with
  spaced periods, and ptetools' checks; documented where contdid fails and
  its knots on never-treated doses. Same id and duplicate fixes in
  `didgpu_did_continuous()`.
- 24 Dec, `didgpu()` options against DYN 2.4.2 (41 cases): weights,
  clusters, controls, `trends_nonparam`, `predict_het`, `trends_lin`,
  `same_switchers(_pl)`, `normalized`, `continuous`, switchers in/out,
  `only_never_switchers`, `dont_drop_larger_lower`, with missing values and
  odd types: all agree exactly; DYN stops in polars on text or factor
  clusters and logical controls (documented).
- 24 Dec, `didgpu_test_sharp_null()` against TestMechs with missing values,
  logical treatment, row order, tibbles, text clusters and mediator types:
  factor, text and logical mediators now accepted as TestMechs orders them.
- 24 Dec, `didgpu_loo()`: 118 leave-one-out estimates (CS fast path and
  refits, `didgpu()` and `didgpu_fect()`, by cohort, unit and cluster, on
  balanced, unbalanced, text-id, missing-outcome and no-never-treated
  panels) equal a manual refit to 1e-10.
- 24 Dec, Monte Carlo of `didgpu_fect_placebo()` ("fe", 100 units x 12
  periods, 3 placebos): estimates unbiased (|mean| < 0.005, SE 0.11),
  bootstrap SEs within 2% of the Monte Carlo spread, per-horizon size
  4.3–6.0% (300 panels, MC se 1.3%), power 99.5% against an anticipation
  effect of 0.5 at -1. The joint Wald test (didgpu's own; fect pools the
  placebos instead) has size 7.7% with 99 bootstrap draws and 6.0% with
  299; with the true covariance 5.0%. A Hotelling F correction would give
  6.3% at 99 draws. Not changed: question for the maintainer.
- 24 Dec, a new paper's data: the Medicaid-expansion panel of HonestDiD's
  README (Mixtape Sessions' `ehec_data.dta`, 46 states x 2008-2019,
  cohorts 2014-2019), read with haven, both as Stata-labelled columns and
  as plain numbers. `didgpu_cs()` (never/not-yet x OR/IPW/DR, and the
  universal-base event study), `didgpu()` (5 effects, 4 placebos, with
  and without the survey weights), `didgpu_fect()` (fe, ife),
  `didgpu_bacon()`, `didgpu_twfe()`, `didgpu_freyaldenhoven()` and
  `didgpu_did_static()`: all equal their references to 1e-9, labelled or
  not.
- 24 Dec, joint tests of `didgpu()` (`p_jointeffects`, `p_jointplacebo`,
  `effects_equal`) and `didgpu_joint_placebo()` against DYN 2.4.2 on 40
  random panels (gaps, missing outcomes, on/off designs): all agree.
- 24 Dec, numeric scale (outcome x 1e9 + 1e10 and x 1e-9, ids + 1e15,
  negative and decimal ids, periods + 1e6), each result also compared
  with its own base case: numeric ids and clusters beyond 15 significant
  digits were merged (as.character/paste/factor/split) in `didgpu_twfe()`,
  `didgpu_cs()`, `didgpu_freyaldenhoven()`, `didgpu_fect()`, the cluster
  bootstraps and `didgpu()`'s analytic clustered SEs. Fixed (`.exact_id`);
  `lm()` and eventstudyr share the bug, fect and bacondecomp stop.
- 24 Dec, metamorphic audit (no reference): 11 estimator set-ups x 32
  random panels x 7 transformations (order-preserving, random and text
  relabels, row shuffle, period shift, outcome shift and rescale). Fixed:
  the `didgpu_cs()` cluster bootstrap and the `didgpu_did_static()`
  bootstrap depended on row order. fect's rescaling error (1e-7) is its
  convergence tolerance, the same in fect.
- 24 Dec, metamorphic audit, second round (24 panels): `didgpu_bacon()`,
  the four `didgpu_cs_aggregate()` schemes, `didgpu_cs_continuous()`,
  `didgpu_did_continuous()`, `didgpu_fect_placebo()`, fect "mc",
  `didgpu_honest_did()` and `didgpu_test_sharp_null()` (row order, text
  and 1e15 clusters): all invariant. The HonestDiD bounds move by up to
  1e-4 when the event-study inputs move by 1e-16 (its solver reports
  "Solution may be inaccurate"); the inputs themselves agree to 1e-16.
- 24 Dec, metamorphic audit of options (24 panels, on/off designs): `didgpu()`
  with weights x 7, a shifted and rescaled control, text clusters, text
  `trends_nonparam`, `trends_lin`, `predict_het`, `normalized`,
  `continuous` and `didgpu_by_path()` under relabelled ids and shuffled
  rows, and `didgpu_cs()` OR/IPW/DR with a shifted and rescaled covariate:
  all invariant.
- 24 Dec, regression rerun of the 22 Dec random differential audit
  (aud2/audit.R) on the current code, against did 2.5.1.906, DRDID 1.4.1,
  fect 2.4.5, bacondecomp, eventstudyr 1.2.1, contdid 0.1.3 and fixest:
  63,000 panels. Agree: bacon 7,407, contdid 15,436, cs 4,240 (54 both
  stop), fect fe/ife 1,385, eventstudyr 8,745 (5,829 both stop), static
  4,017, twfe 16,157. Explained: fect mc 108 (the harness still multiplies
  lambda by N T, the old convention; NEWS), static 2,005 on panels with
  missing rows (the harness formula compares consecutive calendar
  periods; didgpu equals DIDmultiplegt there, checked to 3e-16), twfe 3 SEs
  off by up to 3e-4 (fixest drops a singleton unit; didgpu keeps it, as
  `lm()` does).
- 24 Dec, regression rerun of the random `didgpu()` audit with random options
  (aud2/dynD.R, dynC.R) against DIDmultiplegtDYN 2.4.2, 40 minutes: 2,164
  runs, 1,895 match, 238 both stop, 28 only DYN stops (its own internal
  errors), 3 differ only where nothing is estimable (DYN's `Av_tot_eff`
  0 with SE 0, didgpu `NA`; documented in NEWS).
- 24 Dec, tiny panels (2-8 units x 2-5 periods, random cohorts, some
  without never-treated units, some with a missing outcome; 120 panels x 7
  estimator pairs): every pair agrees or both stop, except 6 where
  `didgpu_twfe()` stops and `lm()` reports a number. In each D equals a time
  dummy once singletons are absorbed (all units treated at once), so D is
  not identified; `lm()` keeps it only because it comes first in the
  formula and drops the time dummy instead.
- 24 Dec, long panels (20-40 units x 15-40 periods, cohorts every other
  period, some without never-treated units; 80 panels x 7 estimator pairs,
  `didgpu()` with 8 effects and 5 placebos): `didgpu()`, `didgpu_fect()`,
  `didgpu_freyaldenhoven()`, `didgpu_did_static()` and `didgpu_twfe()` agree
  on all 80; `didgpu_bacon()` and `didgpu_cs()` agree or both stop. (DYN
  runs out of memory under the job cap after a few such calls in one
  process: one process per panel.)
- 24 Dec, factor, ordered and text+numeric covariates on unbalanced panels
  (allow_unbalanced_panel on and off, never/not-yet, OR/IPW/DR, varying and
  universal base; 432 comparisons against did 2.5.1.906): 414 equal to
  1e-8. The other 18 are one panel where every ATT(g,t) of did is NA after
  balancing; did's `aggte()` then stops, and `didgpu_cs()`, which
  aggregates in the same call, stops too (with its own message).
- 24-25 Dec overnight, random differential audit on fresh seeds (aud2/audit2.R:
  fect mc given fect's lambda, static against DIDmultiplegt), 2.5 h:
  bacon 21,338, contdid 48,440, cs 14,120 (217 both stop), fect 3,740,
  eventstudyr 22,152 (14,768 both stop), static 4,750, twfe 41,397 agree.
  Explained: fect mc 539 (the harness scaled lambda by the whole panel; fect
  keeps only units with enough pre-periods. With the same lambda both agree
  to 1e-14), twfe 3 SEs (fixest singletons). `didgpu()` against DYN 2.4.2
  with random options, 90 min: 2,580 runs, 2,267 match, 244 both stop, 64
  only DYN stops (its internal errors), 5 differ only where nothing is
  estimable (DYN's 0 with SE 0).
- 25 Dec, bootstrap regression audit after the id and row-order changes
  (aud2/bootaud2.R with 30% of panels given ids near 1e15; DYN 2.4.2's own
  bootstrap with a seed, 2-4 reps, random options), 1 h: 248 runs, 217 equal
  to 1e-8 (74 with large ids), 10 both stop, 19 only DYN stops (its
  bootstrap subprocesses, `coefs_sq`, `delta_D_pl`), 10 crash in DYN's
  subprocesses (didgpu alone runs all 10). 2 differ in the SE of
  `Av_tot_eff` only: a replicate where DYN reports its placeholder 0
  (nothing estimable, or one direction's dose changes summing to 0) enters
  DYN's SE as 0. Documented in NEWS.
- 25 Dec, backends after the id and bootstrap changes (RTX PRO 5000; 12
  panels x base, text, 1e15 and shuffled ids): `didgpu()` r = cpu = cuda
  to 1e-10, with and without a seeded bootstrap; `didgpu_cs()` r = cuda for
  estimates and analytic SEs, with and without a factor covariate. The CS
  bootstraps on cuda use other draws (unchanged since before 24 Dec);
  documented in its help. Decided by the maintainer 28 Dec: `backend =
  "auto"` is now R for `didgpu_cs()`, so its SEs do not depend on the
  machine; `backend = "cuda"` still uses the GPU.
- 25 Dec, every method on 308 fits of 40 random panels (4 to 60 units,
  with and without never-treated units, on/off, missing outcomes,
  bootstraps): print, summary, plot, coef, vcov, confint, tidy, glance,
  joint placebo, equivalence, HonestDiD, leave-one-out, CS aggregations,
  fect placebo and its equivalence test. Fixed: `plot()` of a leave-one-out
  result without estimates, and `didgpu_glance()`'s message. The rest stop
  by design with clear messages (tidy/glance only for `didgpu()` and CS
  results, HonestDiD needs placebos and a universal CS base).
- 25 Dec, checkpoints with every id type (integer, text, factor, 1e15;
  with and without clusters): 6 replicates + `didgpu_bootstrap_more(6)` equal
  a 12-replicate run, and `didgpu_resume()` equals the run. The remaining
  helpers (`didgpu_summarize_panel()`, `didgpu_estimate_runtime()`,
  `didgpu_compute_paths()`, `didgpu_event_study_data()`, `didgpu_compare()`
  (passes), `didgpu_aggregate_cells()`, `didgpu_simulate_panel_bidir()`) run
  on panels with text, factor and 1e15 ids, missing values, gaps and years.
- 25 Dec, second long run on fresh seeds: `didgpu()` against DYN 2.4.2 with
  random options, 2 h: 4,988 runs, 4,333 match, 529 both stop, 121 only DYN
  stops (its internal errors), 5 differ only where nothing is estimable.
  Seeded bootstrap against DYN's, 1 h (30% of panels with 1e15 ids): 331 runs,
  290 equal to 1e-8 (91 with large ids), 20 both stop, 20 only DYN stops,
  1 differs in the SE of `Av_tot_eff` only (an empty replicate enters DYN's SE
  as 0; NEWS). All 6 differing cases reproduced and checked replicate by
  replicate.
- 25 Dec, the README's example: its sample output was an old print layout
  with old numbers; replaced with the actual output. `print()` of a
  `didgpu()` fit is line for line DIDmultiplegtDYN 2.4.2's, apart from DYN's
  funding acknowledgement.
- 25 Dec, memory and time at 640,000 rows rerun after the 24 Dec changes:
  every estimator as fast as before or faster (fect fe 477 -> 137 s, the
  `didgpu()` bootstrap 524 -> 387 s), peak commit under 0.9 GB; a factor
  covariate adds 1.3 s to `didgpu_cs()`. The CS cluster bootstrap, not
  measured before, took 2,353 s for 20 replicates; rewritten (38 s,
  bit-identical SEs on 6 panels).
- 25 Dec, every other bootstrap and resampling path at 64,000 units (one
  process each): static bootstrap 20 reps 10 s, CS multiplier 200 draws
  35 s, `didgpu_cs_continuous()` 200 reps 0.7 s, `didgpu_did_continuous()`
  200 reps 1.7 s (nonparametric 50 reps 1.3 s), fect placebo 20 reps 28 s,
  HonestDiD on a CS fit 18 s, leave-one-out by cohort 3 s (CS) and 26 s
  (`didgpu()`); at most 0.52 GB.
- 25 Dec, long panels (5,000 units x 100 periods, 50 cohorts): `didgpu()`
  with 20 effects and 10 placebos 16 s (cuda 20 s), `didgpu_cs()` (about
  5,000 cells) 52 s, `didgpu_fect()`, `didgpu_twfe()` and `didgpu_bacon()`
  about 1 s; under 0.5 GB.
- 25 Dec, collation locale (`LC_COLLATE` C against English) with mixed-case
  text ids: DIDmultiplegtDYN's own bootstrap depends on the locale (SE 0.355
  against 0.368), and `didgpu()` equals it in both. Estimates do not depend
  on the locale. The `didgpu_did_static()` bootstrap does not either; the
  fect bootstrap does, as fect's own does (`as.factor()`), and so does the
  `didgpu_cs()` cluster bootstrap with text ids (did refuses text ids, so
  there is no reference order). Left as is.
- 25 Dec, third random differential run on fresh seeds (2 h): bacon 28,245,
  contdid 54,904, cs 16,762 (285 both stop), fect fe/ife 4,621, eventstudyr
  31,311 (20,874 both stop), static 5,707, twfe 59,046 agree; twfe 4 SEs
  (fixest singletons). fect mc 677 differed only because the harness gave
  the two packages different lambdas; with fect's own lambda passed to
  both (harness fixed 28 Dec), 56 of 56 mc panels agree to 8e-16.
- 28-29 Dec overnight, fresh seeds (5 h): random differential audit, all
  agree or both stop (bacon 27,958, contdid 56,047, cs 16,723, fect fe/ife/mc
  5,458 with 0 differing, eventstudyr 31,069, static 5,646, twfe 54,498;
  twfe 2 SEs from fixest singletons). `didgpu()` against DYN with random
  options, 2 h: 7,938 runs, 6,952 match, 801 both stop, 177 only DYN stops,
  5 differ only where nothing is estimable; 3 "cannot allocate" stops of
  1-31 Kb (2 didgpu, 1 DYN) were the shared 20 GB cap: both seeds run alone.
  Seeded bootstrap, 1 h: 309 runs, 265 equal (76 with 1e15 ids), 8 crashes
  in DYN's subprocesses (didgpu alone runs all). 1 differed: with 2
  replicates, one empty, didgpu reported the analytic SEs; fixed (NEWS),
  now NA as in DYN.
- 29 Dec, arguments of the references without a didgpu counterpart (names
  that are only renamed left out). None for DIDmultiplegtDYN. did
  `att_gt()`: `weightsname`, `anticipation`, `clustervars`, `panel = FALSE`,
  `cband`; `aggte()`: `cband`, `clustervars`. fect: `X`, `W`, `force`, the CV
  options. eventstudyr: `controls`, `FE`/`TFE`. bacondecomp: covariates.
  contdid: event-study aggregation, `target_parameter = "slope"`, staggered
  timing. Each stops with R's "unused argument" (nothing is silently
  ignored); the help pages do not list them. Question for the maintainer.
- 29 Dec, new `didgpu_cs()` options (maintainer chose to add some before the
  freeze): `anticipation` (1,080 of 1,080 configurations equal to did's
  GitHub version; CRAN 2.5.1 differs in its pre-test and one base period,
  NEWS) and `weight` (did's `weightsname`; 720 of 720 configurations with
  weights fixed per unit and changing over time; unweighted output
  bit-identical on 192 fits incl. bootstraps). The weights test also
  passes against CRAN did 2.5.1.
- 29 Dec, weights with everything else (80 random panels against did's GitHub
  version: weights fixed, time-varying, zero for some units or missing for
  some rows; anticipation 0/1; never/not-yet; OR/IPW/DR; both bases;
  numeric or factor covariate; unbalanced; cohorts inferred; text ids): 80
  of 80 agree once the unbalanced panels with inferred cohorts are given
  `first_treat` (the documented, warned case). Weights x 7 change nothing
  and constant weights equal the unweighted fit, on all 79 fits.
- 29 Dec, a weighted `didgpu_cs()` fit downstream: `didgpu_honest_did()`
  (RM, Mbar 0/0.5/1) equals HonestDiD's `honest_did()` on did's weighted
  event study; `didgpu_loo()` by cohort (fast path) equals weighted refits;
  the cluster and multiplier bootstraps track the analytic SEs (ratios
  0.93-1.15 with 50 draws).
- 29 Dec, anticipation downstream: with anticipation = 1 and a universal
  base, the event study equals did's and `didgpu_honest_did()` (RM, first
  and second post periods) equals HonestDiD's `honest_did()`.
- 29 Dec, random differential audit of `didgpu_cs()` with the new options
  (aud2/audit3.R: random anticipation 0-2 and weights none / fixed /
  time-varying on top of the usual random OR/IPW/DR, controls, covariate,
  base period, aggregation and unbalanced panels; did 2.5.1.906), 1 h on
  two streams: 37,838 agree, 633 both stop, 0 differ, in each of the nine
  anticipation x weights combinations.
- 29 Dec, aggregation windows on weighted fits (fixed and time-varying
  weights, anticipation 0/1): event (`min_e`/`max_e`, `balance_e`, both),
  group and calendar with `min_e`/`max_e`, incl. the overall summaries: 48
  of 48 equal did's `aggte()`.
- 29 Dec, methods on 54 weighted fits with anticipation 0/1 (20 random
  panels from 8 units, both bases, some bootstrapped, some with missing
  outcomes): print, tidy, the four aggregations, HonestDiD and
  leave-one-out run without error.
- 29 Dec, all-family random differential audit on fresh seeds after the new
  options (aud2/audit3.R, 2 h): bacon 28,095, contdid 55,700, cs 18,586
  (random weights and anticipation; 336 both stop), fect 5,334, eventstudyr
  30,847 (20,564 both stop), static 5,751, twfe 57,440 agree; twfe 4 SEs from
  fixest singletons (estimates to 4e-16). No other difference.
- 29 Dec, independent review (fresh-context agent, read-only) of the
  anticipation and weights commits against did's source: found that the
  cell checks ignored the weights (zero-weight units turned cells NA), that a
  column could not be both weight and covariate, and that weights were
  checked before incomplete rows were dropped (Inf weights kept). All three
  fixed and confirmed against did 2.5.1.906; unweighted output bit-identical
  on 192 fits. It also noted that `didgpu_honest_did()` with anticipation
  drops event time -1 as the reference, as did's `honest_did()` does (kept).
- 29 Dec, two more independent reviews (fresh-context agents, read-only) of
  the 24-29 Dec code commits. Ids, time types and input checks: the shared
  bootstrap resampler shifted raw ids (ids near 4e15 merged in 26 of 200
  draws), `trends_nonparam` beyond 15 digits changed the
  `less_conservative_se` SEs, `didgpu_twfe()` with monthly Dates took leads
  one day apart, the continuous estimators dropped NA-outcome rows before
  the duplicate check, and the weight note grouped un-ranked ids. Bootstraps
  and covariates: factor ids with unused levels drew among too many
  clusters (SEs differed from DYN's), and text ids that read as numbers <= 0
  collided in the CS bootstrap. All fixed; each reproduction now equals the
  reference (DYN 2.4.2 for the factor and negative-text ids, to 7 digits).
  96 seeded bootstrap fits (didgpu, fect, cs; int, text, numeric-text and
  factor ids; with and without clusters) are bit-identical before and after.
  Kept: `by` values beyond 15 digits merge in DYN as well
  (`levels(factor())`), and TestMechs' mixed-case text mediators.
- 30 Dec (night), on the build with every fix of 29 Dec (681015a):
  - twfe and fect random audits (aud2/d6, 30 min each): twfe 65,982
    compared, 10 SEs off by up to 3e-4 on panels with missing cells, the
    documented singleton difference from fixest (estimates to 8e-16);
    fect 2,341 agree, 1 both stop.
  - DYN 2.4.2 seeded-bootstrap audit (aud2/bootaud3.R, 45 min) with text
    ids, factor ids with unused levels and negative seeds drawn at random:
    202 compared, all agree (effects, SEs, vcov, joint p-values); 7 both
    stop; 23 only DYN stops (19 its bootstrap's callr subprocess could not
    start R under the job cap, 4 its own internal errors); 14 processes
    died inside DYN (didgpu alone runs those panels).
  - eventstudyr FHS audit (aud2/d8, 25 min; policy named `z`, because
    eventstudyr's own proxyIV choice looks only for `z_fd_lead*`, the
    documented slip; with `D` it always stops): 38,342 compared, 12,838
    both stop. 428 differ by more than 1e-8; the 82 above 1e-6 are all
    weak-instrument fits (coefficients 62 to 30,885, SEs 121 to 1.4e8),
    every gap below 4.5e-8 SE, same proxyIV picked. The earlier harness ran
    FHS with pre = 0, where both stop by eventstudyr's rule.
  - DYN 2.4.2 analytic-SE audit (aud2/anaaud4.R, 45 min; random options with
    `less_conservative_se`, `trends_nonparam` labels near 1e15, text and
    factor ids): 778 compared, all agree (263 with less_conservative_se, 121
    with trends_nonparam); 39 both stop; 3 only DYN stops (its own errors).
    42 of those runs died inside DYN under the job cap (exit 127); run one
    at a time without it, all 42 agree.
  - all-family random audit (aud2/d9, 3 h, new seeds): contdid 90,672,
    twfe 91,803, eventstudyr 75,588 (8,312 both stop), bacon 51,358, cs
    18,468 (306), static 14,120 (1,008), fect 5,164 (3). Differences: twfe 8
    SEs (the documented singletons); FHS 55 above 1e-6, all weak-instrument
    fits, each below 4.6e-7 SE (the largest, 117,592 on coefficients of
    484,000, has SEs of 2.6e10).
  - fixest's `base_stagg` (95 units x 10 years, staggered), every family
    against its reference: didgpu_cs vs did 2.5.1.906, OR/IPW/DR x never/
    not-yet, event study and overall ATT, estimates and SEs to 2e-15;
    didgpu() vs DYN 2.4.2 (4 effects, 3 placebos) to 9e-16; didgpu_fect fe/
    ife/mc vs fect 2.4.5, ATT and bootstrap SE to 2e-14; bacon overall equal.
  - A paper's replication data: Wood, Tyler & Papachristos's Chicago
    procedural-justice training panel (`staggered::pj_officer_level_balanced`,
    560,520 rows, 7,785 officers x 72 months, 48 cohorts, no never-treated),
    complaints, sustained complaints and force: didgpu_cs vs did 2.5.1.906
    (not-yet-treated, event study -6..6) estimates, SEs and overall ATT to
    3e-18 (did 41 s, didgpu 52 s); didgpu() vs DYN 2.4.2 (6 effects, 3
    placebos) to 4e-18 (DYN 10-14 s, didgpu 7 s); didgpu_twfe vs fixest to
    4e-15. Peak memory 4.7 GB (DYN). didgpu_bacon on 1,500 sampled officers
    (47 cohorts; bacondecomp is too slow on all 7,785): all 2,162 2x2
    estimates and weights to 4e-13 (bacondecomp 73 s, didgpu 1 s);
    didgpu_fect fe on the full panel: ATT and effects to 2e-15.
  - The user's library updated to every reference version (30 Dec), so the
    gate now runs the GitHub-did tests: 86 files, 3,053 expectations, 0
    failed (b59e5ce). The did test files against CRAN did 2.5.1 (scratch
    libDidCRAN): 707 expectations, 0 failed, 5 skipped (GitHub-only).
  - GPU against R on the build with every 29 Dec fix (aud3/plb/gpu.R, 25 min,
    1,461 random panels; integer, text and factor ids; bootstraps with
    negative seeds; clusters, controls): didgpu(backend = "cuda") equals
    "r" to 3e-16 everywhere; didgpu_cs(backend = "cuda") point estimates
    and SEs equal "r" exactly. The 13 not compared both stop on did's
    size rule (4 looked like a CUDA-only run: the harness had dropped the
    covariate from the CUDA call; with the same call both stop).
  - DYN 2.4.2 seeded-bootstrap audit at a 20 GB cap (aud2/bootaud5, 60 min):
    78 compared, all agree; 2 both stop; 4 only DYN stops (its bootstrap
    subprocess); no process died, so the deaths at 10 GB were DYN at the cap.
  - Independent review of every help page, README and api_reference against
    the code: 4 HIGH (resume = FALSE described as refusing to overwrite;
    didgpu_resume said to raise bootstrap_reps; honest_did ci_level ignored;
    loo df called optional), 14 MEDIUM, 14 LOW. All fixed (1998410), with
    code fixes for ci_level, plot CIs without a bootstrap, bootstrap_more
    restoring meta.json, didgpu_by NA rows and the cs_continuous
    control_group check; usage and arguments of every Rd already matched
    the formals.
  - CRAN-mode test time (NOT_CRAN unset, CRAN did): 299 s here; six long
    regression files now skip on CRAN (e733f9a), 146 s. R CMD check --as-cran
    261 s, tests 128 s.
  - Install without Suggests (hard dependencies and testthat only, NOT_CRAN
    true): 85 files, 1,930 expectations, 0 failed, 0 errors, 170 skipped.
  - all-family random audit on the build with the help-page fixes (aud2/d10,
    2 h, new seeds): twfe 63,203, contdid 59,972, eventstudyr 47,617 (5,271
    both stop), bacon 29,918, cs 11,615 (198), static 9,270 (662), fect 3,145.
    Differences: twfe 7 SEs (singletons); FHS 43 above 1e-6, weak-instrument
    fits, each below 1.1e-9 SE.
  - DYN 2.4.2 analytic-SE audit, random options (aud2/anaaud6, 55 min, 20 GB):
    934 compared, 933 agree; 31 both stop; 2 only DYN stops (its own errors).
    The one difference is the documented `Av_tot_eff` case: a treatment going
    up and down with same_switchers + dont_drop_larger_lower, where one
    direction's changes sum to 0, DYN's NaN becomes 0 (SE 0), and didgpu
    reports the other direction's 1.906 (effects and placebos equal; without
    either option the two agree). 9 runs died inside DYN: polars "memory
    allocation failed" at the cap.
  - DYN 2.4.2, the less common options (aud2/optaud.R, 50 min: by, by_path,
    design, date_first_switch, predict_het, normalized_weights, reset,
    avg_time_periods, more_granular_demeaning, save_sample; with cluster,
    controls, weight), every numeric element of the two results matched by
    name: 1,118 compared, 1,116 agree; 11 only DYN stops (its own errors,
    e.g. a malformed predict_het formula). The 2 differences were DYN's
    delta_D_avg_total once (it gave didgpu's value on every rerun). Found:
    each by_level lacked DYN's N_switchers_effect_k (fixed). Not copied:
    DYN's undocumented `controls_globals` (its internal regression matrices).
    Second run on the fix (new seeds): 1,119 compared, 1,118 agree; the only
    DYN-only elements left are `controls_globals` (all 222 such panels have
    controls). One more one-off DYN delta_D_avg_total (1.891 in the audit,
    1.488 = didgpu's on 6 reruns); all 3 such cases had
    less_conservative_se (via more_granular_demeaning) with trends_nonparam,
    so DYN's value there is not reproducible run to run; didgpu's is.
  - 3-hour DYN 2.4.2 run on bbd954c (one process, 20 GB): seeded bootstrap
    388 compared, all agree (13 both stop, 18 only DYN stops in its bootstrap
    subprocess, 3 processes died inside DYN); less common options 1,679
    compared, all agree, no DYN-only element but controls_globals (31 only
    DYN stops, its own errors).
  - Overnight all-family random audit on bbd954c (aud2/d11, 4 h, new seeds):
    twfe 109,780, contdid 100,384, eventstudyr 90,500 (10,013 both stop),
    bacon 62,339, cs 22,040 (338), static 18,034 (1,289), fect 6,249.
    Differences: twfe 13 SEs (singletons); FHS 59 above 1e-6, weak-instrument
    fits, each below 1.6e-9 SE. No other difference.
  - DYN 2.4.2 analytic-SE audit, random options, on bbd954c (3 h, 20 GB):
    2,835 compared, 2,834 agree; 138 both stop; 10 only DYN stops (its own
    errors); the one difference is the documented Av_tot_eff case again
    (same_switchers + dont_drop_larger_lower, treatment up and down: DYN 0
    with SE 0, didgpu 0.838; effects equal). 22 runs died inside DYN (polars
    memory allocation; 2 segfaults).
- 31 Dec, reference versions rechecked: CRAN did 2.5.1, DIDmultiplegtDYN
  2.4.2, fect 2.4.5, DRDID 1.4.1, fixest 0.14.2, eventstudyr 1.2.1, contdid
  0.1.3, HonestDiD 0.2.8, DIDmultiplegt 2.1.0, bacondecomp 0.1.1, estimatr
  2.1.0, fastglm 0.1.5, ptetools 1.1.0, all unchanged; GitHub heads did
  9ead26b, DYN c20b1d0, fect eccc973 (2.4.5), unchanged. New: BMisc 1.4.12
  (did's dependency), which changes only drop_collinear(); none of did,
  DRDID, contdid, ptetools or HonestDiD calls it.
  - HonestDiD re-audit after the ci_level fix (aud3/h8.R, 1,202 random CS
    panels): event-study estimates to 1.5e-14 and covariances to 2.7e-14 of
    did's; RM bounds on 153 of them at alpha 0.05 or 0.10, given to didgpu as
    `alpha` or `ci_level`, equal HonestDiD's to 7e-15. 171 stop in didgpu only
    (event times not consecutive; HonestDiD's honest_did() refuses them too,
    the harness's reference side does not call it). 10 'Inf' rows are a
    harness artifact (calendar gaps: no e = -1, so x[-integer(0)] is empty).
  - fect bootstrap re-audit on bbd954c (aud3/fid/bse4.R, 50 min, 146 random
    panels x fe, ife (r = 1, 2), mc (CV, fixed lambda), 30 replicates;
    reversals, missing cells, text ids, no never-treated, treated cells
    without an outcome, negative seeds): 705 compared, ATT, SE and
    event-time SEs to 6e-13; 25 both stop (mc CV with no eligible unit, with
    fect's message); none stops on one side only.
  - fect placebo re-audit (aud3/plb/plb2.R, 45 min, 243 random panels x fe,
    ife, mc (fixed lambda), 1-3 placebo periods, 30 replicates; reversals,
    missing cells, treated cells without an outcome, negative seeds): 724
    compared, placebo estimates and SEs equal fect(placeboTest = TRUE, se =
    TRUE) to 5e-13; 4 both stop with the same message; 1 fect could not start
    its worker (connectTimeout).
  - TestMechs re-audit on bbd954c (aud2/sn4.R, 30 min x 2): 22,876 data sets,
    22,689 both ran: statistic bit-identical everywhere, reject decision equal
    everywhere; critical value and p-value differ on 2, both the documented
    two-level refinement slip of TestMechs (its cv 1.642 = qchisq(0.8, 1)
    from all inequalities; didgpu keeps positive denominators). Stops: 98
    both (infeasible program), 50 TestMechs only (its documented diag()
    slip), 38 both on a one-level mediator; 5 TestMechs GLPK stalls.
  - CS random audit on the DR-default build b88092b (aud2/d12, 40 min x 2):
    24,082 compared with did 2.5.1.906, all agree; 399 both stop.
  - All-family random audit on the DR-default build (aud2/d13, 2 h, new
    seeds): twfe 66,060, contdid 65,248, eventstudyr 51,382 (5,798 both
    stop), bacon 32,940, cs 12,528 (216), static 9,735 (695), fect 3,439.
    Differences: twfe 9 SEs (singletons, panels with missing cells); FHS 37
    above 1e-6, weak-instrument fits, each below 7.6e-9 SE.
  - Overnight 31 Dec DYN 2.4.2 run on the DR-default build (one process, 20
    GB): seeded bootstrap 135 compared, 134 agree, the other the documented
    Av_tot_eff bootstrap case (DYN counts a replicate without it as 0: SE
    0.481, didgpu 0.030; every effect and placebo SE equal, negative seed);
    DYN hung 80 min on one panel (continuous + trends_lin + bootstrap;
    didgpu alone 6 s), so the loops now time out each panel at 15 min. Less
    common options 1,372 compared, all agree; only controls_globals is
    DYN-only; 21 only DYN stops (its own errors).
  - Overnight 1 Jan all-family audit on the DR-default build (aud2/d14, 4 h):
    twfe 112,087, contdid 110,220, eventstudyr 91,913 (10,094 both stop),
    bacon 64,945, cs 23,846 (394), static 18,227 (1,302), fect 6,998 (1).
    Differences: twfe 13 SEs (singletons); FHS 65 above 1e-6, each below
    4.4e-9 SE; cs 1 (1.8e-7 on a cohort with ATT 107.6 and SE 84.9, a
    near-degenerate DR fit on an unbalanced weighted panel, 1.7e-9 relative;
    every other cohort to 3e-16).
  - DYN 2.4.2 analytic-SE audit, random options, on the DR-default build
    (aud2/anaaud9, 3 h, 20 GB, 15-min per-panel limit): 3,072 compared, all
    agree; 134 both stop; 9 only DYN stops (its own errors); 18 runs died
    inside DYN (1 segfault; not traced one by one, earlier ones were its
    polars memory allocation).
  - DYN 2.4.2 seeded-bootstrap audit on the DR-default build (aud2/bootaud10,
    3 h, 15-min per-panel limit): 837 compared, 836 agree, the other the
    documented Av_tot_eff bootstrap case (a replicate without it: DYN 0.329
    counting it as 0, didgpu 0.216 leaving it out; every effect SE equal);
    45 both stop; 46 only DYN stops (mostly its bootstrap subprocess); 11
    runs died inside DYN. No hang.
  - Large-panel all-family audit (aud2/d15, AUDIT_BIG: 300-1,500 units x
    8-15 periods, 2 h): contdid 63,657, twfe 50,280 (no singleton SE gaps
    at this size), eventstudyr 10,959, cs 3,618, static 1,614 (115 both
    stop), bacon 513, fect 372, all agree except FHS: 72 above 1e-6, all
    weak-instrument fits (coefficients 4 to 42,005 where the effect is
    about 1); gaps 1e-9 to 1.1e-6 SE (the largest on SEs of 1.2e8; on the
    fits with SEs of 1 to 7, about 1e-8 SE). The same gaps at the default
    tol (1e-10) as at 1e-12, so they are rounding in the ill-conditioned 2SLS
    solve, not the demeaning tolerance.
  - Large-panel DYN 2.4.2 analytic-SE audit (aud2/anaaud10: 300-600 units x
    6-10 periods, random options, 2 h, 20 GB): 1,664 compared, all agree; 97
    both stop; 11 only DYN stops (its own errors, one polars "memory
    exhausted"); 74 runs died inside DYN (the one traced: didgpu done, then
    polars "memory allocation failed" at the cap; DYN needs more than 20 GB
    on such panels).
  - Large-panel fect bootstrap audit (aud3/fid/bse5.R: 100-300 units x 10-16
    periods, fe, ife (1, 2), mc (CV, fixed lambda), 30 replicates, 45 min):
    666 compared, ATT, SE and event-time SEs equal fect 2.4.5's to 4e-13; 24
    both stop; none on one side only.
- 29 Dec (night), independent review (fresh-context agent) of the fect
  bootstrap port, its runs against fect 2.4.5: a treated cell without an
  outcome (row kept) was counted as a reversal, a third class of draws (SE
  0.156 vs fect's 0.208; fect decides hasRevs on I.D, the treatment-observed
  cells); a negative seed made replicate -seed the point estimate (0.233 vs
  0.512; didgpu() refused negative seeds, which DYN takes: now allowed, = DYN);
  the checkpoint revision was not raised. All fixed;
  every reproduction now equals fect, and 36/36 panels with missing treated
  outcomes (fe, ife, mc; with and without reversals) to 1e-13. Equal before
  and after: RNG kinds (default, L'Ecuyer-CMRG, Rounding), a large user
  lambda, data.table, text/factor ids, one or no never-treated, one treated,
  reversals with an unbalanced ife fit; n_workers = 2 bit-identical to 1.
- 29 Dec (evening), all-family random audit on the new build (aud2/d5, 75
  min): cs 18,001, contdid 53,482, bacon 26,867, static 5,525, eventstudyr
  4,212, fect 1,260 agree (3,509 both stop); no difference (twfe not reached).
- 29 Dec, fect's bootstrap reproduced (aud3/fid). Its replicates: treated,
  control and reversing units drawn separately, again until every period
  has an untreated observation, replicate j from doRNG's j-th stream
  (draws identical, 6/6, both of fect's paths); with mc + CV the streams
  start from the state the CV leaves; mc replicates refitted as two-way FE
  when the point fit has validF = 0 (fect's accu(abs(low-rank)) < 1e-10,
  read in fect's C++; checked against fect:::inter_fe_mc). Audit: 30 random
  panels x fe, ife (r = 1, 2), mc (CV, fixed lambda), 50 replicates,
  reversals, missing cells, text ids, no never-treated: 145/150 ATT, SE and
  event-time SEs to 2e-13; the other 5 are mc CV where fect stops (no unit
  with min.T0 + 3 untreated periods), and didgpu now stops as well (it ran
  a CV of its own). A resumed mc run equals one straight through (it used a
  default lambda: SE 0.307 vs 0.245 before).
  `didgpu_fect_placebo()` ported the same way (aud3/plb): 16 random panels x
  fe, ife, mc (fixed lambda), 1-3 placebo periods, reversals, missing cells:
  48/48 placebo estimates and SEs equal fect(placeboTest = TRUE, se = TRUE)
  to 2e-14. The gate's library has fect 2.4.1 (defaults tol 1e-3, 1000
  iterations); with 2.4.5's tolerance passed, its bootstrap SEs equal
  didgpu's as well, so the tests pass both.
- 29 Dec, fect mc cross-validation by id type (aud3/fid): 12 random panels x
  integer, text and permuted ids. fect's CV draws depend on the unit order
  (text ids sort "10" before "2"), and didgpu follows: 36/36 agree to
  1.3e-15 after the same set.seed() (se = FALSE). With bootstrap SEs fect
  sets the seed before its CV (set.seed(seed) on its default parallel path,
  seed + 1 with parallel = FALSE); didgpu did not, and picked another lambda
  on 6/36 (ATT up to 0.08). Fixed; 36/36 agree to 1.8e-15 under different
  session seeds. The bootstrap SEs themselves use didgpu's own draws
  (checked by coverage, 94.5-95.7%), not fect's.
- 24 Dec, reference versions rechecked: CRAN did 2.5.1, DIDmultiplegtDYN
  2.4.2, fect 2.4.5, DRDID 1.4.1, fixest 0.14.2, eventstudyr 1.2.1, contdid
  0.1.3, HonestDiD 0.2.8, DIDmultiplegt 2.1.0; GitHub heads did 9ead26b,
  DYN c20b1d0 (21 Dec, = 2.4.2), fect, DRDID, contdid, eventstudyr and
  ptetools at their releases, TestMechs d95a999. Nothing new since 22 Dec.
- 24 Dec, install without Suggests (hard dependencies and testthat only):
  84 files, 1,874 expectations, 0 failures, 160 skipped.

## Week 1 (21–27 Dec): the new reference, and every function covered

1. **Use 'DIDmultiplegtDYN' from GitHub as the reference.** Its authors fixed three
   things on 18 Dec (commit bbaa6d5): the covariance matrix `coef$vcov`, placebo
   `N`, and `effects_equal` with a range. These fixes are not on CRAN yet.
   - Rerun every earlier `didgpu()` audit against it. These audits used CRAN
     2.4.1: missing values, panel designs, `continuous`, the less common options
     (`by`, `by_path`, `design`, `date_first_switch`, `normalized_weights`,
     `avg_time_periods`, `reset`), and the bootstrap with the same seed.
   - Compare the full `coef$b` and `coef$vcov` in every audit from now on.
     `$coef` was left out until 21 Dec, which is why the covariance was never
     checked.
2. **Every exported function compared or tested against a known truth.** Make a
   table of the 39 exports, with what each was checked against, and fill the
   gaps:
   - `didgpu_fect_equivalence()` against fect's equivalence test;
   - `didgpu_equivalence()` and `didgpu_joint_placebo()`;
   - `didgpu_loo()`;
   - `didgpu_cs_aggregate()` against `did::aggte()` with every option;
   - `didgpu_by()` and `didgpu_by_path()`;
   - `didgpu_honest_did()` on a `didgpu()` fit, which uses `coef$vcov`;
   - `didgpu_bootstrap_more()` and `didgpu_resume()`: a resumed run must equal a
     run done in one go;
   - `didgpu_compare()`, `didgpu_tidy()` and `didgpu_glance()`;
   - the S3 methods `coef()`, `vcov()` and `confint()`.
   Coverage table (22 Dec; "files" = test files that call it):

   | Export | Checked against | Files |
   |---|---|---|
   | `didgpu()` | GitHub DYN: random-panel audits (missing values, designs, `continuous`, rare options, bootstrap with seed), `coef` | 43 |
   | `didgpu_by()`, `didgpu_by_path()`, `didgpu_compute_paths()` | DYN `by`/`by_path` (1,600 panels, 21 Dec) | 2, 1, 1 |
   | `didgpu_bootstrap_more()`, `didgpu_resume()`, `didgpu_init_checkpoint()`, `didgpu_load_checkpoint()`, `didgpu_aggregate_cells()` | a resumed run equals one run (fixed 21 Dec); checkpoint round trip | 1, 2, 1, 1, 1 |
   | `didgpu_loo()` | DYN on each subset (fixed 21 Dec) | 4 |
   | `didgpu_honest_did()` | HonestDiD on DYN's own `coef`; HonestDiD's `honest_did()` on did 2.5.1.906's event study (4,000 random panels, 23 Dec) | 4 |
   | `didgpu_equivalence()`, `didgpu_joint_placebo()` | TOST formula; DYN's `p_jointplacebo` and the Wald formula | 1, 2 |
   | `didgpu_cs()` | did 2.5.1 and 2.5.1.906 `att_gt()` with DRDID 1.4.1; random panels | 18 |
   | `didgpu_cs_aggregate()` | `did::aggte()` of did 2.5.1.906, random windows (11,147 panels) | 3 |
   | `didgpu_cs_continuous()` | contdid `cont_did()`: 2-period panels exact; staggered timing not supported | 2 |
   | `didgpu_fect()`, `didgpu_fect_equivalence()` | fect 2.4.1 (its own algorithms and CV, seeded; random panels, simdata, turnout), fect's `diagtest()` TOST | 16, 1 |
   | `didgpu_fect_placebo()` | `fect(placeboTest = TRUE)` | 2 |
   | `didgpu_bacon()` | bacondecomp: castle, math_reform, divorce; 10,000 random panels (23 Dec) | 2 |
   | `didgpu_freyaldenhoven()` | eventstudyr | 2 |
   | `didgpu_twfe()` | fixest; `lm()` with its own leads, lags and CR1 SEs (10,000 random panels, 24 Dec) | 4 |
   | `didgpu_test_sharp_null()` | TestMechs 0.1.0 (GitHub head d95a999): 33,000 random data sets, statistic identical to the last bit (23 Dec); size and power 20 Dec | 1 |
   | `didgpu_did_static()` | DIDmultiplegt 2.1.0 `mode = "old"` with its `lag()` import repaired: 3,355 binary and 1,640 mixed random panels agree, also with several rows per cell | 2 |
   | `didgpu_did_continuous()` | simulation with a known dose-response; Monte Carlo in week 2 | 4 |
   | `didgpu_compare()`, `didgpu_tidy()`, `didgpu_glance()`, `tidy`/`glance` methods, `coef()`, `vcov()`, `confint()` | the result they summarise; `confint(level=)` equals a fit at that level | 3, 3, 1 |
   | `didgpu_event_study_data()`, `didgpu_summarize_panel()`, `didgpu_estimate_runtime()` | the result / panel they describe | 1, 2, 1 |
   | `didgpu_simulate_panel()`, `didgpu_simulate_panel_bidir()` | generators (seeded) | 38, 5 |
   | `didgpu_backend_info()`, `didgpu_has_cuda_support()`, `didgpu_cpu_hello()`, `didgpu_run_saxpy()` | backend utilities; GPU vs R in week 2 | 1, 8, 0, 1 |

3. **Vary the panel, not only the options:** no never-treated units,
   always-treated units, one cohort, gaps in the calendar, text ids, and missing
   values inside rows (outcome, treatment, covariate, weight, cluster).

## Week 2 (28 Dec – 3 Jan): known truths and real data

4. **Monte Carlo with a known answer**, for bias and 95% coverage:
   - functions without a reference: `didgpu_fect_placebo()`, `didgpu_loo()`,
     `didgpu_did_continuous()` (nonparametric edge), `didgpu_test_sharp_null()`
     (size and power, done 20 Dec);
   - one run per main estimator as a check on the check.
5. **Real data from published papers.** These double as the JSS case study:
   - `favara_imbs` with all options, against GitHub 'DIDmultiplegtDYN';
   - mpdta;
   - the fect example data;
   - castle, divorce and math_reform;
   - eventstudyr's example data;
   - one new paper's replication files (done 30 Dec: the Chicago
     procedural-justice panel from 'staggered').
6. **Installs and platforms:**
   - an install without 'polars' and without any Suggests
     (`_R_CHECK_DEPENDS_ONLY_`);
   - R-devel on r-universe;
   - the GPU build against the R build (done 30 Dec: 1,461 panels, equal);
   - memory on large panels.

## Before submitting (4–7 Jan)

7. **Check the reference packages for new versions** (last check 22 Dec:
   fect 2.4.5, DIDmultiplegtDYN 2.4.2, DRDID 1.4.1, fixest 0.14.2,
   eventstudyr 1.2.1; did on GitHub 2.5.1.906): every reference in
   Suggests, and did's GitHub version. If one changed, rerun its audit.
8. **5 Jan: code freeze.** Only fixes after this.
9. **6 Jan: final checks:**
   - full test suite and `R CMD check --as-cran` on a quiet machine;
   - r-universe OK on all platforms;
   - check time in `cran-comments.md`.
10. **First day CRAN accepts submissions:** fill in the form, then wait for the
    maintainer's explicit go-ahead on that exact tarball. The maintainer clicks
    the confirmation e-mail. The 0.2.0 confirmation link must never be used.

If an audit finds a wrong estimate that is in common use, it is fixed and the
whole of step 9 is repeated, whatever the date.
