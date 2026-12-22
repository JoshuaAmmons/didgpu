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
   - one new paper's replication files.
6. **Installs and platforms:**
   - an install without 'polars' and without any Suggests
     (`_R_CHECK_DEPENDS_ONLY_`);
   - R-devel on r-universe;
   - the GPU build against the R build;
   - memory on large panels.

## Before submitting (4–7 Jan)

7. **Check the reference packages for new versions:** 'DIDmultiplegtDYN' (CRAN
   2.4.2?), 'did', 'fect', 'contdid', 'HonestDiD', 'eventstudyr'. If one changed,
   rerun its audit.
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
