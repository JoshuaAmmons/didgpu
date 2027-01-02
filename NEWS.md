# didgpu 0.2.3

## `didgpu_cs()` now uses the doubly robust estimator by default

- **`est_method` now defaults to `"DR"`**, as `did::att_gt()` defaults to
  `"dr"`; it was `"OR"`. This affects calls to `didgpu_cs()` that have
  `covariates` and do not name `est_method`: they now give did's default
  estimates. Without covariates, OR, IPW and DR give the same numbers, so
  nothing changes. To get the earlier results, pass `est_method = "OR"`.
- The change was first made in the development version on 31 December 2026
  under the version number 0.2.2, so copies of 0.2.2 exist with either
  default. Upgrade to 0.2.3, or name `est_method` in every call.
- The help pages now also say that did's default standard errors are a
  multiplier bootstrap (didgpu's default is the analytic standard errors,
  did's `bstrap = FALSE`), that HonestDiD's `honest_did()` defaults to the
  smoothness restriction (didgpu's to relative magnitudes), and that
  `didgpu_cs()` takes text unit ids, which did refuses.

## Credit for adapted code

- `inst/COPYRIGHTS` now also credits the text of some messages adapted from
  'did' (GPL-3), one warning and one error from 'eventstudyr' (MIT, with its
  notice), one error from 'contdid' (GPL-3), and `.invsym()` in
  `R/controls.R`, adapted from 'DIDmultiplegtDYN'.
- `Authors@R` now lists the authors of that code, every author of 'fect', and
  two authors of 'DIDmultiplegtDYN' who were missing, as contributors, with
  the copyright holders that each package's licence names.
- The title and description now describe the whole package, and
  `?didgpu` lists every package code is adapted from.

# didgpu 0.2.2

## `didgpu_fect()` gives the numbers of 'fect'

- Every method now runs fect's own fitting algorithm (fect 2.4.5, ported
  from its C++), from fect's starting fit, so that at the same `tol` the
  estimates are fect's: on 1,684 random panels `"fe"`, `"ife"` and `"mc"`
  (fixed or cross-validated `lambda`) agree with fect 2.4.5 to 2e-13, and
  the placebo tests to 4e-10. The starting fit comes from 'fixest', as in
  fect, when 'fixest' is installed (it always is with fect): fixest stops
  short of the exact least-squares fit, and at fect's tolerance that
  shows in the estimate (by up to 1e-7, 2e-4 in a placebo test with
  `"ife"`). Without 'fixest' the start is the exact fit. Before, didgpu fitted the same model with
  its own algorithm, which stops at a different point: with `ife` at
  fect's tolerance the estimates differed by up to 0.42.
- The default `max_iter` is now fect's, 5000 (was 500); `tol` stays
  `1e-5`, fect's default since 'fect' 2.4.5 (2.4.1 used `1e-3` and 1000
  iterations; pass those for its numbers).
- With `method = "mc"` and no `lambda`, `lambda` is now chosen by fect's
  own cross-validation (rolling hold-outs in 20 folds, MSPE, the 1-SE
  rule), and the estimate is fect's. fect draws its folds from the
  session's random-number stream, and so does didgpu: after the same
  `set.seed()`, the two select the same `lambda`. Before, didgpu used a
  cross-validation of its own, which picked another `lambda`: the
  estimate was 5.56 where fect's is 6.37 on `simdata`.
- `lambda` is now on fect's scale. didgpu used to take it multiplied by
  the number of cells (N T), so a `lambda` copied from fect gave another
  fit: 5.56 where fect gives 7.62 at `lambda = 0.05` on `simdata`.
  `$diagnostics$lambda` reports it on the same scale.
- The cross-validated `lambda` was kept on the data frame passed in, and a
  later call on the same data reused it without cross-validating again,
  whatever its options. It is now kept for one call only.
- `didgpu_fect_placebo()` fits with the same algorithms and defaults, so its
  placebo effects are those of `fect(placeboTest = TRUE)` (to 2e-8 on
  random panels and on `simdata`). Its `lambda` is on fect's scale too: it
  was passed on unscaled, so `"mc"` fitted with almost no penalty (on
  `simdata` at `lambda = 0.01`, placebo effects near 4.6 where fect's are
  near 1.4). Like fect, `"mc"` now needs a `lambda` in a placebo test;
  without one it stops with fect's message.

## `didgpu_cs()` takes `anticipation` and sampling weights

- **`weight`**, did's `weightsname`: sampling weights, non-negative with a
  positive mean (did's check and message). Each cell's OR, IPW and DR
  estimator uses them as DRDID does, normalized to mean 1. When they change
  over time a panel cell takes them from the earlier of its two periods, as
  did does by default (with did's note), and an unbalanced panel gives each
  row its own; did's `fix_weights` options are not offered. The
  aggregations weight cohorts by their weighted size, as did's `pg`, with
  the weighted correction for estimated weights; `att_gt` gains a
  `w_cohort` column. On 30 random panels with weights fixed per unit and
  weights that change over time (never and not-yet-treated controls, OR,
  IPW, DR, varying and universal base, balanced and unbalanced, with and
  without a covariate) the ATT(g,t), SEs, four aggregations and pre-test
  equal did 2.5.1.906's in 720 of 720 configurations. Without weights the
  results are the same to the last bit. Weighted fits run in R.
- With weights, did's checks of a cell (overlap of the propensity score,
  rank of the control units' regression, and, on an unbalanced panel,
  enough positive-weight rows per group and period) look only at units
  with a positive weight, as did's GitHub version does; a zero-weight unit
  cannot turn a cell into NA (did 2.5.1 on CRAN does not yet do this). A
  column can be both the weight and a covariate. Rows with a missing or
  infinite outcome, period, weight or covariate are dropped before the
  weights are checked, as in did. Found by an independent review.
- **`anticipation`**, as in `did::att_gt()`: units may respond a periods
  before they are treated. Cohort g's post-treatment cells are compared
  with period g - a - 1; the not-yet-treated controls must be untreated a
  periods later; a cohort treated in the first a + 1 periods, or after the
  last period plus a, is handled as did handles it; without never-treated
  units the periods from the last cohort's g - a on are dropped (also after
  balancing); and the pre-test uses only event times before -a. did's
  checks and its note are given. On 30 random panels (a = 0, 1, 2; never
  and not-yet-treated controls; OR, IPW, DR; varying and universal base;
  balanced, unbalanced, without never-treated units, with a covariate),
  the ATT(g,t), their SEs, the four aggregations and the pre-test equal
  did 2.5.1.906's in 1,080 of 1,080 configurations (in 36 both stop at
  aggregation, as nothing post-treatment is left).
- did 2.5.1 on CRAN counts the anticipation periods as pre-treatment in its
  pre-test (p = 0 on a panel where they carry the anticipation effect; did's
  GitHub version gives 0.419) and, under a varying base period, compares the
  cells inside the anticipation window with another period than g - a - 1,
  which its own code says they use. did's GitHub version fixes both, and
  didgpu follows it.

## Duplicated rows and missing ids or periods

- `didgpu_cs()` now stops, as did does, when a unit is observed more than
  once in a period ("The value of idname must be unique (by tname)...").
  It used to drop both copies of the row and estimate on the rest. As in
  did, rows without an id or a period are left out of this check.
- `didgpu_fect()` now stops, as fect does, on a duplicated unit-period row
  ("Observations are not uniquely defined by unit and time indicators.").
  It used to keep one copy. As in fect, this check comes first and counts
  two rows with missing ids in the same period as duplicates.
- **Numeric ids with more than 15 significant digits** (such as
  1e15 + 1, 1e15 + 2, ...) were merged into fewer units, because R's
  `as.character()`, `paste()` and `factor()` write them alike. On a
  simulated panel of 70 units `didgpu_twfe()` saw 66 (estimate 1.436
  instead of 1.276), `didgpu_cs()` gave other ATT(g,t),
  `didgpu_freyaldenhoven()` and `didgpu_fect()` stopped on duplicates
  that were not there, and the cluster bootstraps of `didgpu()`,
  `didgpu_fect()` and `didgpu_did_static()` merged units (SEs 0.369 and
  0.377 instead of 'DIDmultiplegtDYN''s 0.263 and 0.349), and so did the
  analytic clustered SEs of `didgpu()` for such cluster codes (0.219
  instead of 0.222). They now number
  such ids exactly and give the numbers of the same panel with ids
  1, 2, ...; other ids are unchanged, to the last bit. The estimates of
  `didgpu()` and `didgpu_bacon()` were not affected. Not followed: `lm(y ~ factor(id))`
  and eventstudyr 1.2.1 merge such ids too (eventstudyr's estimate was 0.05
  instead of 0.39), and fect 2.4.5 and bacondecomp stop; did,
  'DIDmultiplegtDYN' and 'DIDmultiplegt' keep them apart.
- The cluster bootstrap of `didgpu_cs()` and the bootstrap of
  `didgpu_did_static()` drew units in the order they first appear in the
  data, so the same panel with its rows in another order gave other SEs
  (found by checking each estimator against itself on relabelled,
  shuffled, shifted and rescaled copies of 32 random panels). They now draw
  in sorted order; on a panel sorted by unit, with the units as clusters
  (the default), the SEs are unchanged.
- **`didgpu_cs(backend = "auto")`, the default, now runs in R on every
  machine.** On a machine with a GPU it used to run the bootstraps there.
  The GPU bootstraps resample the influence functions with their own
  draws, so with the same `seed` their SEs differed from those of
  `backend = "r"` by bootstrap noise (200 draws: 0.3966 against 0.3927 on a
  simulated panel), and the same script gave other SEs on another machine.
  `backend = "cuda"` still uses the GPU. Estimates, analytic SEs and
  `didgpu()`'s bootstrap are the same on every backend.
- `plot()` of a `didgpu_loo()` result in which no leave-out has an estimate
  failed ("need finite 'xlim' values"); it now says there is nothing to
  plot. Leave-outs without an estimate get no bar. `didgpu_glance()` on
  anything but a `didgpu()` result says so, as `didgpu_tidy()` does, instead
  of "inherits(x, "didgpu_result") is not TRUE". Found by calling every
  method on 308 fits of 40 random panels.
- The cluster bootstrap of `didgpu_cs()` is about 60 times faster on large
  panels: 20 replicates on 64,000 units took 39 minutes and now take 38
  seconds. Each replicate was built one drawn unit at a time; it is now
  gathered at once. The SEs are the same to the last bit. Found by
  rerunning the memory and time audit at 640,000 rows, where every other
  estimator was as fast as on 24 Dec or faster.
- `didgpu()` with a bootstrap of which fewer than two replicates can be used
  (with 1 replicate, or 2 of which one estimates nothing) reported the
  analytic SEs, as if no bootstrap had been asked for. The SEs are now NA,
  as in 'DIDmultiplegtDYN', whose bootstrap SE needs two draws.
- **`didgpu_fect()`'s bootstrap is now fect's**, and so are its SEs (to
  4e-16 on random panels, `fe`, `ife` and `mc`, with reversals and missing
  cells). It resampled all units together with draws of its own, so its SEs
  were other numbers (0.180 where fect gives 0.188). Now, as
  `fect(se = TRUE, seed = )` on its default path:
  - treated, control and reversing units are drawn separately, again until
    every period has an untreated observation, replicate j from the j-th
    random-number stream doRNG gives it (`set.seed(seed)`, the generator
    switched to "L'Ecuyer-CMRG", `parallel::nextRNGStream()`; with `mc`
    and a cross-validated `lambda`, from the state fect's cross-validation
    leaves). The draws leave the session's random-number state as it was
    (with `mc` and a cross-validated `lambda`, the folds are drawn after
    `set.seed(seed)`, as in fect, which moves it);
  - with `mc`, a replicate is refitted as two-way fixed effects when the
    point estimate kept no factor (fect's `validF`: its low-rank part is
    below 1e-10 in absolute sum). didgpu refitted the penalised model;
  - the default `bootstrap_reps` is fect's `nboots`, 200 (was 100);
  - a checkpoint written by an earlier `didgpu_fect()` is refused on resume
    (its replicates are of the old kind);
  - `didgpu_fect_placebo()` likewise: its replicates are those of
    `fect(placeboTest = TRUE, se = TRUE)` (drawn from the units the placebo
    fit keeps, every period covered by an untreated cell not under test),
    so its SEs are fect's;
  - a resumed `mc` run (`checkpoint_dir`) refitted its replicates with a
    default `lambda` instead of the cross-validated one.
- `didgpu_fect(method = "mc")` without `lambda` now stops, with fect's
  message, when no unit has `min_T0 + 3` untreated periods for fect's
  cross-validation (for example when every unit is treated early). It ran
  a rolling-origin cross-validation of its own there and reported an
  estimate fect does not give. Pass `lambda` to fit such a panel.
- `didgpu_fect(method = "mc")` with bootstrap SEs and no `lambda` now
  cross-validates after `set.seed(seed)`, as `fect(se = TRUE, seed = )` does
  on its default path. It drew the folds from the session's random-number
  stream, so on 6 of 36 random panels it picked another `lambda` than fect's
  (ATT off by up to 0.08); now all 36 agree to 2e-15. Without bootstrap
  (`bootstrap_reps = 0`) the folds still come from the session, as with
  `fect(se = FALSE)`, which ignores `seed`.
- Help pages checked against the code (an independent review), and fixed
  where they said something the code does not do:
  - `didgpu(resume = FALSE)` discards the checkpoint and recomputes it (the
    page said it stopped instead of overwriting);
  - `didgpu_resume()` cannot raise `bootstrap_reps`; `didgpu_bootstrap_more()`
    does. It also does not restore `design`, `n_workers`, `graph_off`, ...;
  - `didgpu_loo()` needs `df`; `didgpu_glance()` columns are
    `n_switchers_e1` and `n_obs_e1`; `didgpu_equivalence()` and
    `didgpu_joint_placebo()` work without a bootstrap; `ci_level` in
    `didgpu()` is a whole number, as in 'DIDmultiplegtDYN'; with
    `n_workers > 1` the cells are saved when all workers finish; the
    bootstrap of `didgpu_did_continuous()` resamples units (it was called a
    multiplier bootstrap) and its differences span a unit's first to last
    period; `didgpu_compute_paths()` sorts the rows and writes
    "no_switch" / "no_obs"; `didgpu_fect_placebo(backend =)` is not used;
    value sections list what the functions return.
- `didgpu_honest_did(ci_level =)` was not read: `ci_level = 90` gave 95%
  bounds. It now sets `alpha` (give one of the two).
- `plot()` of a `didgpu()` fit drew no confidence intervals without a
  bootstrap, a rule from before the SEs were analytic; it now draws every
  finite interval.
- `didgpu_bootstrap_more()` raised `bootstrap_reps` in the checkpoint before
  checking the panel; with another panel it stopped and left the raised
  count behind. The checkpoint is now left as it was.
- `didgpu_by()` gave rows of NA in every subgroup for rows whose `by_var`
  is missing; those rows are now in no subgroup.
- With `by` or `by_path`, each `by_level_k` now holds its
  `N_switchers_effect_k` counts, as 'DIDmultiplegtDYN' returns them (they were
  only in a fit without `by`). Found by a random audit of these options.
- `didgpu_cs()` ran in R, without a word, on a `backend` it does not know (a
  typo); it now stops. `"cpu"` and `"reference"`, which `didgpu()` takes, run
  in R, as `"cuda"` does without CUDA or with `weight` (now documented).
- `didgpu_cs_continuous()` accepted and ignored any `control_group`; only
  "nevertreated" is implemented, and another value now stops.
- With a negative `seed`, one bootstrap replicate of `didgpu_fect()` was
  the point estimate: replicate b ran with `seed + b`, and 0 marks the point
  estimate (`seed = -2`: SE 0.233 where fect gives 0.512). Every replicate
  is now resampled. `didgpu()` refused a negative `seed`; it now takes any
  integer, as 'DIDmultiplegtDYN' does, with DYN's bootstrap SEs.
- **Bootstrap relabelling** (found by two independent reviews of the 24-29
  Dec changes, all confirmed and fixed):
  - A factor id or cluster with unused levels made the seeded bootstrap of
    `didgpu()` and `didgpu_fect()` draw among too many clusters (the
    unused levels counted): its SEs differed from 'DIDmultiplegtDYN''s
    (0.0945 instead of 0.1726 on a simulated panel). Unused levels are
    dropped first, and the SEs equal DYN's.
  - Repeated draws are relabelled by shifting ids by multiples of the
    largest one. For numeric ids near 4e15 the shifted ids passed 2^53 and
    merged, and for ids that span zero (numeric in `didgpu()`, or text that
    reads as numbers in `didgpu_cs()`) a shifted copy could land on another
    unit. Ids are ranked before shifting; text is read as numbers only when
    distinct ids stay distinct ("1" and "01" merged). Results for other
    ids are the same to the last bit.
- `trends_nonparam` values beyond 15 significant digits were merged in the
  `less_conservative_se` and `effects_equal` computations; they are now
  matched exactly.
- `didgpu_twfe()` with a Date time column whose periods are more than a day
  apart (monthly data) took the leads and lags one day apart and stopped with
  "rank-deficient"; it now says to pass the period as a number.
- `didgpu_cs_continuous()` and `didgpu_did_continuous()` check for duplicated
  unit-period rows before dropping rows with a missing outcome, as
  `didgpu_cs()` and did do.
- Checked with missing outcomes, treatments, periods and ids, duplicated
  rows, shuffled rows, data.table and tibble input, and unbalanced panels
  with missing outcomes. `didgpu()`, `didgpu_cs()`, `didgpu_fect()`,
  `didgpu_bacon()`, `didgpu_twfe()`, `didgpu_freyaldenhoven()` and
  `didgpu_did_static()` give their reference's numbers, or stop where it
  stops, except in the cases below.
- **`didgpu_cs()` with a factor or text covariate failed** ("No event times
  fall within the requested window"). It now builds did's covariates, with
  `model.matrix()` on the sample did keeps: a dummy for each level but the
  first, levels absent from that sample dropped, polynomial contrasts for
  an ordered factor, and text read as a factor. The ATT(g,t) and their SEs
  equal did's for OR, IPW and DR, also with a factor that has missing
  values or unused levels, or sits next to a numeric covariate.
- `didgpu_cs_continuous()`:
  - rows with a missing id were pooled into one unit; they are now dropped;
  - a duplicated unit-period row now stops with did's message (contdid
    fails with "non-conformable arrays"); didgpu used the first copy;
  - the dose is read from the earlier of the two periods, as contdid reads
    it from the first period. It came from whichever row came first in the
    data, so a dose coded 0 in the post period depended on the row order;
  - the base period is the period before the cohort's, as in ptetools; it
    was the cohort minus 1, which is not a period when periods are two apart;
  - ptetools' checks, with its messages: periods must be positive integers,
    a cohort must be one of the periods, and a cohort after the last period
    is never treated. With no untreated unit it stops with contdid's message.
- `didgpu_did_continuous()` likewise drops rows with a missing id (they
  formed one unit when they covered the first and the last period) and
  stops on a duplicated unit-period row (it used whichever copy came first
  or last in the data).
- Not followed in contdid 0.1.3: it fails on a missing outcome, dose, id or
  period, on an unbalanced panel (all "non-finite response" or similar) and
  on a dose of whole numbers (0 to 10 on a simulated panel: "invalid
  argument type");
  `didgpu_cs_continuous()` drops the incomplete units and estimates. When
  never-treated units have a positive dose, contdid places its knots using
  those doses too: it sets them to 0 only after the knots are chosen, on a
  copy of the data it does not use. didgpu places the knots on the treated
  units' doses, so the curve differs slightly (0.03590 against 0.03588 on a
  simulated panel).
- `didgpu()` was checked against 'DIDmultiplegtDYN' 2.4.2 with weights that
  are missing, zero for some units or rows, or whole numbers; clusters with
  missing values; controls that are missing or whole numbers;
  `trends_nonparam` with missing values or text; and all of these at once.
  So do `predict_het`, `trends_lin` (alone and with `trends_nonparam`),
  `same_switchers` (with `same_switchers_pl`), `normalized`, `continuous`,
  `switchers = "in"` and `"out"`, `only_never_switchers` and
  `dont_drop_larger_lower`, with and without missing outcomes and
  treatments. Estimates, SEs and counts agree exactly. Not followed: 'DIDmultiplegtDYN'
  stops inside polars on a text or factor `cluster` ("conversion from `str`
  to `f64`", "cannot cast categorical type") and on a logical control
  ("`subtract` operation not supported"). `didgpu()` runs, and its numbers
  equal those with the clusters coded as numbers or the control as 0/1.
- `didgpu_test_sharp_null()` takes a factor mediator (in level order), a
  text one (in sorted order) and a logical one, as 'TestMechs' does; it
  asked for numbers. With three or more levels its numbers are those of
  'TestMechs' for each. With two levels 'TestMechs' compares the labels
  with 0 and 1, so it tests something else on text, and on a factor whose
  levels are not in the order of its labels (not followed, as for numbers
  other than 0 and 1). Missing values, a logical treatment, row order,
  tibbles and text clusters give the numbers of 'TestMechs'.
- Not followed: 'DIDmultiplegt' (`mode = "old"`) puts all the rows with a
  missing id into one unit, so on a simulated panel it counted 58
  switchers instead of 56. `didgpu_did_static()` drops those rows, as
  'DIDmultiplegtDYN' does.
- Not followed: eventstudyr 1.2.1 stops with "missing value where
  TRUE/FALSE needed" when a period is missing, and with its
  duplicated-rows message when two rows with missing ids share a period.
  `didgpu_freyaldenhoven()` drops those rows; where eventstudyr runs
  (missing ids in different periods), its numbers are the same.

## Time columns that are dates, date-times, text or factors

- `didgpu()` with a date-time (`POSIXct`) time column stopped with "No
  treatment effect can be estimated": every period became `NA`. It now
  numbers the periods as 'DIDmultiplegtDYN' does, with polars' dense rank.
  Numbers, Dates and date-times sort by value. Text sorts by byte order,
  so `"B"` comes before `"a"` and `"10"` before `"9"`. A factor sorts by the
  byte order of its labels, not by its level order, as in
  'DIDmultiplegtDYN'. Before, didgpu used the locale's order for text and
  the level order for factors, which gave other estimates for mixed-case
  text and for factors whose levels are not in label order. Integer,
  numeric and Date columns give the numbers they gave before. On twelve
  kinds of time column (integers, gaps, negative numbers, Dates,
  date-times in UTC and local time, padded and unpadded text, mixed-case
  text, and factors in label, numeric, reversed and ordered level order),
  `didgpu()` now gives the estimates of 'DIDmultiplegtDYN' 2.4.2
  exactly, and so do `by_path` and the bootstrap. So does
  `didgpu_did_static()`, against 'DIDmultiplegt'.
- `didgpu_cs()` now stops, as did does, when the time column or
  `first_treat` is not numeric ("The time variable 't' must be numeric.
  Please convert it."). With a Date column it counted event time in days:
  the event study split cohorts between event times 365 and 366, and
  averaged the wrong cells. Group and calendar labels were day numbers.
  Text and factor columns failed inside the estimator.
- `didgpu_twfe()` with a text or factor time column failed inside a join.
  It now says that the column must be numeric, a Date or a date-time,
  because the leads and lags are taken by time value.
- `didgpu_freyaldenhoven()` gives eventstudyr's two messages for a time
  column that is not numeric or not whole numbers.
- `didgpu_fect()` with a factor time column put the periods in level order;
  fect reads a factor by its labels, in sorted order. The average effect
  agreed, but the effects by event time differed from fect's (or were all
  `NA` when the levels were reversed). They now equal fect 2.4.5 for
  factor, text, Date and date-time columns, for `"fe"` and `"ife"`, also on
  unbalanced panels.
- `didgpu_twfe()` with a factor or text treatment failed with "'x' must be
  numeric"; it now says that the treatment must be numeric or logical.
- Not followed: eventstudyr 1.2.1 leaves a logical policy column logical in
  its last lag, so the regression treats that lag as a factor and reports
  `z_lagKFALSE` (the coefficient with its sign flipped) and an `NA`
  `z_lagKTRUE`. `didgpu_freyaldenhoven()` treats a logical policy as 0/1,
  and its numbers are eventstudyr's on the same column coded 0/1.

## Bootstrap with text or factor ids

- **The cluster bootstrap of `didgpu()` and `didgpu_fect()` was wrong when
  the unit ids (or the clusters) were text or a factor.** A unit drawn more
  than once is given a new id; for text ids that new id was `NA`, so all
  repeated draws were merged into one unit. The SEs differed from those
  with numeric ids (on a simulated panel 0.131 instead of 0.146 for
  `didgpu()`, 0.096 instead of 0.121 for `didgpu_fect()`), and from
  'DIDmultiplegtDYN', whose bootstrap does not depend on the type of the
  ids. didgpu now gives DIDmultiplegtDYN's bootstrap with text and factor
  ids too. Results with numeric ids are unchanged, to the last bit.
- The same held for the cluster bootstrap of `didgpu_cs()`
  (`bootstrap_kind = "cluster"`): with text ids the SEs of the ATT(g,t)
  were 0.24 instead of 0.34 on a simulated panel, and factor ids gave
  slightly different ones. They no longer depend on the type of the ids.
- The resampling is also faster: 100 bootstrap replicates of
  `didgpu_fect(method = "fe")` on 4,000 units took 28 s and now take 7 s
  (fect: 12 s).
- Found by a check of memory and time on large panels: every estimator
  stays under 1 GB on 640,000 rows (64,000 units, 10 periods), and memory
  and time grow linearly.

## `didgpu_honest_did()` gives the bounds of HonestDiD's `honest_did()`

- With `method = "RM"` a `didgpu_cs()` fit now gets the bounds of
  `honest_did()` from HonestDiD's README, the function its authors give for
  a 'did' event study: it inverts the test on 100 grid points. didgpu used
  `createSensitivityResults_relativeMagnitudes()`'s default of 1000, so the
  bounds differed by up to 0.02 on a simulated panel. Smoothness bounds
  (`"M"`) were already the same. A `didgpu()` fit keeps HonestDiD's own
  defaults, as 'DIDmultiplegtDYN' gives only the estimates and their
  covariance.
- A single pre-treatment event time (besides the reference period) is now
  enough, as in HonestDiD. didgpu asked for two.
- Further arguments go on to HonestDiD (`...`), as in `honest_did()`: for
  example `monotonicityDirection`, `biasDirection` or `gridPoints`.
- The estimates and covariance handed to HonestDiD were compared with did's
  event study (did 2.5.1.906) on 4,000 random panels: unbalanced ones,
  with time-varying or missing covariates, always-treated units, no
  never-treated units, text ids and calendar gaps. On the 3,116 that both
  estimate they agree to 1e-12, and so do the bounds (272 checked). Where
  did stops, so does didgpu, and both refuse event times that are not
  consecutive (577). Not followed: on a two-period panel with a calendar
  step of 2, did labels the reference period -2, and `honest_did()` then
  takes that zero for a pre-treatment estimate; didgpu stops (16 panels).

## `didgpu_cs()` follows 'DRDID' 1.4: DR standard errors on unbalanced panels

- With `est_method = "DR"`, covariates and `allow_unbalanced_panel = TRUE`
  (did's repeated-cross-section estimator, `DRDID::drdid_rc()`), the
  standard errors are now those of did with 'DRDID' 1.4.0 or later. That
  release corrected the sign with which the pre-period outcome regressions
  enter the influence function (to that of Sant'Anna and Zhao 2020,
  Appendix B); didgpu had the old sign. On 6,120 random panels with DR the
  SEs of 1,031 differed from did 2.5.1 with 'DRDID' 1.4.1 by up to 2.4;
  on 4,085 new DR panels they now agree to 1e-10 (one cell, with an SE of
  2,480, to 2e-9 of its size). Point estimates do not change, nor do OR, IPW,
  DR without covariates and balanced panels. With 'DRDID' 1.3.0 or older
  installed, did reports the old standard errors in this case.

## `didgpu_cs()` with covariates that change over time

- With `covariates`, each ATT(g,t) conditioned on the unit's covariates in
  the **first** period of the panel. did conditions on those of the earlier
  of the two periods the cell compares: the base period, or for an early
  pre-treatment cell under `base_period = "universal"` the cell's own
  period. When the covariates do not change over time the two are the same,
  which is why the random audits, whose covariates were constant within a
  unit, never showed it. With time-varying covariates the estimates
  differed: on the castle-doctrine data (`l_homicide`, `l_pop`, DR,
  not-yet-treated controls) ATT(g,t) by up to 0.0097 and the aggregated
  ATT by up to 0.002; they now agree with did to 4e-14. This applies to
  balanced panels; with `allow_unbalanced_panel = TRUE` each row already
  used its own covariates, as did does.
- **The overlap check near separation.** With IPW or DR and covariates, did
  sets a cell to `NA` ("overlap condition violated") when a preliminary
  logit predicts a unit treated with probability 0.999 or more. didgpu ran
  that logit with `glm.fit()`, did with `fastglm::fastglmPure()`; near
  separation (a cohort of one or two units) the two stop at different
  iterates, and didgpu estimated cells did leaves `NA`. didgpu now uses
  fastglm when it is installed (it comes with did; added to Suggests), and
  passes on its warnings as did does.
- **The parallel-trends pre-test** (`$placebo$wald_stat`, `$joint_pval`):
  the p-value is now rounded to 5 decimals, as did's `Wpval` is; with a
  numerically singular covariance of the pre-treatment cells (rcond at most
  machine epsilon) there is no statistic, as in did, where didgpu inverted
  it anyway; and did's warnings when the test cannot be computed are given.
  On 7,462 random panels against did 2.5.1.906 the statistic now agrees to
  6e-7 relative (it reaches 5e10 on near-singular panels) and the p-value
  exactly, except one panel where did keeps a cell whose SE is rounding
  noise (3e-17) that didgpu computes as 0.
- A random audit with time-varying covariates (one or two, every method,
  both control groups and base periods, unbalanced panels and missing
  values; 13,606 panels against did 2.5.1.906 with fastglm 0.1.5) found
  both: after the fixes the NA cells agree on every panel and the estimates
  to 2.5e-6 relative at most, on near-singular DR fits whose estimates run
  to the thousands.

## `didgpu_cs()` and `didgpu_cs_aggregate()` follow did's development version

did 2.5.1.906 on GitHub, not yet on CRAN, fixes several things in did
2.5.1 that didgpu now follows.

- **The windows of `didgpu_cs_aggregate()`.** `min_e` and `max_e` bound the
  event time e = t - g, in the panel's time units, in the group and overall
  aggregations as in the event study; did 2.5.1 ignored `min_e` there and
  counted `max_e` in periods, which differs on irregularly spaced periods.
  `balance_e` keeps only the cohorts with an estimate at every event time
  from 0 to `balance_e`; did 2.5.1 kept every cohort observed long enough,
  even with an estimate missing. When the window leaves nothing to
  aggregate, didgpu stops with did's messages.
- **Small standard errors.** did 2.5.1 reported every SE below
  sqrt(eps) * 10 (about 1.5e-7) as `NA`, so whether a cell or an aggregate
  had a standard error depended on the units of the outcome. Only an SE of
  zero, or one that is not finite, is now `NA`, for the ATT(g,t) cells and
  every aggregation.
- **A cohort that balancing empties.** When a panel is made balanced and a
  cohort loses all its units, did 2.5.1 stops with an internal error; did
  2.5.1.906 drops the cohort with a warning. didgpu already estimated the
  other cohorts and now gives did's warning too.
- **No never-treated units left after balancing.** did 2.5.1.906 checks
  again after balancing: if no never-treated unit is left (or the last
  cohort, which stood in for them, lost its units), the last remaining
  cohort becomes the comparison group and the periods from its treatment on
  are dropped, with a warning. didgpu checked only before balancing and kept
  that cohort as treated; it now does as did. Without any treated cohort
  left it stops with did's "No valid groups" messages, and the warnings
  about the never-treated group and about small groups have did's wording
  (small groups in the order of the data, as did lists them).
- Checked against did 2.5.1.906 with 'DRDID' 1.4.1: ATT(g,t) and its SE on
  9,937 random panels agree to 2e-9. Of 11,147 random aggregations with
  random windows, 767 differed (by up to 2.3 in the estimate); they now agree
  to 1e-11, and the 93 others stop in both packages. A second run (10,986
  aggregations on new panels) found the balancing case above on one panel. With did 2.5.1
  installed, did gives the older results in these cases.
- When no cell after treatment can be estimated, `"event"`, `"overall"` and
  `"calendar"` now stop with did's messages, as `"group"` already did;
  they returned `NA` (with only the pre-treatment rows for `"event"`).
  `didgpu_loo()` still reports `NA` for a cohort whose removal leaves none.

## `didgpu_freyaldenhoven()`: FHS standard errors and options of 'eventstudyr'

- **FHS standard errors** were 1.4% to 1.5% larger than those of
  `eventstudyr::EventStudy(estimator = "FHS")` on its example data: after
  the Stata-type clustered IV covariance, eventstudyr multiplies it by
  (N - n - K + 1) / (N - K), with n clusters and K the time effects plus
  the regressors. didgpu now does the same. Point estimates and OLS were
  already equal.
- **`anticipation_effects_normalization`** is a new argument, as in
  eventstudyr: with anticipation leads (`pre > 0`), `normalize = -1` now
  normalizes the coefficient at `-(pre + 1)`, with eventstudyr's warning;
  `FALSE` keeps -1.
- When it picks the instrument itself, it says so as eventstudyr does,
  and it stops with eventstudyr's messages when there is none.
- **Collinear designs.** didgpu stopped ("rank-deficient") where eventstudyr
  returns estimates: estimatr, which it calls, drops collinear columns from
  left to right and reports them `NA`. didgpu now does the same, with the
  rule of estimatr 2.1.0 (unit-norm columns, residual norm below 1e-7), in
  OLS and in both stages of FHS. This was about 6% of random designs.
- **With `post = overidpost = 0`** the end-point term is the policy itself;
  it is now named `z_lead0` and listed with the leads, as in eventstudyr
  (it was `z_lag0`, last). With every window 0, the static model on the
  policy alone is fitted, as in eventstudyr.
- **`kernel`** is a new argument, as in eventstudyr (`"estimatr"`, its
  current default, or `"fixest"`, which it says will become the default).
  The estimates are the same; with `"fixest"` the FHS standard errors are
  eventstudyr's fixest ones, about 1.5% smaller, since its fixest fit does
  not count the unit fixed effects in the small-sample correction (it does
  for OLS, where the two kernels agree).
- **eventstudyr's checks** of the arguments and the panel, with its
  messages: whole-number windows, the range of `normalize`, a window longer
  than the data, duplicate unit-period rows (errors), and unbalanced panels,
  gaps in time and column names it reserves (warnings).
- On 56,138 random panels with random designs (absorbing and on-off,
  missing rows and values, gaps in time, one cohort), against eventstudyr
  1.2.1 with estimatr 2.1.0: every design that differed or stopped in only
  one package agrees after these changes (relative differences at most 5e-7,
  on weakly instrumented FHS fits with SEs in the thousands), except those
  hit by the `1:0` slip below.
- Checked on eventstudyr 1.2.1's example data (with estimatr 2.1.0), every outcome, 216 designs
  (`pre`, `post`, `overidpre`, `overidpost`, `normalize`, OLS and FHS): 198
  agree to 2e-13 in estimates and SEs and 17 stop in both. The other one is
  a slip in eventstudyr (with no leads and `post + overidpost = 1` it builds
  `1:0` lags and adds a duplicate lead and an extra lag); didgpu fits the
  documented model there, and when eventstudyr picks the instrument itself
  it looks only for a policy named `z`, which didgpu does not copy.

## `didgpu_fect()` gives fect's numbers on the GPU too

- With a GPU, `backend = "auto"` (the default) ran methods `"fe"` and `"mc"`
  on panels of 2,000 units or more (and 200,000 unit-periods) through GPU
  kernels that iterate differently from fect: their estimates were 2e-7 to
  1e-6 away from fect's, which the CPU fit matches to 1e-13, and they were
  no faster (0.4 to 7 s against 0.4 to 0.6 s on 2,500 to 4,000 units and 60
  to 100 periods). Every method now runs fect's own fit on the CPU, whatever
  the backend, as `"ife"` already did. The GPU claim for matrix completion
  is removed from the README.
- Checked on 1,838 random panels (`didgpu()`, `didgpu_cs()` and
  `didgpu_fect()`, up to 2,500 units): the `"cuda"`, `"cpu"` and `"r"`
  backends agree to 4e-15, and stop with the same messages.

## `didgpu_did_static()` takes a treatment with more than two values

- It stopped unless the treatment was 0/1. It now estimates DID_M for any
  numeric treatment as 'DIDmultiplegt' does (`mode = "old"`): in each
  period, units whose treatment goes up from a level, or down, are
  compared with the units that stay at that level, and the estimate is the
  sum of these differences over the sum of the treatment changes. With a
  0/1 treatment nothing changes.
- With several rows per unit and period (individuals within a group), it
  took the change between consecutive rows, within a period too. Each
  (unit, period) is now one cell, with the mean outcome and treatment of
  its rows and their number (or total weight) as its weight, as in
  'DIDmultiplegt'. On a random panel of 30 groups the estimate went from
  0.435 (53 switchers) to 0.450 (130), the value of 'DIDmultiplegt'.
- 'DIDmultiplegt' 2.1.0 (on CRAN) returns `NaN` from this mode, on its own
  `wagepan_mgt` example too: it imports `lag()` from 'stats' instead of
  'dplyr', so every first difference it takes is 0. With 'dplyr''s `lag()`
  in its place it gives didgpu's estimates and switcher counts exactly, on
  binary and multi-valued treatments; the package's test compares them
  that way.

## `didgpu_cs_aggregate()` has the options and the summary of `did::aggte()`

- **`min_e`, `max_e` and `balance_e`** are new arguments and work as in
  `aggte()` of did's development version (see the next section). The
  calendar aggregation ignores all three, and the group and overall
  aggregations ignore `balance_e`, with did's warnings.
- **The overall summary** that `aggte()` gives with the event-study, group and
  calendar aggregations (`overall.att`, `overall.se`) is now the `"overall"`
  attribute of `fit$aggregation`. `print()` shows it, and `didgpu_tidy()`
  gives it as a row of kind `"overall"`.
- **`didgpu_tidy()`** named the group and calendar rows `group_1`, `group_2`,
  and so on; they now carry the cohort or the period, e.g. `group_2004`.
- Checked against did 2.5.1 on 72 fits (control group, base period, OR, IPW
  and DR, covariates, unbalanced panels, spaced periods), with every
  aggregation and window: the same levels, estimates and SEs.

## Wrong results from `didgpu_fect()` without never-treated units

- **A period in which no unit is untreated got a period effect of zero**
  instead of being left out, as 'fect' does. If every unit is treated in the
  end, the last periods are like that, and the ATT was far off: 2.3 for a true
  effect of 1 in a simulated panel. It now agrees with 'fect', with a warning
  that names the periods.
- **`didgpu_fect_placebo()`** kept units with no untreated period outside the
  ones under test, and their whole level became a placebo effect: about 4 where
  the truth was 0. Such units are now left out, and the numbers are those of
  `fect(placeboTest = TRUE)`. It has a `min_T0` argument.
- **Rows with a missing outcome** counted as untreated periods for `min_T0`, so
  other units were kept than in 'fect'.
- With a treatment that switches on and off, `Effect_k` now covers every treated
  spell, as in 'fect', not only the first.
- A missing treatment was taken as untreated. A treatment that is missing or not
  0/1 is now an error, and so is a panel with no treated unit left.
- A warning if the untreated observations do not link all units and periods, so
  that effects are not identified; 'fect' gives an arbitrary number there.
- `didgpu_loo()` refits with the `min_T0`, `tol` and `max_iter` of the fit.

Please rerun `didgpu_fect()` if every unit is treated in the end or outcomes are
missing, and any `didgpu_fect_placebo()`.

## `didgpu_loo()` left out most options of the fit

- Each leave-one-out fit used only some options of the full fit. For a
  `didgpu()` fit it dropped, among others, `normalized`, `same_switchers`,
  `trends_lin`, `trends_nonparam` and `continuous`, so the estimates without
  each unit answered another question than the full-sample estimate they are
  compared with. For a `didgpu_cs()` fit it dropped `base_period`,
  `allow_unbalanced_panel` and `first_treat`. Every option of the fit is now
  used, and each estimate is that of 'DIDmultiplegtDYN' on the same subset.
- With `by = "cohort"`, the cohort of a unit in a `didgpu()` fit is the first
  period its treatment differs from its first one. It was the first period with
  a treatment of 1, so with other treatment values there were no cohorts, and a
  unit treated from the start was a cohort of its own.
- A unit whose `by` value is missing is kept; it gave rows of missing values.

Please rerun `didgpu_loo()`.

## `didgpu_resume()` and `didgpu_bootstrap_more()` with less common options

- They rebuilt the call from a fixed list of options. With `trends_lin`,
  `same_switchers_pl`, `less_conservative_se`, `more_granular_demeaning` or
  `drop_if_d_miss_before_first_switch` they stopped with a "config mismatch";
  `predict_het`, `effects_equal` and `normalized_weights` were dropped from
  the result. Every option of the run is now used, and the result is that of
  one run with the larger number of replications.
- `didgpu(..., resume = TRUE)` now stops if `controls`, `cluster`, `weight`,
  `trends_nonparam` or `continuous` differ from those of the checkpoint. Before,
  it went on and mixed replications of two different models.

## `didgpu_cs()` without a bootstrap: the SE of each ATT(g,t), and the pre-test

- The `se` column of `att_gt` was `NA` unless `bootstrap_reps > 0`, where
  `did::att_gt()` reports the analytic SE of each cell. It is now that SE,
  with `ci_low` and `ci_high`, equal to `did`'s (and `NA` where `did` has `NA`).
- `fit$placebo` was built assuming the cells independent. Its `joint_pval`
  is now `did::att_gt()`'s Wald pre-test (`Wpval`, with the statistic in
  `wald_stat`), and `per_event` the pre-treatment rows of
  `did::aggte(type = "dynamic")`, with their analytic SEs.

## Confidence levels in `confint()` and `didgpu_tidy()`

- `confint()` on a `didgpu()` fit ignored `level` (with a warning advising a
  wrong `ci_level`), and `didgpu_tidy()` ignored `conf.level`. Both now give
  the intervals at that level, estimate plus or minus a normal quantile times
  the SE, as a fit at that level would.
- `didgpu_tidy()` on a `didgpu_cs()` fit gave no intervals for the aggregate
  rows; it now gives those of the fit.

## `didgpu_test_sharp_null()` is a new implementation

- The old one never rejected full mediation, not even with a large direct
  effect, and ignored `cluster` and `reg_formula`. **Please do not rely on its
  results.** The new one gives the numbers of `test_sharp_null(method = "CS")` in
  the authors' package 'TestMechs', for two or more levels of the mediator and
  with clustered data.
- `method = "ARP"` and `"FSST"`, `reg_formula`, `B`, `seed` and `backend` are gone;
  for these methods and for covariates use 'TestMechs'. `num_Ybins` is `NULL` by
  default, as there.
- It computes the cell probabilities and their variance in the order of
  operations of 'TestMechs', so that on the same machine its statistic is
  the same to the last bit. The solvers behind the test are sensitive to those bits: on a problem
  that differs from that of 'TestMechs' by rounding alone, GLPK (which gives
  the degrees of freedom with three or more levels of the mediator) can
  cycle for ever, and quadprog (with two levels) find "no solution".
- Where 'TestMechs' itself never returns, because GLPK cycles on a
  degenerate linear program, didgpu solves that program again with GLPK's
  presolver and returns. This happened on 14 of 33,000 random data sets;
  on one, 'TestMechs' had not returned after 10 minutes.
- With no degrees of freedom and a positive statistic, the test rejects,
  as in 'TestMechs': the critical value is then 0. With three or more
  levels the p-value is `1 - pchisq()`, as there, so that below about 1e-16
  it is 0.
- Not followed: 'TestMechs' takes the levels of the mediator to be
  0, 1, ..., K - 1 (with two levels, 0 and 1), although its help says it uses
  the standard ordering. With other values, such as 1 and 2 or 0, 2 and 7, it
  tests something else, without a warning: often its statistic is 0. didgpu
  orders the levels by value, whatever they are, and gives the numbers of
  'TestMechs' for the mediator recoded 0, 1, ..., K - 1.
- Not followed either, with two levels and one binding inequality (the
  refinement of Cox and Shi): 'TestMechs' means to take the smallest ratio
  over the inequalities with a positive denominator, but its indexing takes
  all of them, so that its critical value can fall below that of the test.
  And where a cell is empty with and without treatment it divides two
  rounding errors, which can give an infinite critical value and p-value.
  didgpu keeps to positive denominators and skips the refinement there.
- Where 'TestMechs' stops with "'a' is 0-diml" (with three or more levels,
  when the variance has a single positive eigenvalue, `diag()` of one number
  makes an empty matrix), didgpu returns the numbers that 'TestMechs' gives
  with that slip repaired. This happens with very few clusters, and the
  statistic can then be huge (1e20).
- Checked on 33,000 random data sets: two to five levels of the mediator,
  unequal arms, clusters, defiers, outcomes discrete, binned and continuous,
  several `alpha`. The statistic is the same as that of 'TestMechs' (for
  the mediator coded 0, 1, ..., K - 1) to the last bit in every one, and so
  are the decision, critical value, degrees of freedom and p-value, but for
  the 3 cases of the refinement above. Both stop with quadprog's "no
  solution" on the same 158.

## `didgpu_bacon()` with always-treated units

- It dropped units treated from the first period on, so that the reported TWFE
  estimate was that of a smaller sample and the weight on already-treated
  controls was too low. They are now the controls of the "Later vs Always
  Treated" comparisons, as in 'bacondecomp', and count in `forbidden_weight`.

## `didgpu_cs()` without never-treated units

- The last treated cohort now only serves as a comparison group, and the periods
  from its treatment on are left out, as in 'did'. Before, `control_group =
  "never"` stopped, and `"notyet"` gave that cohort pre-treatment effects of its
  own, which changed the averages before treatment. With missing rows, others
  could change too, because other units were dropped to balance the panel.
- `didgpu_cs_continuous()` warns that it uses only the first treated period if
  there are more; 'contdid' averages over all of them.

## Small differences between `didgpu()` and 'DIDmultiplegtDYN'

- With a missing treatment just before a unit's switch, the unit could be left
  out as a comparison when the last periods have no untreated unit. One random
  panel differed from 'DIDmultiplegtDYN' by 0.11. They now agree.
- With `cluster`, a switcher whose only control is in its own cluster dropped out
  of the standard errors. In 'DIDmultiplegtDYN' it counts.
- With `continuous`, the standard errors were slightly off if a switcher's row at
  its switch date was missing or dropped.
- `predict_het` left out of the placebo regressions the units that switch when no
  untreated unit is left.
- With `trends_lin` and treatments that go both up and down, placebos could
  include a direction that 'DIDmultiplegtDYN' leaves out, and `N` counted a
  comparison twice if it served both directions.
- With `trends_lin`, a unit without any usable row had a small share in the
  standard errors if there were `controls`, and stopped the command if there was
  a `cluster`.
- Units without any outcome (or any treatment) are left out before the units are
  counted, as in 'DIDmultiplegtDYN'. With `controls` they made the standard
  errors slightly off: by up to 2e-6 on its own `favara_imbs` data.
- `date_first_switch` filed a switch in a period that is dropped under that
  period; 'DIDmultiplegtDYN' lists it without a date (`NA`).
- The `Switchers` column left out switchers whose weight is 0 or missing;
  'DIDmultiplegtDYN' counts them. Estimates and standard errors are unchanged.
- The `N` of a placebo counted the comparisons of switchers whose treatment goes
  up, but not of those whose treatment goes down (with `switchers = "out"` it
  was 0). It now counts both, as 'DIDmultiplegtDYN' does since its authors' fix
  of 18 December 2026, on CRAN as 2.4.2; 2.4.1 has the old count.
  Estimates and standard errors are unchanged.
- `coef$vcov`, the covariance of the estimates (used by `didgpu_honest_did()`),
  agrees with that fixed version too. In 'DIDmultiplegtDYN' 2.4.1 the
  entries off the diagonal are wrong, so its matrix differs from didgpu's.
- With `controls`, a switcher whose `trends_nonparam` value is missing on the
  row of its switch was left out of the standard errors; 'DIDmultiplegtDYN'
  keeps it there (and, with `cluster`, in a cluster of its own). The standard
  errors were off by about 2e-5 relative on a random panel.
- `effects_equal` reports `p_equality_effects = NA` when there is a single
  effect, or the range given starts at or after the last effect, as in that
  fixed version; 2.4.1 stops with an error there.
- When no effect can be estimated (every `Effect_k` is `NA`), `Av_tot_eff` is
  `NA` as well. 'DIDmultiplegtDYN', 2.4.1 and 2.4.2 alike, reports
  an estimate of 0 with a standard error of 0 there, which is not an estimate.
  In a bootstrap, a replicate where this happens enters its SE of
  `Av_tot_eff` as a 0; didgpu leaves it out, as it does for the effects. On
  a random panel with 4 replicates, one of them empty, the SE was 1.137 in
  'DIDmultiplegtDYN' and 0.412 in didgpu, the effects' SEs being equal.
- With a treatment that takes decimal values a computer does not store
  exactly (0.1, 0.7, ...), on a panel with missing periods, 'DIDmultiplegtDYN'
  (2.4.1 and 2.4.2) can count fewer switchers than didgpu. After filling the
  gaps it recomputes each unit's status quo as an average over the unit's
  rows. That average is off by a rounding error that depends on the number of
  rows, so units with a missing period no longer match the rest of their
  status-quo cohort and lose their controls. didgpu compares the status quo as
  read from the data. On a random panel this changed the switchers from 21 to
  17 and an effect by 0.09. Multiplying such a treatment by 10 (0.7 becomes 7)
  removes the rounding: 'DIDmultiplegtDYN' then gives didgpu's switchers and
  effects.
- With a bootstrap, a resample that reaches fewer effects or placebos than
  the full sample was left out of every standard error, and an estimate
  found in fewer than min(30, reps / 2) resamples had no standard error.
  'DIDmultiplegtDYN' uses each resample for the estimates it has, and needs
  two. didgpu now does the same; on a random panel with 3 replications an
  SE went from 1.34 to 1.16, the value of 'DIDmultiplegtDYN'. A resample in
  which no effect can be estimated is still left out, with a warning;
  'DIDmultiplegtDYN' stops with an error when a resample has no switcher.
- `Av_tot_eff` with a treatment that goes up and down, when the treatment
  changes of one direction's switchers sum to 0 over the event-times.
  'DIDmultiplegtDYN' then gives that direction no weight, and the average
  total effect is the other direction's; didgpu still counted both. On a
  random panel didgpu reported 0.472; it now reports -0.194 with SE 1.034,
  the other direction's estimate and standard error as 'DIDmultiplegtDYN'
  computes them. 'DIDmultiplegtDYN' itself shows 0 with a standard error
  of 0 there: the direction it leaves out is NaN, 0 times NaN makes its
  sum NaN, and it reports a NaN sum as 0. Its bootstrap SE of `Av_tot_eff`
  counts such replicates as 0 too (0.0977 where didgpu gives 0.110).
- With `controls`, a status-quo level with more than one switch date but
  no comparison row for the control regression is taken out of the panel
  by 'DIDmultiplegtDYN' before it counts the switchers. When no other
  switcher is left (with `switchers = "out"`, say) it stops with "No
  treatment effect can be estimated"; didgpu returned a table of `NA`
  effects. It now stops with the same message, and the number of effects
  it can estimate is counted without those groups.
- didgpu gives results on some panels where 'DIDmultiplegtDYN' (2.4.1 and
  2.4.2) stops with an error from its own code:
  - With `controls`, when a level of the status quo is not adjusted for the
    controls (a single switch date, or no comparison row): "object
    'coefs_sq_<level>_XX' not found", or, once that is fixed, a missing
    column `E_y_hat_gt_int_<level>_XX`. didgpu leaves that level unadjusted, which is
    what 'DIDmultiplegtDYN' does further on. Patched to get past the first
    error, it gave didgpu's estimates on a random panel, with standard
    errors within 1e-4.
  - With `normalized` and an effect (or a placebo) that has no switcher:
    "object 'delta_D_<effect>_global_XX' not found" (or
    'delta_D_pl_<placebo>_global_XX'). Patched to treat that effect
    as `NA`, it gave didgpu's estimates, standard errors, covariances and
    p-values.
  - With `predict_het`, when a heterogeneity regression has as many
    coefficients as units: "residual df = 0". didgpu reports the
    coefficients, with standard error `NaN` and p-value `NA`.
  - With `predict_het`, when none of the switch date, the status quo and
    the direction of switching varies among the units of an effect, its
    regression formula ends in "+" ("unexpected end of input").
  - With `trends_lin` (seen on a random panel that also had `controls` and
    `continuous`): a missing column `distance_to_switch_3_XX`.

## Missing outcomes in `didgpu_twfe()`, `didgpu_did_static()` and `didgpu_did_continuous()`

- `didgpu_twfe()` ignored the treatment in rows without an outcome, so that leads
  and lags pointing to them became 0. Rows without a cluster are now left out, as
  in 'fixest'.
- `didgpu_did_static()` compared the periods on both sides of a missing outcome.
  Like 'DIDmultiplegt', it now does that only when the row itself is absent. Rows
  with a missing weight are left out; they used to stop it.
- `didgpu_did_continuous()` took the change of a unit without its first or last
  period over the shorter time, which mixed up the common trend. Such units are
  now left out, with a message.

## `didgpu_fect()` checkpoints and workers

- Resuming from a `checkpoint_dir` did not check what was in it, so a folder
  written for other data or another `method` gave back the old results. It is
  now an error, and so is a checkpoint from an earlier version.
- `n_workers` was accepted but did nothing. It now runs the bootstrap in
  parallel, with the same results.

## A bootstrap now gives bootstrap standard errors

- `didgpu()` with `bootstrap` or `bootstrap_reps` reported the analytic
  standard errors and confidence intervals all the same. It now reports the
  bootstrap's, as 'DIDmultiplegtDYN' does, and with the same seed the numbers
  are the same. The joint tests stay analytic, as there. This matters most with
  `continuous`, where the analytic standard errors can be too small. For
  analytic standard errors leave `bootstrap_reps` at 0.
- Checkpoints of bootstrap runs from earlier versions cannot be resumed.

## `didgpu_fect(method = "ife")` was not the interactive-fixed-effects fit

- The factors were estimated with the treated cells set to zero, instead of
  filled in with the current prediction. That pulled the factors towards zero
  in the cells being predicted, and the effects were off: by up to 0.03 for a
  true effect of 1 in small simulated panels. The results now agree with
  'fect', and the fit takes fewer iterations. `"fe"` and `"mc"` were right.

Please rerun anything that used `method = "ife"`.

## Found by comparing every estimator with its original on random data

- **`didgpu()` with `trends_lin` or `trends_nonparam` on a panel with missing
  rows** gave estimates that differed from 'DIDmultiplegtDYN' (by up to 0.19
  in small random panels). With `trends_nonparam`, a lag could reach across a
  gap. With `trends_lin` and `controls` together the standard errors were
  slightly off on any panel.
- **`didgpu()` with `continuous`** differed from 'DIDmultiplegtDYN' on panels
  with missing rows, and on any panel together with `trends_lin`.
- **The joint tests of `didgpu()`** were `NA` (or stopped, with
  `effects_equal`) when a single placebo or effect had no standard error.
- **Collinear `controls` in `didgpu()`**: the reference keeps one of them;
  didgpu shared the coefficient among them, which is a different adjustment.
- **`predict_het`** gave a group no weight if its first outcome was missing,
  and did not allow for `trends_lin`.
- **`didgpu_honest_did()`** treated the estimates as uncorrelated. It now uses
  their covariance matrix. For a `didgpu_cs()` fit it also now requires
  `base_period = "universal"` and leaves out the period before treatment, as
  HonestDiD's authors do for 'did'. Intervals change.
- **`didgpu_freyaldenhoven()`** took leads and lags by row, so on a panel with
  gaps it reached across them; they are now by period, as in 'eventstudyr'. A
  row with a missing outcome still counts for the policy's leads and lags.
- **`didgpu_freyaldenhoven()` and `didgpu_twfe()`** could return meaningless
  numbers when the leads and lags were collinear, as in a very short panel.
  They now always stop and say so.
- **`didgpu_cs()`** estimated some cells that `did::att_gt()` refuses to: where
  a covariate predicts treatment almost perfectly, or the covariates of the
  control units are collinear. Those cells are now `NA`, with did's warning.
  It also warns about very small groups, and stops if the never-treated group
  is too small to be the comparison, as did does.

# didgpu 0.2.1

## A column called `G` changed the results

- **`didgpu()` returned wrong estimates and standard errors if the data had a
  column called `G`**, even when the call never mentioned it. The code divided
  by that column instead of by the number of groups. On the `"cpu"` and
  `"cuda"` backends the effects were right, but not the placebos or the
  standard errors. This was so in every earlier version. A few less likely
  names (`N_inc`, `by_cols`, `t_min`, `direction`, `cohort_cols`) also changed
  results, and others (such as `k`, `tot`, `dy`, `cnt`, `flag`) gave an error.
- **`didgpu_cs_continuous()` and `didgpu_did_continuous()`** returned wrong
  numbers when a column they used was called `g`, `dy`, `base_period`, `dY`
  or `dD`, depending on its role. So did `predict_het` for a covariate called
  `y_` or `d_`.
- **`didgpu_freyaldenhoven()`** had the same problem with a column called `k`,
  and **`didgpu_cs()`** stopped with an error on an unused column called `d`.
- The estimation code now gets only the columns the call uses, under names
  nothing else has. New tests check this for every name known to have failed.

Please rerun anything that used data with such a column.

# didgpu 0.2.0

## `didgpu_cs_continuous()` gave wrong curves and standard errors

- **`ATT(d)` and `ACRT(d)` were wrong** unless `dvals` spanned exactly the
  range of the positive doses, which the default does not. The curve was
  evaluated with a different spline basis from the one it was fitted with.
  The overall ATT and ACRT were not affected. This was copied from 'contdid',
  which fixed it in 0.1.3; results now follow that version.
- **Standard errors of `ATT(d)` and `ACRT(d)` were about half** what they
  should be, because the bootstrap weights varied too little. They now agree
  with the analytical standard errors.

Please rerun anything that used this function.

## Licence and authors

- **didgpu is now licensed under GPL-3**, not MIT. Its Callaway-Sant'Anna
  estimators are adapted from `DRDID`, which is GPL-3, so MIT was not a
  licence we could offer. Code adapted from `DIDmultiplegtDYN` (MIT) is
  credited too: see `inst/COPYRIGHTS`.
- George Agbesi joins as an author.
- didgpu is no longer described as a "clean-room" reimplementation. It was
  written against the reference packages' source.

## `by_path` lost some controls

- Groups that never switch, and whose treatment data ends before the last
  period, were left out of every path's controls, which moved estimates on
  unbalanced panels (by up to 0.027 on a test panel). The error came from
  `DIDmultiplegtDYN`, which fixed it in 2.4.1; didgpu matches 2.4.1. Panels
  where every group is observed to the end are unaffected.

## Other changes for CRAN

- `didgpu_lb_frac_affected()` is no longer exported. It was never
  implemented and always stopped with an error.
- The help pages of `didgpu_fect()` and `didgpu_test_sharp_null()` said
  these were not implemented. They are, and now have examples that run. The
  latter also cites the right paper, "Testing Mechanisms".
- Bootstrap progress dots are messages, so `suppressMessages()` silences
  them.
- Printing a `didgpu_fect()` result no longer shows an "Average number of
  time periods ... NA" line, which only applies to `didgpu()`.

## Build

- **`DIDGPU_NO_CUDA=1` forces a CPU-only build** even on a machine with
  the CUDA toolkit installed. Honoured by `src/Makevars`,
  `src/Makevars.win`, `configure` and `configure.win`.

  Without it there was no way to reproduce the configuration CRAN
  actually builds (their machines have no CUDA) on a developer box that
  does. `R CMD check --as-cran` now reports:

      CUDA build      Status: 1 NOTE   (checking compiled code)
      CPU-only build  Status: OK

  The NOTE names only `cudart64_13.dll` and `didgpu_cuda.dll` --
  NVIDIA's runtime and the package's CUDA helper. Neither is an R
  extension, so neither calls `R_registerRoutines`, and neither exists
  in a CPU-only build. That the NOTE is CUDA-only is now demonstrable
  rather than asserted.

## `didgpu()` behaves as `DIDmultiplegtDYN` does, not only computes what it computes

Everything a user sees from a fit now matches `did_multiplegt_dyn()`
(2.4.0; its estimator is unchanged since 2.3.3):

- **It stops when nothing is estimable**, with the reference's error
  ("No treatment effect can be estimated. This is because Design
  Restriction 1 ..."), where didgpu used to return an empty result with
  no message. **Behavior change:** a script that relied on getting the
  empty result back needs a `tryCatch()` there.
- **The same messages**: horizons cut to what the data allow ("The
  number of effects requested is too large ..."), effects and placebos
  that cannot be estimated, joint tests that cannot be computed, the
  bootstrap and `continuous` advice, a `predict_het` covariate that
  varies within groups, and fixest's note on rows dropped from the
  control regressions. A bootstrap prints the reference's header and
  progress line.
- **The same tables.** `print()` and `summary()` reproduce the
  reference's layout line for line, including the "Average number of
  time periods over which a treatment effect is accumulated" line and
  the "Warnings" block. Only the closing acknowledgement of the EU grant
  that funded `DIDmultiplegtDYN` is left out.
- **The same result object**: `results$Effects`, `$ATE`, `$Placebos` with
  the reference's column names (`"LB CI"`, `"UB CI"`) and padded row
  names (`"Effect_1    "`, `"Av_tot_eff  "`); `delta_D_avg_total`,
  `max_pl`, `max_pl_gap` and `vcov_warnings`; no `Placebos` block when
  there are no placebos; a joint test only where the reference reports
  one. `coef()` and `confint()` still return bare names.
- **The event-study graph**: drawn after the fit unless `graph_off =
  TRUE`, and returned in `$plot` (needs ggplot2 and cowplot, which
  `DIDmultiplegtDYN` installs). `ggplot_args` adds layers.
- **`bootstrap = `** is accepted in the reference's forms (`100`,
  `c(100, 42)`, `list(100, 42)`) alongside `bootstrap_reps`.
- **`verbose` now defaults to `FALSE`**, so a fit prints only what the
  reference prints. **Behavior change:** pass `verbose = TRUE` for the
  per-cell timing lines.
- The reference's argument checks and wording for the options the two
  share; a cluster equal to the group is ignored, and rows missing the
  cluster are dropped, as there.

## Every `did_multiplegt_dyn()` option

`didgpu()` now takes all of `DIDmultiplegtDYN`'s arguments, with its
defaults, checks and messages, and gives its numbers for each:

- `less_conservative_se` and `more_granular_demeaning` (switcher cells
  pooled by treatment path in the variance);
- `drop_if_d_miss_before_first_switch`;
- `effects_equal` (`TRUE`, `"all"` or `"lb, ub"`; `p_equality_effects`);
- `predict_het_hc2bm` (clustered HC2 with the Bell-McCaffrey
  adjustment);
- `normalized_weights` (the weights on treatment lags);
- `save_results` (the results matrix as a CSV) and `save_sample` (the
  data tagged control / switcher-in / switcher-out, with the effect each
  switcher cell serves);
- `design` and `date_first_switch` (tables of treatment paths and of
  switching dates, on the console or in an Excel file via openxlsx);
- `by` and `by_path` (one run per level or per treatment path, combined
  plot, combined `save_sample`);
- `reset` and `avg_time_periods`, new in `DIDmultiplegtDYN` 2.4.0, and
  2.4.0's top-level `N_switchers_effect_k` (`avg_time_periods`' routines
  are in `src/avg_cumul.cpp`). Checked against 2.4.0: estimates, SEs,
  messages, printed tables and result fields all match.

Two places where `didgpu` deliberately does not copy the reference:

- Under `trends_lin`, the reference runs its estimation once per effect
  (and per placebo), and each run overwrites the switcher counts of the
  earlier ones. Its (unweighted) `Switchers` column then repeats the
  last placebo's count in every placebo row, and the last effect's count
  in the rows of effects 2 and up (with 3 effects of 39, 17 and 7
  switchers it shows 39, 7, 7; with a 4th effect that has none, 39, 0,
  0, 0). Its `Switchers.w` column, equal to `Switchers` without weights,
  and its `N` column have the right counts. didgpu reports those.
- A character `by` variable makes the reference's time-invariance check
  fail ("missing value where TRUE/FALSE needed"); didgpu runs it.

## Fixes to estimates and standard errors found doing this

A note first: `DIDmultiplegtDYN` (2.3.3 and 2.4.0 alike) holds on to
about 4 GB of memory per `did_multiplegt_dyn()` call on a 1,800-row
panel, which `gc()` does not release, so a long loop of calls -- or
`didgpu(backend = "reference")` with a bootstrap -- can exhaust the
machine. didgpu's own backends do not. The tests that bootstrap the
reference backend now use 4 replications.

- **Analytic standard errors with `controls`, `continuous` and
  `trends_lin`.** These were NA unless a bootstrap was run. With
  controls, the influence function now carries the reference's
  correction for the estimated control coefficients (`part2_switch`,
  for effects and placebos); under `trends_lin` the event-time variance
  terms are summed as the estimates are. Both match the reference to
  ~1e-16, as do the joint tests.
- **`trends_lin` placebos were wrong** (by up to 0.28 on test panels):
  the reference forces both `same_switchers` and `same_switchers_pl` on
  each `trends_lin` placebo, and didgpu applied only the first.
- **`continuous` on a long panel crashed** with "object 'diff_y_k_XX'
  not found". It adds one period-by-baseline control per period (331 on
  a 332-week panel); with their differences and residuals the working
  table ran out of data.table's preallocated column slots, and from
  then on `:=` inside a function added columns to a copy the caller
  never saw. didgpu now reserves the slots it needs. A very wide input
  data frame (1,000+ columns) hit the same failure on any backend.
- **A control that never varies was accepted silently.** A control
  constant within every group (its first difference is 0) or moving only
  with the period made didgpu return the no-control estimate; the
  reference's control regression (`fixest::feols`) stops, and didgpu now
  stops with the same error. A degenerate control alongside a varying
  one runs, as in the reference.
- **A CUDA kernel that failed on the device failed the fit.** Out of
  memory on a shared GPU ("CUDA DID kernel failed with code 2") now
  computes that fit on the CPU kernel, which gives the same numbers, and
  says so; the same for `didgpu_fect()`'s CUDA demeaning. Other errors
  still stop the fit.
- **Clustered standard errors dropped a group whose first period was
  missing.** A group's cluster was read from its first row, which for a
  late entrant is a balancing fill-in with no cluster, so the group fell
  out of the clustered variance (0.117 vs the reference's 0.178 on a
  test panel). It is now the group's first non-missing cluster.
- **A missing control dropped too little.** The reference removes every
  row with a missing control before anything else; didgpu kept the row's
  outcome, which moved estimates (0.328 vs 0.373 on a test panel).
- **The `N` column double-counted** a control observation that serves
  both switching directions (same period, same baseline, groups moving
  up and down): 500 vs the reference's 289 on a test panel. It is now
  counted once, on every backend.
- **`backend = "cuda"` reported the switcher count as `N`.**
- **The ATE row** now carries the reference's `N`, `Switchers`, `N.w`
  and `Switchers.w`; they were NA or missing.
- **Joint tests on a singular covariance** are NA, with the reference's
  caveat, instead of a generalised-inverse p-value; a near-singular one
  carries the reference's caveat.
- **Horizons** are clamped exactly as the reference clamps them, so a
  horizon nobody reaches is reported as an NA row with its message
  rather than silently dropped.
- **`predict_het`** now also runs the placebo heterogeneity regressions,
  orders its rows as the reference does, drops a covariate that varies
  within groups (with the reference's message), and stops on an
  out-of-range horizon instead of warning.
- `coef$vcov` intentionally differs from the reference's. That matrix
  (`did_multiplegt_main.R:2259-2296`, unchanged in 2.4.0) builds its
  off-diagonal terms from `ifelse(is.null(col), NA, col)`, which keeps
  only each influence column's first element: its covariances change
  when the groups are relabelled, and it is not positive semi-definite.
  didgpu's is the covariance the reference's own joint tests use.

## New arguments (Callaway-Sant'Anna)

- **`didgpu_cs(base_period = c("varying", "universal"))`**, defaulting to
  `"varying"` as `did::att_gt` does. didgpu previously always used the
  universal base period, so under defaults every pre-treatment cell of the
  event study differed from `did`. Post-treatment cells and the overall
  ATT are the same under both. **Behavior change:** to keep the previous
  output, pass `base_period = "universal"`.
- **`didgpu_cs(allow_unbalanced_panel = FALSE)`**, as in `did`. On an
  unbalanced panel didgpu used, cell by cell, whatever units happened to
  be observed in both periods -- which matched neither of `did`'s modes
  (on a real non-trade sales-growth panel, -0.060 against `did`'s
  -0.096). Now `FALSE` (the default) balances the panel first, dropping
  units not observed in every period, and `TRUE` uses the
  repeated-cross-section estimators of Sant'Anna and Zhao (2020): a port
  of `DRDID::reg_did_rc`, `std_ipw_did_rc` and `drdid_rc`, matching them
  to 2e-15 in the ATT and 3e-14 in the influence function. **Behavior
  change** on unbalanced panels.
- **`didgpu_cs(first_treat = NULL)`**: the column holding each unit's
  first-treatment period, `did`'s `gname`. Cohorts were always inferred
  from the treatment column, which puts a unit whose adoption-period row
  is missing into a later cohort; with `allow_unbalanced_panel = TRUE`
  that is common, and didgpu now warns when it happens without
  `first_treat`.

Against `did` 2.5.1, `didgpu_cs()` now matches every ATT(g,t), the
overall, event-study, group and calendar aggregates and all their SEs to
<= 6e-16, for OR / IPW / DR, both base periods, both control groups, and
balanced, balanced-by-dropping and repeated-cross-section panels. Also
fixed along the way: with `control_group = "notyet"` and a universal base
period, controls are now chosen at the later of the two periods compared,
as in `did`; and an aggregated SE that is numerically zero (the universal
base period's own event time) is reported as `NA`, as `aggte` does.

`did` 2.3.0 has two bugs, both fixed in 2.5.0, that make it disagree with
this: an integer `gname` silently removes the never-treated group
(bcallaway11/did#264), and under `allow_unbalanced_panel = TRUE` its
influence functions land on the wrong units, so every SE that combines
cells changes when the units are merely renumbered (overall SE 0.071487
vs 0.072007 on one test panel; `did` 2.5.1 and didgpu both give 0.071407
either way). `test-cs-unbalanced.R` compares those combined SEs only
against `did` >= 2.5.0.

## Bug fixes

- **dCDH disagreed with `DIDmultiplegtDYN` on panels with gaps or repeated
  firm-years.** Every balanced-panel parity test passed, but on the annual
  tax panels of a real application -- which drop loss-making years, leaving
  holes in 40-50% of firms' histories -- the estimates moved, most under
  `only_never_switchers = TRUE`:

      tric_tax   Effect_2   didgpu -0.0156   reference -0.0145
      ntr_tax    effects off by up to 5e-4, placebos by up to 7e-4

  `.prep_panel()` was missing four things the reference does before it
  balances the panel (`did_multiplegt_main.R:119-300`), and now does them
  in the reference's order:

  1. **Collapsing un-aggregated data.** A repeated (group, time) becomes
     one cell: weighted-mean outcome and treatment, `N_gt` = the summed
     weight. didgpu kept both rows, double-counting them and -- lags being
     taken by row -- misaligning that group's differences. `ntr_tax` has 9
     such firm-years.
  2. **The missing-treatment rules.** When the last observation before a
     switch is not the period right before it, the switch date is unknown;
     the reference demotes the group to a control truncated at its last
     clean period, which under `only_never_switchers` makes it a
     never-switcher. Missing treatment inside a known span is imputed.
  3. **The sample restrictions, with `G` fixed between them.** Cohorts with
     no variation in switch dates are dropped before the group count is
     fixed; (period, cohort) cells with no control, and switchers whose
     post-switch treatment averages back to baseline, are dropped after it
     and so still count in `G`.
  4. **`T_g` per cohort, not per group** -- the last period in which the
     group's baseline cohort still has a usable control.

  `ntr_tax` and `tric_tax` now agree to ~1e-17 in effects, placebos, the
  ATE and every SE, binary and multivalued, and the `N` and `Switchers`
  columns agree too. The new cohort drop removes whole groups, which left
  holes in the internal group ids; the C++ and CUDA layouts assume ids
  1..G, and briefly returned 0.07 where the R backend returned 0.47 before
  the ids were renumbered. `test-gappy-panels.R` pins all of it, including
  backend agreement.

- **The CUDA SVD used by `didgpu_fect(method = "ife" / "mc")` ignored GPU
  allocation failures.** `fect_svd_softthreshold_dev()` checked none of its
  `cudaMalloc` calls (a TODO said so), and the truncated SVD missed two. If
  an allocation failed -- plausible when several GPU jobs share one card --
  the next kernel wrote through a null pointer and R died with exit 139 and
  no error message. Every allocation is now checked; a failure returns an
  error code, and the R side, which already treated a failed GPU SVD as
  "fall back to the CPU", does exactly that.

  This was found while investigating a segfault (exit 139) in a robustness
  suite run alongside other GPU jobs, but it does NOT explain that crash:
  the crash came during `method = "fe"` steps, which never call this SVD
  code. That crash is still unexplained -- it did not reproduce with the
  same call and data on an idle machine.

- **Callaway-Sant'Anna aggregates were NA whenever a single ATT(g,t) cell
  could not be estimated.** On an unbalanced panel a cohort can have no
  treated unit left in some period; that cell carries `att = NA` with
  weight `n_treated = 0`, and in R `NA * 0` is still `NA`. On the trade
  subsamples of a real application the overall ATT was NA on all twelve.
  Unestimable cells are now dropped before weighting -- exactly what
  `did::aggte(na.rm = TRUE)` does (`did` itself stops on them otherwise) --
  with a message saying how many; event times, calendar periods and
  cohorts left with no cell are dropped from the output, as `did` drops
  them. The CS placebo test excludes them the same way.


- **Standard errors were a bootstrap approximation of the reference's,
  not the reference's.** `DIDmultiplegtDYN` computes SEs analytically
  from the estimator's asymptotic linear representation. didgpu had no
  analytic path at all: with `bootstrap_reps = 0` the `SE` column came
  back entirely `NA`, and above zero it reported the bootstrap SD, which
  is a different estimator:

      didgpu (50 reps)  0.056174  0.051302  0.054590  0.059531  0.047412
      reference         0.055504  0.054278  0.057839  0.052243  0.055922

  `tests/testthat/test-reference-parity.R` had said so in a comment --
  "SEs come from different estimators (bootstrap vs. analytic) and are
  not compared here" -- so the gap was known and simply never closed,
  while `README` claimed a bit-for-bit match on SEs.

  didgpu now computes the reference's own influence functions. Effects,
  placebos and the ATE all match `DIDmultiplegtDYN` to machine precision
  (0 to 2.1e-17), clustered and unclustered, on every backend, and across
  `normalized`, multivalued and non-absorbing treatment, non-zero
  baseline dose, and `switchers = "in"` / `"out"`. The joint nullity
  tests come from the same influence functions via the covariance
  identity and match to 5e-16.

  **`bootstrap_reps` now defaults to `0`.** Nothing in the default output
  needs a resample any more. This was also the package's real performance
  problem: the reference does one pass, while didgpu's old default of 100
  reps meant 101 full fits. On a 400-unit x 104-period panel with
  `only_never_switchers = TRUE`:

      DIDmultiplegtDYN       18.50s
      didgpu backend = r      3.13s    5.9x faster
      didgpu backend = auto   2.56s    7.2x faster

  The same specification previously ran ~5x SLOWER than the reference
  despite didgpu being 10-25x faster per fit. Setting `bootstrap_reps`
  above zero still works and no longer changes the reported `SE`.

  One gap remains, and it is deliberate. With `controls` (or
  `continuous`, which adds polynomial controls of its own) the reference
  subtracts a control-estimation correction from the influence function
  -- `part2_switch` in `did_multiplegt_dyn_core.R:502-535` -- that didgpu
  does not compute. Reporting the uncorrected number would have been
  wrong by about 9e-05, so the analytic path is switched off there and
  the bootstrap remains the SE source; `didgpu()` says so rather than
  returning a silent `NA` column. Point estimates with controls are
  unaffected and still match the reference exactly (1.1e-16).

- **`vcov()`, the joint tests and `didgpu_joint_placebo()` now come from
  one analytic covariance matrix.** When the SEs first became analytic,
  `vcov()` was still the bootstrap covariance, so its diagonal stopped
  matching `SE^2` (0.0039 vs 0.0132) and `didgpu_joint_placebo()`, which
  reads it, stopped reproducing `p_jointplacebo` (0.641 vs 0.678). The
  matrix is now built from the same influence vectors as the SEs -- `SE^2`
  on the diagonal, polarisation off it -- and all three read it.

- **Joint tests under `normalized = TRUE` were wrong in the first
  analytic version.** The reference divides each influence vector by
  `delta_k` before polarising (`did_multiplegt_main.R:1170-1175`); the
  first version polarised the raw vectors against the normalised SEs. Now
  pinned against `DIDmultiplegtDYN` on a multivalued design where
  `delta_k != 1`.

- **`backend = "reference"` reports `DIDmultiplegtDYN`'s own SEs and joint
  tests.** It delegates to the reference for the point estimates but
  discarded the reference's analytic SEs and reported the SD of didgpu's
  outer bootstrap instead -- a different estimator, and one that no
  longer matched `backend = "r"`. Its `vcov()` remains the bootstrap
  covariance, since the reference exposes no covariances to build one
  from.

- **`didgpu_compare()` now fails on the `SE` and CI rows too.** It scored
  only the `Estimate` rows, on the since-removed grounds that "reference
  SEs are analytical, ours are NA in that case". Those columns now carry
  comparable numbers, so they are held to the same tolerance.

- **Resuming a checkpoint written by a different version of didgpu is now
  refused.** Cells carry whatever estimator produced them, and two have
  changed in this release (the ATE became `Av_tot_eff`; the SEs became
  analytic), so resuming would silently mix old and new numbers in one
  result. Every checkpoint now records an estimator revision, and
  `didgpu()` refuses to resume one written under a different revision --
  or one with no revision, which predates the stamp -- and explains why.
  The package version alone could not do this: all of these changes
  shipped as 0.1.2.


- **`ATE` did not match `DIDmultiplegtDYN`'s `Av_tot_eff` unless treatment
  was binary and absorbing.** didgpu reported the switcher-weighted mean
  of the per-event-time effects,

      ATE = sum_k (N_k * DID_k) / sum_k N_k

  but the reference's `Av_tot_eff` is an average total effect **per unit
  of treatment** and carries its own denominator (`U_Gg_den_XX`, built
  from `delta_D_i_XX` in `did_multiplegt_dyn_core.R`):

      ATE = sum_k (N_k * DID_k) / sum_k (N_k * delta_k)

  where `delta_k` is the average treatment change among the event-time-k
  switchers. When treatment is binary and absorbing every `delta_k` is
  exactly 1, the denominators coincide, and the two agree to the last
  bit -- which is why the test suite and every worked example missed
  this.

  On one panel, holding the outcome fixed and changing only how the
  treatment is coded:

      treatment coding             didgpu (old)   reference      ratio
      binary, absorbing            +0.35616730    +0.35616730    1.000
      binary, non-absorbing        +0.35616730    +0.47488973    0.750
      multivalued dose (1, 3, 5)   +0.35616730    +0.12020646    2.963
      non-monotone (0 -> 2 -> 1)   +0.35616730    +0.23744487    1.500

  The old column is constant: the reported ATE did not respond to the
  magnitude of the treatment at all, only to its timing. All four now
  agree with `DIDmultiplegtDYN` to machine precision on every backend.
  Two consequences, both matching the reference: `normalized` does not
  affect the ATE (it rescales only the per-event-time effects), and
  multiplying the treatment variable by a constant `c` now divides the
  ATE by `c` instead of leaving it unchanged.

  The old formula was duplicated in `.backend_cpu()` and
  `.backend_cuda()` as well as the R core, and `backend = "auto"`
  resolves to CUDA wherever a GPU is present, so this was the default
  path on a CUDA machine. All three now call one `.ate_weighted()`.
  `didgpu()`'s help gained a `@return` section stating what `ATE` is;
  nothing in the docs had defined it before.

  Checkpoint cells written by an earlier version store the old ATE;
  resuming into such a directory is now refused outright (see below).


- **A user column named after one of the arguments broke several entry
  points.** `[.data.table` evaluates its `i` and `j` expressions with
  the table's COLUMNS in scope, and the affected functions filtered
  with `d[!is.na(get(outcome)) & !is.na(get(group)) & ...]`. A panel
  carrying a column literally called `outcome`, `group`, `time`,
  `treatment` or `weight` therefore shadowed the argument holding that
  column's NAME, and `get()` received a vector instead of a string:

      numeric column   -> "invalid first argument"
      character column -> "first argument has length > 1"

  Those are ordinary names in an analysis frame, so this failed on full
  panels while the same rows in a minimal four-column frame worked --
  which presents as "extra columns break it" rather than as a name
  collision. Fixed in `didgpu_bacon()`, `didgpu_fect()`,
  `didgpu_did_continuous()`, `didgpu_fhs()` and the `weight` argument
  of `didgpu()`; column vectors are now resolved before subsetting.
  These were hard errors, never silent miscalculations, so no
  previously reported estimate is affected.

- **`didgpu_compare()` required the caller to attach polars.**
  `DIDmultiplegtDYN` (>= 2.x) calls polars through bare `pl$...` but
  only Suggests it, so it never attaches polars itself. Without
  `library(polars)` the reference fit died inside polars -- "attempt to
  apply non-function", or "Evaluation failed in `$with_columns()`"
  depending on version -- and `didgpu_compare()` surfaced that with
  nothing pointing at the cause. It now attaches polars when available
  and reports plainly what is missing when it is not.

- **`didgpu_fect(method = "mc")` selected too little shrinkage.** The
  lambda cross-validation held out RANDOM SCATTERED control cells. A
  low-rank model interpolates isolated holes far more easily than it
  extrapolates the contiguous block it actually has to predict, so the
  out-of-sample MSE was minimised at too small a lambda and the fit
  kept spurious factors.

  Validation now uses a rolling origin -- the last `cv_nobs` untreated
  observations of each unit, shifted back one period per fold -- and
  only on EVER-TREATED units, since those are the units whose
  counterfactuals must be predicted and whose task is extrapolation.
  Never-treated units have full histories, so holding out their final
  periods is an easier problem, and as the usual majority they
  dominated the MSE.

  Agreement with `fect::fect`:

      panel                    before      after
      long histories           6.911e-03   1.529e-05
      mixed short histories     3.208e-03   4.009e-06

  Note also that `fect`'s lambda is expressed in `lambda / (T * N)`
  units, so its reported `lambda.cv` corresponds to
  `lambda * T * N` here; passing its raw value to `didgpu_fect()` will
  not reproduce its fit.

  A caution when comparing against the reference: with neither
  `lambda` nor `CV` supplied, `fect::fect(method = "mc")` degenerates
  to pure two-way FE -- its own message reads "No lambda is supplied.
  FEct is applied." -- and returns exactly its `method = "fe"` answer.
  Comparisons against that run measure FE, not MC.

  All three fect methods now track the reference: `fe` 7.8e-07,
  `ife` 6.9e-08, `mc` 4.0e-06.

- **`didgpu_fect()` kept units whose counterfactual is not identified,
  which made `method = "ife"` badly wrong -- sometimes the wrong sign.**
  A unit's counterfactual comes only from its UNTREATED observations:
  the unit fixed effect needs at least one, an r-factor loading needs
  several. fect drops units below a minimum (`fect.default`): `min.T0`
  is `1` for `method = "fe"` and `5` for `"ife"`, `"mc"`, `"both"`,
  `"gsynth"` and `"cfe"`. didgpu kept every unit and extrapolated.

  With a weak factor structure that is a nuisance; with a strong one it
  is fatal. On a 100-unit panel with two latent factors and a TRUE ATT
  of +1.0:

      factors    truth   fect       didgpu before   didgpu after
      L ~ 0.5     1.0    +1.00142   +0.97446        +1.00206
      L ~ 1.5     1.0    +0.99880   +0.72146        +0.98872
      L ~ 3.0     1.0    +1.00064   -0.17445        +0.94980

  The clue was that `fect`'s returned `lambda` was 84 x 2 on a 100-unit
  panel: it had silently dropped 16 units, exactly those with fewer
  than 5 untreated periods.

  `didgpu_fect()` gains a documented `min_T0` argument. `NULL` (the
  default) follows fect's rule; `$n_units_dropped` and `$min_T0` are
  returned and dropped units are warned about. This subsumes the
  earlier always-treated fix, since those units have zero untreated
  periods.

  Note a consequence: because the defaults differ by method,
  `method = "ife", r = 0` does NOT generally equal `method = "fe"` --
  they fit different samples. `fect` behaves the same way, and didgpu
  now reproduces both of its numbers on a panel where 22 of 60 units
  have short histories (`fe` +0.302820, `ife(r = 0)` +0.236833). Pass
  `min_T0 = 1` to make them agree.

- **`didgpu_fect(method = "fe")` stopped before converging.** The fit
  had a second stopping rule, `abs(loss - prev_loss) < tol`, where
  `loss` is a SUM of squared residuals. Its absolute change falls below
  a tolerance meant for parameter units long before the parameters
  settle, so it fired first: on a 60x10 panel the fit exited after 6
  iterations with `delta = 2.0e-04` against the requested `1e-05` and
  reported itself finished. Convergence is now judged on the
  parameters alone. `fe` converges in 9 iterations and its agreement
  with `fect::fect` improved from 2.81e-05 to 7.80e-07.

## New features

- **`didgpu_fect()` reports convergence diagnostics and warns when a
  fit does not converge.** The solver already produced `iter`, `delta`
  and `lambda` per cell but nothing surfaced them, so a caller could
  not tell a converged fit from one that had exhausted `max_iter` --
  both returned a number and looked identical. Results now carry
  `$diagnostics` (`iter`, `delta`, `converged`, `tol`, `max_iter`,
  `lambda`, `n_nonzero_singular`) and a non-converged fit warns.

  This immediately exposed two problems that had been invisible: `fe`
  was exiting after 6 iterations (fixed above), and `method = "ife"`
  exhausts `max_iter` without converging at default settings. The
  latter is a known outstanding defect -- `ife` is materially wrong as
  the factor structure strengthens -- and is not yet fixed.

- **The CUDA backend silently ignored most estimation options.** Its
  compatibility guard tested only `controls`, `weight` and
  `trends_nonparam`, so every other option passed through to a kernel
  that does not implement it and a wrong number came back with no
  warning and no fallback.

  `normalized` was the damaging case. With a multivalued treatment,
  `backend = "cuda"` returned the UNnormalised effects, which do not
  vary with dose -- so a dose-response analysis looked exactly as
  though the treatment had been binarised. Against
  `DIDmultiplegtDYN` with `normalized = TRUE` on a three-level dose:

      backend   |diff| vs reference
      r         5.551e-17
      cpu       5.551e-17
      cuda      8.465e-01

  `backend = "auto"` resolves to `"cuda"` whenever a GPU is present, so
  this was the default path on a CUDA machine. `dont_drop_larger_lower`
  was separately dropped, because the CUDA path called `.prep_panel()`
  without forwarding it.

  The guard is now identical to the CPU backend's and names the
  offending option when it falls back. All backends now agree with the
  reference to 5.551e-17 on a normalised multivalued treatment.

  To be explicit, since this was reported as binarisation: `didgpu()`
  does NOT binarise the treatment. Under the default
  `normalized = FALSE` the dCDH dynamic effect is the average outcome
  change among switchers, keyed on switching TIMES rather than dose
  magnitude, so rescaling a treatment that keeps the same switching
  pattern leaves the estimate unchanged -- in `DIDmultiplegtDYN` too.
  Dose enters under `normalized = TRUE`, where it moved the estimate by
  0.56 and matched the reference exactly.

- **`didgpu_fect(method = "mc")` ignored fixed effects and was not
  invariant to the level of the outcome.** Athey et al. (2021) estimate
  `Y = L + unit FE + time FE`, penalising the nuclear norm of `L`
  alone. The implementation soft-thresholded the RAW outcome matrix, so
  the penalty shrank the level itself and the residual `Y - Y_hat`
  absorbed it. `lambda` compounded this by being scaled to the singular
  values of the raw matrix, so the penalty also grew with the level.

  On a known-zero DGP the reported ATT moved with a pure location
  shift -- `Y + 0` gave `+0.269`, `Y + 100` gave `+2.551` -- while
  `fe`, `ife` and `fect::fect` all returned `-0.024` at every level. On
  a positive, trending outcome it manufactured large, monotonically
  rising, significant effects where `fe` and `ife` both found a null.

  The fit now removes two-way fixed effects, soft-thresholds the SVD of
  the RESIDUAL, and adds the fixed effects back; `lambda` is scaled to
  that residual. The estimator is now exactly level-invariant, recovers
  the known-zero null (`-0.031`), and tracks `fect::fect` to 6.9e-03
  (was 2.9e-01). It is not yet bit-for-bit: `lambda` selection still
  differs from `fect`'s own cross-validation.

- **`didgpu_loo()` reported a pre-treatment placebo instead of the
  ATT.** The headline for a `didgpu_cs_result` was
  `fit$aggregation$estimate[1]`, documented as working "for all four
  aggregations". It does not: with the default `aggregation = "event"`
  row 1 is the MOST NEGATIVE event time, i.e. the longest
  pre-treatment horizon.

  It also concealed itself, because dropping a single entity seldom
  changes which cells populate the earliest lead -- so nearly every
  entity returned an IDENTICAL estimate, which reads as "no entity is
  influential" rather than as a bug. On a 56-year panel with a 1985
  cohort it returned the `e = -42` cell (`-0.006317`) instead of the
  ATT (`-0.032831`), for both `by = "cohort"` and `by = "unit"`.

  `didgpu_loo()` now always reports the OVERALL ATT -- the
  `n_treated`-weighted mean over post-treatment cells -- regardless of
  which aggregation the fit requested, so the answer no longer depends
  on an unrelated display choice. Both the fast re-aggregation path and
  the refit path were affected and both are fixed.

- **`didgpu_cs()` influence functions were wrong; multiplier-bootstrap
  standard errors were two to eight times too narrow.** The per-cell
  influence function was taken to be the treated units' demeaned
  residual. It is not. It needs (a) the treated arm normalised by
  `E[D]`, (b) the comparison arm normalised by `E[p(X)(1-D)/(1-p(X))]`
  -- not `E[D]` -- and (c) estimation-effect terms for the nuisance
  parameters, which load onto CONTROL units. `OR` set every control
  unit's influence to zero outright; `IPW`/`DR` omitted the
  normalisers. Measured against `did::att_gt()` on a 200-unit panel,
  `bootstrap_kind = "multiplier"` returned SEs at ~0.13x (`OR`) and
  ~0.50x (`IPW`/`DR`) of the correct width. Point estimates were
  correct throughout, so nothing looked wrong. The default
  `bootstrap_kind = "cluster"` never touches these and was correct.

  The three per-cell estimators now mirror DRDID -- the package `did`
  itself calls -- function for function (`reg_did_panel`,
  `std_ipw_did_panel`, `drdid_panel`). Verified against `did::att_gt()`
  to machine precision for all three methods, with and without
  covariates: max |diff| ~4e-16 on ATT(g, t) and ~1e-16 on its SE.

  Anyone who used `bootstrap_kind = "multiplier"` should re-run:
  confidence intervals were far too narrow and p-values far too small.

- **The batched CUDA inner kernel for `didgpu_cs()` is disabled pending
  a matching rewrite.** Its ATT agrees with the CPU path to ~4e-16, but
  it computes the OLD influence functions, and those now feed both the
  multiplier bootstrap and the aggregation SEs. After the CPU rewrite,
  per-cell `max |dSE|` against `did::att_gt()` was 1.11e-16 for
  backends `"r"` and `"cpu"` but 1.96e-01 for `"cuda"`. CS therefore
  routes through the validated CPU path, so all backends -- `"r"`,
  `"cpu"` and `"cuda"` -- now return identical numbers; verified at
  cell `max |dSE|` = 1.11e-16 and aggregate `max |dSE|` = 0 for every
  backend. Re-enable for kernel development with
  `options(didgpu.cs_cuda_inner = TRUE)`.

## New features

- **`didgpu_cs()` aggregations now carry standard errors and confidence
  intervals.** `.cs_aggregate()` previously propagated point estimates
  only, so `$aggregation` had no `se` column (while its empty-result
  stub declared one) and `didgpu_tidy()` could only report `NA`.
  Aggregate SEs are now derived from the influence functions the same
  way `did::aggte()` derives them, including the correction for having
  ESTIMATED the aggregation weights (`did:::wif`) -- without which SEs
  degrade badly at long event times, where few cohorts contribute
  (0.98x of correct at event 0, falling to 0.33x at event 9).
  Verified identical to `did::aggte(type = "dynamic")` for all three
  estimators, with and without covariates: max |diff| ~5e-16 on the
  aggregate estimate and ~3e-17 on its SE.

  Note that pre-treatment ATT(g, t) still differ from `did` by
  construction: didgpu uses a universal base period, `did` defaults to
  a varying one. Parity is asserted on post-treatment cells and
  non-negative event times.

- **`didgpu_fect(method = "ife", r = 0)` now runs.** An
  interactive-fixed-effects model with zero factors is the plain
  two-way FE model, and sweeping `r = 0..k` is the standard way to ask
  whether a result depends on the factor structure. It previously
  errored with `requires numeric/complex matrix/vector arguments`:
  `svd(M, nu = 0, nv = 0)` omits the `u` component entirely (it is
  present only when `nu > 0`), so the truncated-SVD helper multiplied
  `NULL`. `r = 0` now returns an empty factor term and the fit reduces
  to two-way FE -- verified identical to `method = "fe"`.

- **`didgpu_tidy()` accepts a `didgpu_cs_result`.** The CS result class
  does not carry the `didgpu_result` parent, so tidy failed its
  `stopifnot()` with the opaque `inherits(x, "didgpu_result") is not
  TRUE`, even though `didgpu_loo()` and `didgpu_honest_did()` both
  document and accept that class. Tidy now emits one row per
  `aggregation` entry (`kind = "aggregate"`) followed by one row per
  ATT(g, t) cell (`kind = "att_gt"`). `.cs_aggregate()` propagates
  point estimates only, so `std.error` and the CI columns are `NA` on
  the aggregate rows rather than fabricated; the cell rows carry real
  SEs and CIs when `bootstrap_reps > 0`. Passing anything else now
  names both accepted classes instead of printing a bare `inherits()`
  assertion.

- **`didgpu_cs()` cluster bootstrap no longer crashes on panels whose
  columns collide with internal variable names.** `.cs_bootstrap_se()`
  held the panel as a `data.table` and subset it with
  `d[d[[args$group]] == u, ]`. `[.data.table` evaluates its `i`
  expression with the table's COLUMNS in scope, so a panel carrying a
  column literally named `d` shadowed the local `d` with the treatment
  VECTOR: `d[[args$group]]` became `treatment[["g"]]` and failed with
  `subscript out of bounds`. Since `d` is an ordinary name for a
  treatment indicator, real panels hit this routinely, and because it
  fired only when `bootstrap_reps > 0` it looked data-dependent rather
  than name-dependent -- the same panel worked at `reps = 0` and
  crashed at `reps > 0`. didgpu's own simulated panels never tripped it
  because their treatment column is `D`.

  The bootstrap now keeps the panel as a plain data.frame and resolves
  every column lookup before indexing, so no column name can shadow an
  internal. Point estimates and SEs are bit-identical on panels that
  previously worked. As a side effect the per-unit row lookup is
  precomputed once instead of rescanning the whole panel for every
  (replicate x pick), removing an O(B * n_units * nrow) cost.

- **`didgpu_fect()` no longer reports always-treated units' levels as
  treatment effects.** A unit treated in every observed period has no
  control cell, so its unit fixed effect (`fe`) / factor loading
  (`ife`, `mc`) is unidentified. The fitter set an unidentified unit
  effect to `0`, which made the imputed counterfactual the time effect
  alone -- so the unit's entire LEVEL landed in the residual and was
  reported as treatment effect. Always-treated units are selected on
  level (they are exactly the units already treated before the sample
  window opened), so the bias did not average out. On a known-zero DGP
  with 10 such units the reported ATE was **+1.63 against a true effect
  of 0**, and it survived every factor count and `method = "fe"`.
  Units with no untreated period are now dropped before estimation
  with a warning, and the count is returned as
  `$n_always_treated_dropped`. This matches the reference `fect`
  package ("units whose number of untreated periods <1 are dropped
  automatically") and `didgpu_bacon()`, which already did this.
  On the same DGP all three methods now recover the null.

  Anyone who ran `didgpu_fect()` on a panel containing always-treated
  units should re-run: the ATT was biased upward by their level.

- **Note on `fect` parity.** `didgpu_fect(method = "fe")` agrees with
  `fect::fect()` definitionally but NOT bit-for-bit at the default
  `tol = 1e-5`: the alternating-projections fit stops early, leaving a
  gap of ~6e-5 on a 60-unit panel (~2e-6 at `tol = 1e-8`, ~2e-8 at
  `tol = 1e-12`). Pass a tighter `tol` when exact agreement matters.
  `fect` has been added to `Suggests` so the comparison is now covered
  by the test suite.

- **Reference parity restored on UNBALANCED panels.** Baseline treatment
  `d_sq` was taken from the *global* first period rather than each
  group's own first period with non-missing treatment. A group entering
  the panel late therefore had `d_sq = NA` (the internal balancing merge
  creates the row but leaves treatment missing), which (a) made `F_g`
  fall through to `T_max + 1`, reclassifying the group as a
  never-switcher, and (b) propagated the NA into the `(time, d_sq)`
  cohort-key encoding used by the fast backends, forcing a fallback
  branch that grouped cohorts differently from the reference. Backends
  `"r"`, `"cpu"` and CUDA consequently disagreed with `DIDmultiplegtDYN`
  on any panel with unequal group lengths -- max |diff| 1.8e-01 on a
  60-unit reprex -- while `backend = "reference"` happened to agree.
  Baseline treatment now uses each group's own first non-missing period,
  matching the reference definition exactly; the same reprex now agrees
  to 5.6e-17. Balanced-panel results are bit-identical to before.

  This went undetected by the randomized differential suite because
  `didgpu_simulate_panel()` could only emit balanced panels, on which
  the two definitions coincide. The simulator gained a
  `late_entry_frac` argument (default `0`, RNG-stream preserving) and
  `tests/testthat/test-unbalanced-parity.R` now checks every CPU backend
  against the reference on an unbalanced panel.

  Users who ran didgpu on an unbalanced panel with any backend other
  than `"reference"` should re-run: point estimates were affected.

- **Bootstrap SEs survive partial-NA iterations.** A kept bootstrap
  iteration can carry NA at some horizons (its resample has switchers
  overall but none reaching horizon j). Plain `sd()`/`cov()` then
  returned NA — with few switchers this silently wiped out EVERY SE, CI
  and joint p-value while the point estimates looked fine. Per-horizon
  SEs are now computed from the finite draws with a minimum bootstrap
  support of 30 finite draws per horizon (below that the SE stays NA,
  honestly), and the stored `$coef$vcov` uses a pairwise-complete
  covariance.

- **Joint tests: near-singular covariance now warns.** With many horizons
  and few switchers, the bootstrap covariance behind the omnibus
  joint-effects/placebo chi-square can be near-singular; the statistic is
  then numerically unstable (tiny eigenvalues amplify arbitrary linear
  combinations). `.joint_pvalue()` now excludes horizons with inadequate
  bootstrap support and emits a warning when `rcond(V) < 1e-10`, advising
  a low-dimensional prespecified test (e.g. the leads nearest treatment)
  instead of the omnibus p.

- **CUDA: unbalanced panels with late-entrant groups no longer crash with
  error 700.** Groups unobserved at the global first period have NA
  baseline treatment (`d_sq`); on the CPU path they fall out of every
  cohort mask and contribute zero, but on the CUDA path the NA flowed
  through `match()` into `cohort_key` as `NA_integer_`, which reaches the
  kernels as `INT_MIN` and caused an illegal memory access
  (`CUDA DID kernel failed with code 700`) in
  `k_finalize_dist_and_kernel` — and error 700 poisons the CUDA context,
  so every subsequent didgpu call in the process failed too. Any
  real-world unbalanced panel (units entering the sample over time) hit
  this immediately. NA-key rows are now parked in a padding cohort whose
  kernel contribution is identically zero, matching CPU semantics
  bit-for-bit. Diagnosed with `compute-sanitizer` (invalid 8-byte global
  read at `base + INT_MIN * 8`); regression-tested in
  `test-cuda-late-entrants.R`, including a context-not-poisoned check.

- **Bootstrap aggregation no longer crashes on degenerate resamples.**
  Under sparse-switching treatments (few clean switchers), a bootstrap
  resample can contain no valid switcher cell at some horizon, yielding a
  zero-length effects vector. `.aggregate_to_result()`'s `vapply()` calls
  hard-required full-length vectors, so a single such iteration aborted
  the entire estimation with `values must be length K ... result is
  length 0` — and because the failure probability grows with
  `bootstrap_reps`, exactly the large-rep runs users want for final
  inference were the ones crashing. Degenerate iterations are now dropped
  with a warning that reports the count; SEs and the bootstrap covariance
  use the surviving iterations (standard failed-resample practice).
  Found while re-estimating thin subsamples at 2,000 reps; e.g. a
  78-DAO/4-switcher spec had 103/2,000 degenerate resamples.

# didgpu 0.1.2

## CRAN resubmission fixes

- **`test-parallel.R` now skips on CRAN.** The previous submission's
  pretest exceeded CRAN's 2-core cap (`_R_CHECK_LIMIT_CORES_`) despite
  the test honouring the env var, producing the only test failure.
  Both `test_that` blocks in `test-parallel.R` now call
  `skip_on_cran()`.
- **README links rewritten to absolute GitHub URLs.** Two references
  (`WINDOWS_BUILD_STATUS.md`, `BENCHMARKS.md`) are intentionally excluded
  from the source tarball via `.Rbuildignore`; the README now points to
  their canonical GitHub URLs so they resolve from the rendered README
  on CRAN. One stale link (`../NOTES_did_gpu_checkpointed.Rmd`, an
  out-of-tree file that no longer exists) was removed.
- **DESCRIPTION typography.** Single-quoted the software-name references
  `'Rcpp'` and `'CUDA'` per CRAN convention.

# didgpu 0.1.1

## Bug fixes

- **CUDA: support Blackwell (`sm_120`) GPUs.** The GPU build previously
  targeted only Turing–Hopper (`sm_75`–`sm_90`) with no PTX fallback, so on
  Blackwell parts (RTX PRO Blackwell, RTX 50xx) the kernels had no device
  image and effect estimates silently came back as **all zeros** while the
  CPU/R backends were correct. Added `compute_120,sm_120` plus a
  `compute_120` PTX target to both `src/Makevars` and `src/Makevars.win`.
  GPU effects are again bit-identical to the CPU/R backends on Blackwell
  (verified on an RTX PRO 5000 Blackwell, CUDA 13.2).
- **Windows build: ship `src/didgpu_cuda.def`.** The DLL export list was
  git-ignored (`/src/*.def`), so clean checkouts — and the r-universe /
  `install_github` source build — could not link `didgpu_cuda.dll`. It is
  now tracked.
- **Windows build: locate CUDA runtime DLLs under `bin/x64`.** CUDA 13
  moved the redistributable DLLs from `bin/` to `bin/x64/`; the bundling
  step now searches both so `didgpu_cuda.dll` loads at runtime.

## Reference parity with `DIDmultiplegtDYN` 2.3.x

didgpu was originally validated bit-for-bit against an older
`DIDmultiplegtDYN`. Two of its outputs were deliberately changed upstream;
didgpu now tracks the current (fixed) behavior:

- **`predict_het` standard errors now use HC2.** The reference switched the
  heterogeneity-regression variance from HC1 to HC2
  (`sandwich::vcovHC(type = "HC2")`) in v2.3.1 ("explicit CI formulas"
  fix). didgpu now does the same (new `sandwich` dependency), so the
  predict_het `SE`/`t`/`LB`/`UB`/`pF` columns match again.
- **Placebo `N` counts each contributing cell once.** For bidirectional
  panels the reported placebo sample size was double-counting controls
  shared between the switcher-in and switcher-out comparisons. It now uses
  the in-direction count, matching the reference's per-row
  `coalesce(in, out)` combiner across both `in>out` and `out>in` panels.
  Point estimates were never affected.

## Correctness fixes (found by randomized differential testing vs the reference)

- **`same_switchers`: the placebo now uses the same restricted switcher set
  as the effects.** Under `same_switchers = TRUE` the placebo block was
  computed on the full switcher set rather than the consistent-switchers
  subset, producing a biased placebo estimate (and inflated placebo `N`)
  relative to `did_multiplegt_dyn`. The placebo distance now honours the
  effects-based `still_switcher` restriction (the reference derives the
  placebo distribution from the same_switchers-gated effect distance), so
  placebo estimates and counts match again.
- **`trends_lin`: no longer crashes on panels with zero estimable effects.**
  On short panels where no group has the `F_g-2` pre-period that
  `trends_lin` requires, result aggregation crashed with
  "length of 'dimnames' [1] not equal to array extent" (an unguarded
  row-name build on a 0-row table). It now returns an empty, no-estimable-
  effects result cleanly.
- **Weighted `N` / `Switchers` columns now separate unweighted counts from
  weighted sums.** On weighted panels (`weight =`) the four reported count
  columns were all populated from the same (weighted, truncated) switcher
  mass, so `N` / `Switchers` reported weighted sums instead of observation
  counts, and `N.w` lost the fractional weight (each cell's weight was
  floored before summing). The estimator now reports `N` and `Switchers` as
  the true unweighted observation / switcher counts and `N.w` /
  `Switchers.w` as the (unfloored) weighted sums, matching
  `did_multiplegt_dyn` exactly. Point estimates were never affected — the
  weighted switcher mass that drives the Neyman pooling and ATE weights is
  unchanged; only the reported count columns moved. On unweighted panels all
  four columns coincide as before (bit-identical output).
- **Weighted estimates: Neyman direction-pooling no longer truncates the
  switcher mass.** On weighted panels with switchers in *both* directions, the
  per-direction weighted switcher mass was floored to an integer before being
  used as the Neyman pooling weight (`w_in = N_in / (N_in + N_out)`) and as the
  across-horizon ATE weight, biasing the pooled event-study estimates by
  ~1e-3. The exact (unfloored) mass is now used throughout the estimate path,
  matching `did_multiplegt_dyn`. Single-direction (`switchers = "in"/"out"`)
  and unweighted panels were never affected (the weight is 0/1 or the mass is
  already integer). Found by randomized weighted×flag differential testing.
- **Reported effect/placebo count: drop trailing unestimable horizons.**
  didgpu's horizon clamp uses each group's own data availability (`max L_g`),
  which can be one step more permissive than `did_multiplegt_dyn`'s
  cohort-level `T_g` clamp. When that extra horizon has no switcher reaching it
  (NA estimate, zero switchers), the reference omits the row; didgpu now trims
  the trailing block of such unestimable effect/placebo rows so the reported
  horizon count matches. Estimable horizons, estimates, and all four count
  columns are unchanged. Verified across 359 boundary-stress panels
  (switchers in/out/both × effects 4–5 × weighted/unweighted): zero horizon
  count mismatches and, importantly, no case where didgpu reported an extra
  horizon with positive switchers. Found by overnight differential testing.
- **Placebos: drop the whole block when every horizon is unestimable.** On
  weighted `trends_lin` (and other short-panel cases) the placebo block can
  be entirely unestimable — no group has the `F_g - q - 1` pre-period any
  placebo horizon needs. `did_multiplegt_dyn` returns `NULL` placebos in that
  case; didgpu used to emit a placebo matrix of NAs. Aggregation now drops
  the placebo block when every placebo point estimate is NA, matching the
  reference. Found by extended weighted×flag differential testing
  (4 of 4 affected panels now match; all other scenarios untouched —
  verified 30 seeds × 14 scenarios = 420 weighted comparisons, 0 fails).

# didgpu 0.1.0

First public release. Five estimator families plus a sensitivity layer,
each with CUDA kernels for the hot paths.

## Callaway-Sant'Anna (2021) — `didgpu_cs()`

- `est_method = c("OR", "IPW", "DR")` — all three inner estimators. DR is
  Sant'Anna-Zhao (2020) doubly-robust.
- `control_group = c("never", "notyet")` — never-treated OR not-yet-treated.
- `covariates =` for OR/IPW/DR adjustment.
- Pre-treatment placebos computed automatically; joint chi-square test
  on the placebo block via `fit$placebo`.
- Four aggregations (`event` / `group` / `calendar` / `overall`) with
  `didgpu_cs_aggregate()` for switching post-fit.
- `bootstrap_kind = c("cluster", "multiplier")` — cluster bootstrap on
  units, or multiplier wild bootstrap on per-unit influence functions
  (much faster for large B).
- CUDA: all three inner regressions (OR / IPW / DR) run on the GPU
  (`src/cuda_cs_inner.cu`) with per-row influence functions. OR uses
  an in-thread Cholesky per cell; IPW/DR add a per-cell IRLS logistic
  propensity model replicating `stats::glm.fit` (ATT agrees with R to
  ~1e-8), and DR layers on the outcome-regression augmentation. With
  per-cell IFs, the cluster + multiplier bootstrap SEs all run on the
  GPU — the DR cluster bootstrap is ~192x faster than R.
- Cross-validated against the reference `did` package on simulated
  panels (max abs diff < 0.25 on event-study estimates).

## TestMechs (Kwon & Roth 2026) — `didgpu_test_sharp_null()`

- All three test methods: `"CS"` (Cox-Shi 2023), `"ARP"`
  (Andrews-Roth-Pakes 2023), `"FSST"` (Fang-Santos-Shaikh-Torgovitsky 2023).
- Both binary mediator (K = 2) and multi-level (K >= 2) under
  no-defiers.
- Generic CS engine `.testmechs_cs_test(theta_hat, Sigma, A, A_eq, b_eq)`
  is reusable for any moment-inequality test.
- Nonparametric and Bayesian (Dirichlet) bootstrap of the partial-density
  vector beta.obs.
- CUDA bootstrap kernel `src/cuda_testmechs_bootstrap.cu` (cuRAND
  multinomial; the main acceleration target). Live on Linux/WSL and
  wired through `.testmechs_bootstrap_cuda`; the "nonparametric"
  method runs on the GPU, "bayes" uses the R path. cuRAND vs R's
  MT19937 differ per-replicate, so bootstrap moments match within
  Monte-Carlo error rather than bit-for-bit.

## Leave-one-out robustness — `didgpu_loo()`

- Drops one entity at a time (cohort / unit / cluster / arbitrary
  column level) and re-fits the estimator.
- Works on all three estimator families: `didgpu_result`,
  `didgpu_cs_result`, `didgpu_fect_result`.
- Returns a `didgpu_loo_result` data.frame with `leave_out`,
  `estimate`, `delta`, and `delta_pct` columns, sorted by
  `abs(delta)` descending so the most-influential drop is on top.
- `print()` shows the top-N most influential rows with an
  interpretation hint; `plot()` draws a tornado plot of deltas.
- Default `by = "cohort"` (leave-one-cohort-out, the standard DiD
  diagnostic). Pass `by = "unit"`, `"cluster"`, or any column name
  to drop on a different key.

## HonestDiD (Rambachan & Roth 2023) — `didgpu_honest_did()`

- Sensitivity analysis on event-study DiD estimates.
- `method = c("RM", "M")` — relative-magnitudes OR smoothness bounds.
- Reports the breakdown parameter (smallest Mbar at which the CI
  includes zero) so users can read off how robust their conclusion is.
- Works on both `didgpu_result` (DIDmultiplegtDYN-style) and
  `didgpu_cs_result` (Callaway-Sant'Anna) fits.

## fect family (counterfactual-prediction estimators) — `didgpu_fect()`

## Estimator (bit-identical to `DIDmultiplegtDYN::did_multiplegt_dyn`)

- Binary, multivalued, and continuous treatment.
- `effects`, `placebo`, `switchers = ""/"in"/"out"`, ATE.
- `weight`, `controls`, `trends_nonparam` cohort extension.
- `only_never_switchers`, `same_switchers`, `dont_drop_larger_lower`.
- `normalized = TRUE` (per-unit-of-treatment), `trends_lin = TRUE`
  (linear cohort trends with cumulative-recovery placebos).
- `same_switchers_pl` (placebo-side same-switchers gate; mirrors the
  reference's constraint that it must be paired with `same_switchers`).
- `predict_het` (heterogeneity regression with HC1 robust SEs and joint
  F-test).
- `didgpu_by_path()` for treatment-trajectory subgroup analysis (the
  equivalent of the reference's `by_path` argument).
- Sample-size columns (`N`, `Switchers`, `N.w`, `Switchers.w`) match
  the reference exactly.
- `didgpu_equivalence(fit, delta)` — pre-trends equivalence (TOST) test on
  the placebo estimates. Instead of "failed to reject a zero pre-trend"
  (weak, and worst exactly when underpowered), it tests
  H0: |pre-trend| >= delta and REJECTING is positive evidence the
  pre-trend is within +/- delta. Reports per-horizon and joint
  (intersection-union) verdicts plus the smallest defensible margin
  (`breakdown_delta`). Mirrors `didgpu_fect_equivalence()`.
- `didgpu_joint_placebo(fit, horizons)` — the joint chi-square placebo
  test (`p_jointplacebo`) restricted to a chosen pre-treatment window,
  reusing the stored bootstrap covariance. Test parallel trends only over
  the leads you care about; the full-window call reproduces the headline
  `p_jointplacebo` exactly.
- `didgpu_bacon()` — Goodman-Bacon (2021) decomposition of the static TWFE
  DiD into its 2x2 timing-group comparisons, with the total weight on
  "forbidden" already-treated-control comparisons as the bias diagnostic.
  Validated by the exact identity (weighted 2x2 sum == the TWFE
  coefficient from `didgpu_twfe()`). Balanced, binary, absorbing panels.
- `didgpu_did_static()` — de Chaisemartin & D'Haultfoeuille (2020) DID_M
  instantaneous estimator. Unlike the staggered-adoption methods it allows
  treatment to turn on AND off (non-absorbing): it compares each switcher's
  period-over-period outcome change to same-baseline stayers and averages
  over all switch events, with a cluster bootstrap SE. Native
  reimplementation; cross-checked against `DIDmultiplegt::did_multiplegt`.
- `didgpu_freyaldenhoven()` — Freyaldenhoven, Hansen & Shapiro (2019)
  pre-event panel event study. `estimator = "OLS"` is the two-way FE
  event study; `estimator = "FHS"` adds an auxiliary proxy covariate as an
  endogenous regressor and 2SLS-instruments it with a far policy lead to
  purge a confound that generates pre-trends. Native reimplementation of
  the first-difference parameterization; coefficients match
  `eventstudyr::EventStudy` (OLS and FHS) to machine precision.
- `didgpu_cs_continuous()` — Callaway, Goodman-Bacon & Sant'Anna (2024)
  difference-in-differences with a CONTINUOUS treatment (dose). Estimates
  the dose-response curve: the level effect ATT(d) and the causal response
  ACRT(d) = ATT'(d), via a B-spline regression of the within-unit outcome
  change on the dose, vs a never-treated comparison; multiplier-bootstrap
  SEs. Native reimplementation (spline basis via splines2); ATT(d)/ACRT(d)
  match `contdid::cont_did` exactly.
- `didgpu_did_continuous()` — de Chaisemartin & D'Haultfoeuille (2024)
  continuous treatment with NO STAYERS. When the dose changes for (almost)
  every unit there is no pure control group, so identification is in first
  differences: with dY, dD the within-unit changes, the common trend
  E[dY|dD=0] is recovered from quasi-stayers (dD near 0), giving the level
  effect effect(d) = E[dY|dD=d] - E[dY|dD=0] and the average causal response
  ACR(d). `estimator = "parametric"` fits a polynomial in dD (sqrt(n));
  `estimator = "nonparametric"` is a local-linear (kernel) fit (n^2/5; flagged
  EXPERIMENTAL — no maintained R reference exists to bit-validate it).
  Multiplier-bootstrap SEs. Both estimators validated by simulation against a
  known dose-response.
- All eight auxiliary estimators above were benchmarked to verify they belong
  on the CPU (none has a GPU-amenable hot path; see `BENCHMARKS.md`). The audit
  also caught and fixed two quadratic bootstraps: `didgpu_did_static`'s cluster
  bootstrap was O(n_units^2) per replicate (pre-splitting by cluster makes it
  O(n); 12-23x faster, bit-identical SEs), and `didgpu_did_continuous` no longer
  recomputes the O(n^2) overall-ACR on every bootstrap replicate (nonparametric
  bootstrap ~675x faster; reported effect(d)/ACR(d) unchanged).

## Long-running workflow

- Per-cell checkpointing to disk with atomic writes (`saveRDS`
  tmp + rename) and append-only `manifest.csv`. Resumable on crash.
- `didgpu_resume(checkpoint_dir, df, ...)` — re-invokes with every
  stored arg restored from `meta.json`.
- `didgpu_bootstrap_more(checkpoint_dir, df, extra_reps)` — extend a
  finished run with more bootstrap reps without rework.
- `didgpu_by(df, by_var, ...)` — per-subgroup fits, each with its own
  checkpoint subdirectory.
- `n_workers > 1L` parallelises the bootstrap loop via
  `parallel::makeCluster`; bit-identical to sequential at the same seed.

## Backends

- `"r"` — pure R via `data.table`. 60× faster than the reference at
  200 K rows.
- `"reference"` — delegate to `DIDmultiplegtDYN::did_multiplegt_dyn`,
  used as the parity oracle.
- `"cuda"` — **live on Windows and Linux/WSL2** (built + verified
  end-to-end on an NVIDIA RTX 4000 Ada, CUDA 12.6; bit-identical results
  on both). On Windows it needs **no admin rights**: a user-local CUDA
  toolkit plus a two-DLL split (`didgpu_cuda.dll` built by nvcc/MSVC,
  the R-facing `didgpu.dll` built by Rtools/MinGW, bridged by a pure-C
  ABI) sidesteps the MinGW↔MSVC link barrier — see
  `WINDOWS_BUILD_STATUS.md`. Live GPU paths: the CS cluster
  bootstrap (**179–228× faster** than R via the influence-function
  shortcut), the CS multiplier bootstrap, the CS OR point estimate
  (bit-exact vs R), and the TestMechs nonparametric bootstrap. The
  fect SVD path is size-gated — it only engages for very large
  balanced panels, since cuSOLVER loses to CPU LAPACK on the small
  matrices typical of fect. Every GPU path falls back transparently
  to R when CUDA is unavailable or would be slower, so `backend =
  "cuda"` is always safe. See `BENCHMARKS.md` and
  `tests/testthat/test-cuda-equivalence-grid.R` (142 lock-step
  assertions). Tests skip GPU paths when `nvcc` / a device is absent.
- `"cpu"` — Rcpp+Eigen, scaffolded only.

## R interface

- S3 methods: `print`, `summary`, `coef`, `confint`, `vcov`, `plot`,
  plus `tidy`, `glance`, `augment` via `broom`.
- Plot is base-R (no `ggplot2` dependency); event-study with stored CIs.
- Diagnostic helpers: `didgpu_summarize_panel`, `didgpu_estimate_runtime`,
  `didgpu_compare` (compare against the reference).

## fect family (counterfactual-prediction estimators)

- `didgpu_fect(method = "fe")` — two-way fixed effects, iterative
  demeaning of the controls-only outcome matrix.
- `didgpu_fect(method = "ife")` — Bai (2009) interactive fixed effects.
  Alternating fe-step + rank-r SVD of the residual matrix until
  convergence.
- `didgpu_fect(method = "mc")` — Athey et al. (2021) matrix completion.
  Iterative soft-thresholded SVD on the controls-only matrix.
- All three reuse `didgpu()`'s checkpoint / resume / parallel bootstrap
  infrastructure. Results are returned as `didgpu_fect_result` (extends
  `didgpu_result`) so all the standard accessors (`coef`, `confint`,
  `vcov`, `plot`, `tidy`, `glance`) work the same way.
- CUDA kernels for fect live in `src/cuda_fect_fe.cu` and
  `src/cuda_fect_svd.cu` (the latter uses cuSOLVER's
  `cusolverDnDgesvdj` for the SVD primitive shared by `ife` and `mc`)
  and are wired through R. **However**, they are size-gated: on the
  small, tall-skinny matrices typical of fect panels the per-iteration
  cuSOLVER SVD is 100–300× slower than R's LAPACK (cuSOLVER handle +
  H2D/D2H overhead dwarfs the tiny SVD). `.fect_cuda_svd_worthwhile()`
  only routes to the GPU for very large balanced panels
  (`n_units ≥ 2000` and `n_units·n_periods ≥ 2e5`); below that
  `backend = "cuda"` transparently uses R's `svd()`. See `BENCHMARKS.md`.

## Testing

- 300+ tests across 24 test files; `R CMD check` passes with only
  pre-existing intentional WARN (CUDA `.cu` files in `src/`) and the
  declared GNU make `SystemRequirements` NOTE.
- Adversarial fuzz harness (`tests/testthat/test-fuzz.R`) covers 21
  scenarios: vanilla / weight / controls / switchers / normalized /
  placebos / trends_lin / only_never + same_switchers / kitchen sink /
  trends_lin sink / multivalued / bootstrap-stability /
  parallel-equals-sequential / checkpoint round-trip / degenerate /
  very-small. Default `DIDGPU_FUZZ_N = 8` for fast CI; bump via env
  var for deep local runs (validated at N = 200, no failures).

## Validation

- **Monte Carlo CI coverage by switcher count** (`tools/validation/`): with
  the cluster bootstrap, 95% CIs achieve ~94% coverage at 8+ switchers,
  ~87% at 4, but only ~66% at 2 — the classic few-treated-clusters
  failure, not specific to didgpu. Point estimates are unbiased at every
  count. Practical rule: treat estimates identified off fewer than ~5
  clean switchers as diagnostics; their bootstrap CIs materially
  undercover. The degenerate-resample drop does not distort coverage
  where support is adequate (8-13 switchers: nominal).
