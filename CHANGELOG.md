# Changelog

## 0.12.0

### From states to regions

The package now speaks of regions instead of states, so that "state-varying" DID-INT is
"region-varying" DID-INT. This renames part of the interface; the old names are removed,
not kept as aliases. No estimate, standard error or p-value changes.

- Arguments: `state` is now `region` and `treated_states` is now `treated_regions`, in
  `didint()`, `didint_plot()` and `plot`.
- Option values: `ccc = "state"` is now `ccc = "region"`, `agg = "state"` is now
  `agg = "region"`, and `facet = "state"` (in `plot`) is now `facet = "region"`. The value
  `"state"` is an error. Likewise `policy_weighting = "treated_states"` is now
  `policy_weighting = "treated_regions"`.
- Output: the `state` column of `didint()`'s results and of the tables of `didint_plot()`
  is now `region`; the columns `treated_state` and `treated_state_covars` of the plot data
  are now `treated_region` and `treated_region_covars`; `specs.treated_states` is now
  `specs.treated_regions`.
- Labels, legends, printed summaries, warnings and error messages say "region".
- The Stata and R wrappers must pass `region` and `treated_regions`, and read the renamed
  columns.

### The region index is r

With regions in place of states, the index of a region is now r instead of s, in the notation
and in the names built on it. The old names are removed, not kept as aliases. No estimate,
standard error or p-value changes.

- Option value: `agg = "sgt"` is now `agg = "rgt"`. The value `"sgt"` is an error.
- Result: the `att_st` table of the result object is now `att_rt`.
- Columns: `att_sgt` is now `att_rgt` and `att_s` is now `att_r`, together with their
  inference columns (for example `se_att_s` is now `se_att_r` and `ri_pval_att_sgt` is now
  `ri_pval_att_rgt`).
- The column `r1` of the `"simple"` and `"policy_gt"` sub-aggregates, the period before
  treatment, is now `g1`.
- Notation in the documentation, docstrings and messages: ATT(s,t) is now ATT(r,t), and the
  period before the treatment time g, formerly written r, is written g - 1.
- The Stata and R wrappers must use `"rgt"` and read the renamed columns.

### Combining policies

- The `policy_aggregation` argument of `didint()` is renamed `combine_policies`; so is the
  field `specs.policy_aggregation` of the result. Its meaning is unchanged: with a policy
  aggregation, `combine_policies = true` also reports the pooled ATT across policies.

### Common adoption is now a single regression

When every treated region is treated at the same time (which includes a single treated
region), `didint()` no longer treats the data as one cohort of the staggered procedure.
The first stage is unchanged, and the ATT is the coefficient of the treatment indicator in
one regression of the first-stage estimates on region effects, period effects and the
treatment indicator, as in Section 5.1 of the UN-DID paper (Karim, Webb, Austin & Strumpf
2026, "Difference-in-Differences with Unpoolable Data", eqs. 41-42). All common adoption
results change. Staggered adoption results do not.

- The regression compares the periods from treatment on with all the pre-treatment
  periods, where the staggered procedure compares them with the period just before
  treatment. Without weights and with every region observed in every period, the ATT is
  the mean, over treated regions and post-treatment periods, of comparisons whose base is
  the mean of the pre-treatment periods.
- Under `ccc = "int"` with covariates the regression uses each region-period cell's
  fitted outcome at covariate means of the treated regions after treatment, which keeps
  the integration of Karim & Webb (2026, eqs. 46-47). Every other `ccc` option uses the
  first-stage estimates themselves, as the covariate term would be absorbed by the region
  and period effects.
- Only the aggregate ATT is reported. There are no ATT(r,t)'s and no sub-aggregate ATTs:
  `agg` is ignored unless it is a policy aggregation, in which case the ATT of each policy
  comes from the same regression on that policy's treated regions and the control regions
  (and `combine_policies = true` pools them as before). `notyet` has no effect.
- `weighting = "none"` weights the region-period cells of the regression equally; every
  other option weights them by their numbers of observations.
- The HC standard error is that of the regression, the jackknife removes one region at a
  time and re-estimates the regression, and the randomization inference re-estimates it
  for every alternative assignment. Randomization inference needs every region to be
  observed both before and from the treatment time.
- `edgecase = true` only matters with one treated region, one control region, one
  pre-treatment period and one post-treatment period, the only case in which the
  regression has no residual degrees of freedom.
- Output: the result has an empty `sub` table (unless a policy aggregation is used) and
  an empty `att_rt` table; `specs.adoption` is `"common"` or `"staggered"`, and under
  common adoption `specs.agg` is `"none"` or `"policy"`. The wide table passed to the
  Stata and R wrappers has one row with `agg_att` and its inference columns, `nperm`,
  `period`, `start_date` and `end_date` (with a policy aggregation, the columns of
  `agg = "policy"`).
- The wide table (`DataFrame(result)`, and the table passed to the Stata and R wrappers)
  has a new column, `adoption`, on every row: `"common"` or `"staggered"`, as
  `specs.adoption`. It sits before `period`.
- `didint_plot()` does not prepare the `"conditional2"` and `"integrated2"` data under
  common adoption (an error if they are asked for by name), as changes since the period
  before treatment are no longer what `didint()` compares.
- The documentation has a new section, "Estimation Under Common Adoption", on the
  "Under the Hood" page.

### Categorical covariates

- New argument `factor` in `didint()` and `didint_plot()`: the covariates that are
  categorical although their categories are coded as numbers, e.g. `factor = "education"`.
  Strings and categorical arrays are still categorical without it.
- `ref` also takes numbers, e.g. `ref = Dict("education" => 2)`.
- Blank text in a covariate is now treated as missing, with a warning. It used to be a
  category. So is a blank region name, which used to be a region.
- Blank text in the `gvar` column now marks a never-treated region, as `0` and a missing value
  do. It used to be an error.
- A categorical covariate with a single category is now left out, with a warning. It used to
  be an error.

### Bug fixes

- A treatment time inside the last period no longer turns that whole period into a treated
  one. One more period is added, with all observations from the treatment time on. Results
  change only when the treatment time is later than the start of the last period.
- `didint_plot()` now drops the observations of regions treated at or before the first date,
  with a warning, as `didint()` does. They used to affect the covariate slopes.
  `specs.always_treated` is removed.
- The categories of a categorical covariate are now sorted (those of a categorical array by its
  levels). The default reference category is the first one, and the estimates no longer depend
  on the order of the rows.
- The jackknife standard error of a policy's ATT is now `missing`, as documented, under every
  policy option if removing one region leaves that ATT undefined. Before, only `agg = "policy"`
  under staggered adoption did so.
- Edge case standard errors (`edgecase = true`) are now `missing`, as documented, whenever the
  estimated variance of one of the four first-stage estimates is zero, for example (without
  covariates) in a cell with a single observation or with an outcome that does not vary, or
  where a covariate fits the outcome of a cell exactly.
  Rounding error in the residuals of such a cell could be taken for a variance, and the
  reported standard error then left out the variance of that cell.
- The randomization inference p-value of an estimate that is zero up to rounding error is
  now one. Estimates under alternative assignments that were exactly zero could be counted as
  smaller than the actual estimate. The tolerance for ties is now relative to the largest of
  the estimates. No other p-value changes, except where two estimates differ by less than
  about 1.5e-8 times the largest one.
- Under `ccc = "add"`, when the data do not determine the covariate-adjusted means (the case
  in which `didint()` warns that the ATT estimates are affected), the estimates no longer
  depend on the order in which the sparse solver happens to take the columns of the
  first-stage regression. The columns are taken from left to right: regions first, then
  periods, with the covariates in the order in which they are entered. The estimates change in
  this case only; the warning is the same.
- Without `freq`, the period length is now taken from the dates between `start_date` and
  `end_date` only. Dates outside that range could make the periods too long.
- Listed treated regions that are not in the data no longer affect how the dates are matched
  to periods.
- Regions treated after the last date in the data are now used as controls also when there
  are no never-treated regions, and when `end_date` is later than the data. Both were errors.
  Likewise, a region treated before the first date in the data is dropped, with a warning,
  when `start_date` is earlier than the data.
- Under staggered adoption, a treated region for which no ATT can be computed (for example
  because it is not observed in the period before its treatment) and that is not a control
  for another cohort is now left out of the analysis, with a warning. The randomization
  inference used to treat it as an untreated region.
- Infinite values in the outcome, the covariates, the time column or the `gvar` column are
  now treated as missing, with a warning. They made the estimates `NaN`.
- Fractional years (such as 2003.75) are now an error. They used to be rounded.
- A name in `ref` that is not a categorical covariate is now an error. It used to be ignored.
- A dummy variable of a categorical covariate can no longer overwrite another covariate of
  the same name.
- The `start_date` and `end_date` of the results are now the first and last dates of the data
  used, instead of the dates of periods.
- Numeric treated regions are now found in the region column whatever their number types
  (1 and 1.0), and a few error messages are clearer.
- A `freq` that leaves a single period between the start and end dates, and data with a single
  date, now give a clear error message in `didint()` and `didint_plot()`.
- The region column and `treated_regions` can now be categorical, and spaces before and after
  region names are ignored.
- Blank text in the time column is now treated as missing, with a warning.
- There is now a warning when `freq_multiplier` is given without `freq`, which has no effect.
- When no ATT can be computed for a region, the message now says so if `start_date` can be the
  reason.
- Warnings and error messages now write dates in the format of `date_format`.
- Under `ccc = "int"`, the warning about dropped covariates now names the ATT(r,t)'s affected
  instead of only giving their number.
- The legend of the event study no longer names the confidence interval when `window` leaves
  none in the plot.
- A covariate named `outcome` gave wrong estimates under every `ccc` option except `"int"`, and
  a covariate named `y` was an error. The names clashed with those of internal columns.
- When every date in the data is the last day of a month and the period is a number of months or
  years, the periods now also start on last days of months. Quarters from 30 June on used to
  become 30 September, 30 December and 30 March, so that 31 December fell in the wrong quarter
  and the estimates could be wrong.
- There is now a warning when two regions are treated at different times within one period:
  some observations of the region treated later then count as treated too early, which can bias
  the estimates.
- A treated region that is never observed before its treatment time, or never from it on, is now
  left out with a warning. It used to be an error.
- `didint_plot()` now uses a `ccc` option that is given twice only once. Each region was counted
  twice in the event study, which made its standard errors too small.
- Dates in the format `"yyyym00"` can now have months with one digit and with two digits in the
  same column, and date strings read by CSV.jl no longer give an error. A covariate that is
  listed twice is used once.

## 0.11.0

### Weighting options

- The `treated_weight` argument is removed. The ATT of a treated state in a period is
  weighted within its sub-aggregate ATT by that state's number of observations in that
  period under `weighting = "both"` and `"att"`, and equally under `"diff"` and `"none"`.
  This is what the default `treated_weight = "treated"` did, so results obtained with the
  default are unchanged; `treated_weight = "population"` is no longer available.
- Each value of `weighting` now has one meaning: `"diff"` weights the long differences of
  the control states, `"att"` weights the ATTs (within each sub-aggregate ATT and within
  the aggregate ATT), `"both"` does both and `"none"` neither.

### Edge case standard errors under `ccc = "int"`

- With covariates, these standard errors are now conditional on the observed covariates:
  the variance of the ATT is the sum, over the four state-period cells involved, of the
  variance of each cell's fitted value at the covariate means of the treated state, with
  those means treated as fixed. 0.10.1 also included the sampling variability of the
  covariate means. Only standard errors computed with `edgecase = true` under
  `ccc = "int"` with covariates change; no ATT changes.

### Jackknife standard errors

- Jackknife standard errors are now centered at the mean of the delete-one estimates
  (the CV3J estimator; Karim & Webb 2026, eq. 87) instead of at the full-sample estimate
  (CV3) as in 0.10.1. They are never larger than before, and all jackknife standard
  errors and p-values change.

### Randomization inference p-values

- The p-values are kernel-smoothed when fewer than `ri_kernel_cutoff` permutations are
  used (default 99), as in Karim & Webb (2026). In 0.10.1 they were smoothed when
  `ri_kernel_cutoff` or fewer were used, so results change only when exactly 99
  permutations are used (or exactly the value given).

### `didint_plot()`

- `didint_plot()` now returns a `DiDIntPlot` instead of a DataFrame. One call prepares the
  data for every kind of plot, each in a table (a DataFrame) of the `DiDIntPlot`:
  - `conditional`: the conditional parallel trends data as before, the covariate-adjusted
    mean outcome of every state and period (`lambda`) under every `ccc` option except
    `"int"`;
  - `conditional2`: for each treated state, the change in `lambda` of that state and of its
    control states since the period before its treatment (`delta`);
  - `integrated`: the data of the integrated parallel trends plot of Karim & Webb (2026,
    eqs. 36-38) under `ccc = "int"`: for each treated state (`treated_state_covars`), the
    change from one period to the next (`delta`) in the predicted outcome of that state and
    of its control states (`state`), all evaluated at that treated state's covariate means;
  - `integrated2`: the same changes measured from the period before the treated state's
    treatment;
  - `event`: the event study data.

  In `conditional2` and `integrated2`, the change of a treated state minus the average
  change of its control states is the ATT that `didint()` estimates in each treated period,
  and a placebo estimate in each period before treatment.
- New `plot_type` argument, which replaces `event`: `"all"` (the default) or any
  combination of `"event"`, `"conditional"`, `"conditional2"`, `"integrated"` and
  `"integrated2"`, the kinds of plot data to prepare. Every kind except `"conditional"`
  needs the treated states (`treated_states` or `gvar`); without them only the conditional
  data are prepared, with a warning.
- New `notyet` argument: with `notyet = true` the control states of a treated state also
  include the states of later cohorts while they are not yet treated, as in `didint()`.
- The event study now uses the first stage estimated on all states, as `didint()` and the
  other plot data do; before, it was estimated on the treated states only. Its estimates
  change under the `ccc` options `"hom"`, `"time"` and `"add"`.
- The tables have a column `n`, the number of observations behind each row.
- The `wrapper` argument of `didint_plot()` is removed: the Stata and R wrappers receive
  the `DiDIntPlot` like every other caller, and need updating to read its tables. Its dates
  are strings (formatted with `date_format`), as the wrappers need.
- New: a `DiDIntPlot` can be drawn with `plot` once a [Makie](https://docs.makie.org)
  backend such as CairoMakie is loaded (Makie is an optional dependency, loaded as a
  package extension). Its `plot_type` argument chooses among five plots:
  - `"event"`: the event study, one panel per `ccc` option;
  - `"conditional"`: the conditional parallel trends, one panel per `ccc` option with a
    line for every state or, with `facet = "state"`, one panel per treated state and `ccc`
    option that compares the treated state with its control states;
  - `"conditional2"`: the conditional parallel trends as changes since the pre-treatment
    period, one panel per treated state and `ccc` option (a row of panels per treated
    state);
  - `"integrated"`: the integrated parallel trends, one panel per treated state, as
    changes since the previous period;
  - `"integrated2"`: the same as changes since the pre-treatment period.

  In the panels of a treated state, the control states are drawn as their average,
  weighted by their numbers of observations (`weights = false` weights them equally), or
  each on its own with `controls = "separate"`. `treated_states` and `ccc` select what is
  shown, and `window` limits the periods.
- When `treated_states` (or `gvar`) is given, it is now checked in the same way whichever
  kinds of plot data are asked for, as the plots use it to mark the treated states.

### Warnings about collinear covariates and rank deficiency

- Under `ccc = "int"`, a warning is now given only when ATTs depend on a dropped
  covariate. It gives the number of ATTs affected and the covariates responsible. A cell's coefficients are
  evaluated at the covariate means of the treated state, and a covariate dropped from the
  cell's regression (because it does not vary in the cell, or is collinear with
  covariates listed before it) matters only when the cell's data cannot determine its
  fitted value at those means. In 0.10.1 every covariate dropped as collinear was
  reported, whether or not it affected an ATT.
- Under `ccc = "add"`, the warning about rank deficiency beyond the split between states
  and periods is given only when an ATT depends on which least-squares solution of the
  first stage is used. Every direction in which the solution is undetermined is checked.
  In 0.10.1 the warning was given whenever the rank was below the expected rank, also
  when no ATT was affected.
- Under `"hom"`, `"state"` and `"time"` the warning is reworded; it is given in the same
  cases as before.

### Bug fixes

- Under `ccc = "add"`, which columns of the first-stage regression count as linearly
  dependent is now decided by the same relative tolerance as the collinearity rule of
  the other options, after scaling every column to unit length. With a covariate that has
  a very large mean and is collinear with another, the rounding error left by demeaning
  could count as a covariate of its own, and the estimates then changed with the order
  of the rows of the data (and could differ between platforms). Estimates are otherwise
  unchanged.

### Documentation

- The estimation procedure is described in five steps: the average of the ATTs within
  each sub-aggregate ATT and the average of the sub-aggregate ATTs are now separate steps.
- Shorter, rewritten sections on weighting, rank deficiency, the edge case standard
  errors of two-way DID-INT with covariates, how alternative assignments are drawn, and
  how randomization inference and the jackknife are computed quickly. The example of the
  aggregate ATT across aggregation options now uses the default weighting.
- The Details page describes the kinds of plot data of `didint_plot()` with their
  formulas, and how to read the placebo estimates before treatment; the Examples page
  shows the tables of plot data; the README shows one plot of each kind.
- A new Plotting Examples page shows every kind of plot and its options, the README shows
  three of them, and the Details page describes what the plots draw.

## 0.10.1

### Naming

- The model with state-specific covariate coefficients is now called **region-varying
  DID-INT** (previously state-varying), and the model with coefficients specific to each
  state and period **two-way DID-INT**. The printed summary uses these names. The `ccc`
  values (`"state"`, `"int"`) and every other argument and column name are unchanged.
- DID-INT is spelled out as "integrated difference-in-differences" throughout.

### Collinear covariates

- **Collinear covariates are dropped in the order of `covariates`** under `ccc = "hom"`,
  `"state"`, `"time"` and `"int"`: a covariate is dropped where it is a linear combination
  of the covariates listed before it, in the part of the data over which its coefficient
  is estimated (all data, a state, a period, or a state-period cell). The rule uses a
  relative tolerance and no column pivoting, so the estimates no longer depend on the
  units in which covariates are measured, and they can be changed only by reordering
  `covariates`.
- **A warning names the covariates that were dropped** as collinear and where. Covariates
  that do not vary within any state-period cell of that part of the data are still dropped
  silently, as they cannot affect the estimates.
- **Changes to estimates.** Estimates change only where covariates are collinear:
  - Under `"hom"`, `"state"` and `"time"`, no covariate was dropped in 0.10.0. Collinear
    covariates have infinitely many coefficient vectors that fit equally well, and
    0.10.0 used the one with the smallest sum of squared coefficients (the minimum-norm
    least-squares solution). For example, with `x2 = 2 * x1` and a combined effect of 5
    per unit of `x1`, it gave `x1` a coefficient of 1 and `x2` a coefficient of 2. That
    choice changes when a covariate is rescaled (dollars to thousands of dollars), and so
    did the ATTs. 0.10.1 drops `x2` and gives `x1` a coefficient of 5, whatever the units.
  - Under `"int"`, 0.10.0 already dropped collinear covariates within a cell, but chose
    which one by a column-pivoted QR decomposition, which favours the covariates with the
    most variation and therefore also depended on units. Estimates change in cells where
    it dropped a covariate other than the one listed last.

  Estimates without collinear covariates, and all estimates under `"add"`, are unchanged.
- **`edgecase = true` no longer changes any ATT.** With `edgecase = true`, the cells
  involved in an edge case are estimated by a separate regression that also yields the
  covariance matrix needed for the standard error. In 0.10.0 that regression handled
  collinear covariates differently from the regression used for all other cells, so with
  collinear covariates the ATTs could depend on whether `edgecase` was on. Both now use
  the same covariates, determined once, and return identical ATTs.
- **Fewer missing edge case standard errors.** An edge case standard error was `missing`
  in 0.10.0 when collinear covariates made that separate regression rank deficient. It is
  now computed.
- **`ccc = "add"` warns about unusual rank deficiency.** Its first-stage regression is
  always rank deficient in a way that does not affect the estimates. A warning is now
  given when it is rank deficient beyond that (for example, a covariate that does not vary
  within any cell of some state or period), as the ATTs may then depend on the
  least-squares solution used.

### Edge case standard errors under `ccc = "int"` with covariates

- **Bug fix: these standard errors were slightly too large.** The variance of the
  ATT of a treated state in a period with a single control state has three terms, the third
  being a trace term for the product of two estimation errors. The first two terms are
  computed with estimates in place of unknown true values, which already makes each of
  them too large by that trace term on average. 0.10.0 added the trace term on top; it is
  now subtracted, which gives an estimate that is right on average. The difference is of
  the order of a few percent of the variance in cells with around ten observations and
  negligible in large cells. Only standard errors computed with `edgecase = true` under
  `ccc = "int"` with covariates change; no ATT changes. The Details page has the full
  derivation.

### Jackknife warnings

- When removing a state leaves a sub-aggregate ATT (or a policy) without any treated
  state, its jackknife standard error is `missing` and no warning is given. This reverses
  the warning introduced in 0.10.0. The jackknife standard error of the aggregate ATT (or
  the pooled ATT) is still reported.
- The warning that the jackknife of the aggregate ATT averages over different sets of
  sub-aggregate ATTs is removed.

### Documentation

- This changelog is now a page of the documentation site.
- The Details page has rewritten sections on weighting (as three successive averages),
  on the edge case standard errors of two-way DID-INT with covariates, and on how
  alternative assignments are drawn for randomization inference, and new sections on rank
  deficiency and on how randomization inference and the jackknife are computed quickly.
- The Examples page has new examples on cohort ATTs with and without policies and on the
  aggregate ATT across aggregation options, and explains when the parallel trends plots
  are valid.
- The `edgecase` documentation states that edge case standard errors are generally biased
  with panel data.

## 0.10.0

This version changes how the estimates are computed and aggregated, so results differ
from those of 0.9.6 in the cases listed under "Changes to estimates". The documentation
site describes the current procedure in detail.

### `didint()` returns a `DiDIntResult`

- `didint()` now returns a `DiDIntResult` instead of a `DataFrame`. Displaying it prints a
  summary of the specification and the estimates, and its fields hold the estimates as
  tables: `agg` (the aggregate ATT, or the ATT of each policy and the pooled ATT), `sub`
  (the sub-aggregate ATTs), `att_st` (the ATT of each treated state in each period) and
  `specs` (the specification).
- `coef`, `stderror` and `coefnames` return the estimates, their standard errors and
  their labels as vectors.
- **To update existing code:** `DataFrame(didint(...))` returns the table that earlier
  versions returned, with the same column names.
- The Stata and R wrappers (`wrapper = "stata"` or `"r"`) still receive that table.

### Changes to estimates

- **ATT for each treated state and period first.** An ATT is now estimated for every
  treated state in every period from its treatment time on, and every sub-aggregate ATT is
  a weighted mean of those. The aggregate ATT is a weighted mean of the sub-aggregate ATTs.
  Previously each sub-aggregate ATT came from a regression that pooled long differences.
  - `agg = "sgt"` estimates and standard errors are unchanged.
  - `agg = "simple"` estimates are unchanged with `treated_weight = "population"`; its
    standard errors change for groups with more than one treated state.
  - `agg = "cohort"`, `"state"` and `"time"` estimates change in general.
- **New `treated_weight` argument**, with default `"treated"`: an ATT is weighted within
  its sub-aggregate by the treated state's observations in that period. `"population"`
  gives the previous weighting (the observations of that period and of the period before
  treatment).
- **Integrated long differences** (Karim & Webb 2026, eqs. 46-47). Under `ccc = "int"`
  with covariates, long differences are evaluated at the treated state's covariate means,
  which changes the estimates. Estimates under the other `ccc` options, and without
  covariates, are unaffected.
- **Common adoption is handled like staggered adoption**, as the case of a single
  treatment cohort. The data is no longer collapsed into one pre-treatment and one
  post-treatment period: long differences are taken from the period immediately before
  treatment, an ATT is estimated for each post-treatment period, and every `agg` option is
  available. All common adoption results change.
- **Bug fix:** with staggered adoption, the long differences that treated states
  contribute to other treatment cohorts were computed for the wrong periods. This affected
  estimates with `notyet = true` and all randomization inference p-values.

### New features

- `agg = "calendar"`: sub-aggregate ATTs by period.
- **Policies.** New arguments `pvar` and `treated_policies` give the policy of each
  treated state, and new aggregations `"policy"`, `"policy_gt"`, `"policy_cohort"`,
  `"policy_calendar"` and `"policy_time"` report an ATT for each policy (`att_p`).
  `policy_aggregation = true` adds a pooled ATT across policies (`att_pool`), weighted as
  set by `policy_weighting`.
- **Exact randomization inference.** When no more than `nperm` alternative treatment
  assignments exist, all of them are used.
- **Kernel-smoothed randomization inference p-values** (Racine & MacKinnon 2007) when
  `ri_kernel_cutoff` or fewer permutations are used (default 99). Set `ri_kernel_cutoff`
  to `nothing`, `false` or `0` to turn this off.
- **`edgecase` standard errors** now apply to any ATT of a treated state and period that
  has a single control state, whatever the `agg` option (including `"time"`), and account
  for the covariate terms under `ccc = "int"`.

### Changes to inference

- The randomization inference p-value is now (1 + number of placebo estimates at least as
  large in absolute value as the estimate) / (number of permutations + 1). Previously it
  was the share of placebo estimates strictly larger than the estimate. Ties count against
  rejecting, with a small tolerance for rounding.
- Permutations are drawn by a faster method and from a random number
  generator that only depends on `seed`. Randomization inference p-values for a given
  `seed` therefore differ from earlier versions, and when a `seed` is given `didint()`
  no longer changes the global random number generator.
- Under `agg = "state"` and `"sgt"`, each treated state is represented by the same
  randomly drawn state in all of its periods within a permutation.
- A jackknife standard error is reported for an estimate only if it involves at least two
  treated states and two control states.
- HC2, HC3 and HC4 standard errors of the ATT of a single treated state and period are
  `NaN` (the treated state has leverage one).

### Removed

- `agg = "none"`: every `agg` option reports the aggregate ATT in `agg_att`.
- The `verbose` argument: the randomization inference no longer prints its progress.

### Other

- The jackknife and the randomization inference are computed for all deletions and
  permutations at once, and the long differences are built from lookups, which makes
  `didint()` several times faster.
- Bug fixes: `truejack = true` with `agg = "time"` no longer errors; string covariates
  with exactly two categories are handled correctly; `edgecase = true` with `ccc = "add"`
  is switched off with a warning.

### Bug fixes that can change estimates

These affect particular kinds of data; results for other data are unchanged by them.

- **Covariates measured at the state-period level.** A covariate that is constant within
  every state-period cell should have no effect, but under `ccc = "hom"`, `"state"`,
  `"time"` and `"add"` it could change the estimates substantially (rounding noise left
  by the within-cell demeaning was being fitted). Such covariates now have no effect.
- **Categorical covariates under `ccc = "int"`.** When the reference category of a
  categorical covariate does not occur in a state-period cell, that cell's dummy variables
  add up to one. They were all kept, which made the estimates depend on the level of the
  outcome. One of them is now dropped in that cell.
- **Treated states with a treatment time outside the data.** A state treated at or before
  the first date of the data (or of `start_date`) was silently used as a control. Its
  observations are now dropped, with a warning. A state treated after the last date is
  used as a control, as before, now with a warning; previously a treatment time shortly
  after the last date could be counted as occurring in the last period.
- **Automatic period length.** For data spaced several years apart (for example every
  five or ten years) the detected period could be one year too long. Specifying `freq` and
  `freq_multiplier` was not affected.
- **Randomization inference with incomplete data.** The randomization inference could run
  although a treated state was not observed in a period that it needs under alternative
  assignments. Its p-values are now `missing` in that case, with a warning.

### Other bug fixes

- `hc = "hc4"` no longer errors under `weighting = "both"` or `"diff"`.
- Listing a treated state more than once, or a `gvar` column that is not constant within a
  state, is now an error instead of silently changing the estimates.
- `gvar` works with a `Date` time column, and with rows whose state is missing.
- Numbers given as floats are accepted for `hc`, `freq_multiplier`, `start_date` and
  `end_date`; `date_format` is not case sensitive and an unrecognized format is an error.
- `didint_plot(event = true)` returns its rows sorted by `ccc` and by period relative to
  treatment.
- `didint_plot()` accepts a single treatment time for several treated states, a single
  treated state, and covariates given as symbols.
- A jackknife deletion that removes every treated state of a sub-aggregate ATT now gives a
  warning.
- The kernel-smoothed p-value falls back to the unsmoothed one when the placebo estimates
  are equal up to rounding.
