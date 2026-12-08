# Examples

The examples below use the `merit.csv` dataset included in the package's test suite
(`test/data/merit.csv`). It contains individual-level survey data on college attendance
(`coll`), state identifiers (`state`), survey year (`year`), and demographic covariates
(`male`, `asian`, `black`). The dataset covers U.S. states over the period 1989–2000 and
is used to study the effect of merit scholarships on college attendance. Each state is a
region in the terminology of **DiDInt.jl**, so the `state` column is passed as the `region`
argument.

```@example didint
using DiDInt, CSV, DataFrames

merit = CSV.read(joinpath(@__DIR__, "../../test/data/merit.csv"), DataFrame);
first(merit, 5)
```

---

## Staggered Adoption

This example illustrates a staggered adoption setting in which ten regions adopted
merit-aid programmes at different points between 1991 and 2000.

### Running `didint()`

```@example didint
# Note that treated_regions & the state column in the merit data could alternatively
# be string vectors, here they just happen to be numeric codes instead of state names
treated_regions = [34, 57, 58, 59, 61, 64, 71, 72, 85, 88];
treated_times  = [2000, 1998, 1993, 1997, 1999, 1996, 1991, 1998, 1997, 2000];

result = didint(
    "coll", "state", "year", merit;
    treatment_times = treated_times,
    treated_regions = treated_regions,
    seed       = 1234,
    ccc        = "region",
    covariates = [:male, :asian, :black],
    agg        = "cohort",
    nperm      = 399
)
```

`didint()` returns a `DiDIntResult`. Displaying it, as above, prints a summary of the
specification, the aggregate ATT, and the sub-aggregate ATTs (here, one per treatment
time). Jackknife standard errors are `missing` for cohorts with a single treated region
(see the [Jackknife](@ref) section).

### Working with the results

The estimates are stored as tables in the fields of the result. The aggregate ATT with
its standard errors and p-values:

```@example didint
result.agg
```

The sub-aggregate ATTs, with the weight of each in the aggregate ATT:

```@example didint
result.sub
```

The ATT for each treated region in each period from its treatment time on, which is what
every other estimate is computed from:

```@example didint
first(result.att_st, 5)
```

The estimates and standard errors are also available as vectors:

```@example didint
coef(result), stderror(result), stderror(result; type = :jackknife)
```

```@example didint
coefnames(result; level = :sub), coef(result; level = :sub)
```

Finally, every result can be collected in a single wide table with `DataFrame(result)`
(the same table is passed to the Stata and R wrappers), and a result can be written
straight to a file, for example with `CSV.write("results.csv", result)`:

```@example didint
names(DataFrame(result))
```

### Other aggregations

The `agg` argument controls how the ATTs for each treated region and period are grouped
into sub-aggregate ATTs (see the [Aggregation](@ref) section). For example, `agg = "time"`
groups them by the number of periods since treatment:

```@example didint
result_time = didint(
    "coll", "state", "year", merit;
    treatment_times = treated_times,
    treated_regions = treated_regions,
    seed       = 1234,
    ccc        = "region",
    covariates = [:male, :asian, :black],
    agg        = "time",
    nperm      = 399
);

result_time.sub
```

### Running `didint_plot()`

`didint_plot()` prepares the data for parallel trends plots and event study plots, and
returns them as a `DiDIntPlot`. One call prepares the data for every kind of plot:

```@example didint
plot_data = didint_plot(
    "coll", "state", "year", merit;
    treatment_times = treated_times,
    treated_regions = treated_regions,
    covariates = ["asian", "black", "male"]
)
```

With a [Makie](https://docs.makie.org) backend loaded, `plot(plot_data; plot_type = ...)`
draws each of these: the [Plotting Examples](@ref) page shows every plot, and the
[Plotting with `didint_plot()`](@ref) section gives the formulas behind them. The data of
each kind of plot are in the table of the same name. The `plot_type` argument of
`didint_plot()` selects the kinds to prepare, and `ccc` the options.

#### Conditional parallel trends data

The `conditional` table has the mean outcome of each region and period, residualised by
the covariates as each `ccc` option other than `"int"` specifies (`lambda`), and the number
of observations behind it (`n`). `"none"` is the option without covariates.

```@example didint
plot_data.conditional[1:4, :]
```

How the series of a treated region changes over time relative to the series of its
controls is exactly the comparison that `didint()` bases its estimates on under these
options. The *level* of a series rests on a convention (the adjusted means are evaluated
at covariates equal to zero), but another choice of covariate values would shift the
series together and leave their parallelism unaffected.

The `conditional2` table has those changes themselves: for each treated region
(`treated_region`), the change in `lambda` of that region and of each of its control regions
(`region`) since the period before its treatment (`base_period`).

```@example didint
plot_data.conditional2[1:4, :]
```

#### Integrated parallel trends data

Under `ccc = "int"` another choice of covariate values would change each point of a
series by its own amount, so the levels cannot be compared. The `integrated` table
therefore has, for each treated region (`treated_region_covars`), the change in the
predicted outcome since the previous period (`delta`) of that region and of each of its
control regions (`region`), with every region evaluated at the covariate means of
`treated_region_covars`. `treat_period` is the period in which that treated region is first
treated, and `n` the number of observations of `region` in the two periods.

```@example didint
plot_data.integrated[1:4, :]
```

The `integrated2` table has the same changes measured from the period before the treated
region's treatment (`base_period`). In both tables the control regions are the never-treated
regions; `notyet = true` adds the regions of later cohorts while they are not yet treated.

#### Event study data

The `event` table has the treated-region means by period relative to treatment, with
standard errors and confidence interval bounds.

```@example didint
plot_data.event[1:4, :]
```

The `ccc` column indicates which model was used (`"hom"`, `"time"`, `"region"`, `"add"`,
`"int"`, or `"none"` for no covariates), and `time_since_treatment = 0` marks the
treatment period; negative values are pre-treatment and positive values are
post-treatment.

---

## Separate ATTs by Policy

When treated regions adopt different policies, the policy aggregation options report an
ATT for each policy. The merit data does not record different types of merit-aid
programmes, so purely for illustration the ten treated regions are split here into two
made-up policy types, `"A"` and `"B"`, using the `treated_policies` argument (the `pvar`
argument can be used instead when the policy is stored in a column of the data).

```@example didint
treated_policies = ["A", "A", "B", "A", "B", "A", "B", "B", "A", "B"];

result_policy = didint(
    "coll", "state", "year", merit;
    treatment_times  = treated_times,
    treated_regions  = treated_regions,
    treated_policies = treated_policies,
    seed       = 1234,
    ccc        = "region",
    covariates = [:male, :asian, :black],
    agg        = "policy",
    combine_policies = true,
    nperm      = 399
)
```

Setting `combine_policies = true` also reports the pooled ATT across policies, here
weighting the two policies equally (the `policy_weight` column).
See the [Policies](@ref) section for the other policy aggregation options and for the
weighting of policies in the pooled ATT.

### Cohort ATTs With and Without Policies

`agg = "cohort"` reports one ATT per treatment time and ignores the policies, whereas
`agg = "policy_cohort"` reports one ATT per treatment time *within each policy*. With the
made-up policies above, the two treated regions of the 1998 cohort have different policies,
as do the two treated regions of the 2000 cohort; the two regions of the 1997 cohort both
have policy `"A"`, and every other cohort consists of a single region.

Under `agg = "cohort"` there are seven cohort ATTs, whether or not policies are given:

```@example didint
result_cohort = didint(
    "coll", "state", "year", merit;
    treatment_times  = treated_times,
    treated_regions  = treated_regions,
    treated_policies = treated_policies,
    seed       = 1234,
    ccc        = "region",
    covariates = [:male, :asian, :black],
    agg        = "cohort",
    nperm      = 399
);

select(result_cohort.sub, :treatment_time, :att, :se, :jknife_se, :weight)
```

Under `agg = "policy_cohort"` the cohorts are formed within each policy:

```@example didint
result_policy_cohort = didint(
    "coll", "state", "year", merit;
    treatment_times  = treated_times,
    treated_regions  = treated_regions,
    treated_policies = treated_policies,
    seed       = 1234,
    ccc        = "region",
    covariates = [:male, :asian, :black],
    agg        = "policy_cohort",
    nperm      = 399
)
```

Comparing the two sets of results:

- The 1998 and 2000 cohorts, which contain both policies, are each split in two: one ATT
  for the region with policy `"A"` and one for the region with policy `"B"`. Each of these
  is now based on a single treated region, so it has no jackknife standard error. The
  split can matter: the 2000 cohort has an ATT of about -0.025 as a whole, which is made
  up of about -0.046 under policy `"A"` and 0.070 under policy `"B"`.
- The cohorts that contain a single policy (1991, 1993, 1996, 1997 and 1999) appear once,
  under that policy, with the same ATT and standard errors as under `agg = "cohort"`.
  Their randomization inference p-values differ slightly, because for the policy
  aggregation options a region's policy is reassigned together with its treatment time.
- The `weight` column now gives the weight of each cohort ATT *within its policy*, and the
  ATT of each policy (the first table of the output) is the weighted mean of the cohort
  ATTs of that policy. There is no single aggregate ATT; setting
  `combine_policies = true` adds the pooled ATT across policies, as in the example above.

---

## The Aggregate ATT Across Aggregation Options

With the default weighting (`weighting = "both"`), and also with `weighting = "att"`, the
aggregate ATT does not depend on the `agg` option (see the
[Aggregate ATT Equivalency](@ref) section). Running the staggered adoption example above
with every (non-policy) `agg` option and the default weighting:

```@example didint
aggs = ["cohort", "simple", "region", "sgt", "time", "calendar"]

results = [didint(
    "coll", "state", "year", merit;
    treatment_times = treated_times,
    treated_regions = treated_regions,
    seed       = 1234,
    ccc        = "region",
    covariates = [:male, :asian, :black],
    agg        = agg,
    nperm      = 399
) for agg in aggs]

# The aggregate ATT and its inference, one row per agg option
aggregate(result) = result.agg[1, :]
DataFrame(
    agg         = aggs,
    agg_att     = [aggregate(result).att for result in results],
    se          = [aggregate(result).se for result in results],
    pval        = [aggregate(result).pval for result in results],
    jknife_se   = [aggregate(result).jknife_se for result in results],
    jknife_pval = [aggregate(result).jknife_pval for result in results],
    ri_pval     = [aggregate(result).ri_pval for result in results]
)
```

The aggregate ATT (`agg_att`) is identical in every row. Its HC standard error and p-value
(`se`, `pval`) differ, as they are computed from the spread of the sub-aggregate ATTs of
each option. The jackknife standard error and p-value do not differ: each removal of a region
recomputes the same aggregate ATT, whatever the grouping. Neither does the randomization
inference p-value, except under `"region"` and `"sgt"`, whose randomization inference draws
an additional stand-in region for each treated region (see the
[Randomization Inference](@ref) section).

---

## Common Adoption

When every treated region is treated at the same time, `didint()` is called in the same
way, but the ATT comes from a single regression of the first-stage estimates on region
effects, period effects and a treatment indicator, which compares the periods from
treatment on with all the pre-treatment periods (see
[Estimation Under Common Adoption](@ref)). The result is the aggregate ATT alone: there
are no sub-aggregate ATTs, and the `agg` argument is ignored unless it is a policy
aggregation, which gives an ATT for each policy. This example keeps the two regions that
adopted merit-aid programmes in 1998 along with the never-treated regions. A single
treatment time applies to every treated region.

```@example didint
merit_common = filter(
    row -> row.state ∈ [57, 72] || !(row.state ∈ treated_regions),
    merit
);

result_common = didint(
    "coll", "state", "year", merit_common;
    treated_regions = [57, 72],
    treatment_times = 1998,
    seed       = 1234,
    ccc        = "hom",
    covariates = [:male, :asian, :black],
    nperm      = 399
)
```

The `sub` and `att_st` tables of the result are empty, and `result_common.specs.adoption`
is `"common"`.

### Trying a different CCC assumption

The `ccc` argument controls the assumption made about how covariate effects vary across
regions and time. Swapping `ccc = "hom"` for any of `"time"`, `"region"`, `"add"`, or
`"int"` changes whether covariate effects are allowed to vary by time, by region,
additively by both, or interactively by both, respectively. For example:

```@example didint
result_common_int = didint(
    "coll", "state", "year", merit_common;
    treated_regions = [57, 72],
    treatment_times = 1998,
    seed       = 1234,
    ccc        = "int",
    covariates = [:male, :asian, :black],
    nperm      = 399
);

result_common_int.agg
```

---

## A Single Control Region

This example compares two treated regions (region `71`, treated in 1991, and region `58`,
treated in 1993) against a single untreated control region (region `73`). With
`agg = "sgt"`, an ATT is reported for each treated region in each period from its
treatment time onwards. With only one control region, the usual standard error of each of
these ATTs cannot be computed; setting `edgecase = true` recovers it from the first-stage
estimates instead.

```@example didint
merit_trio = filter(row -> row.state ∈ [58, 71, 73], merit);

result_trio = didint(
    "coll", "state", "year", merit_trio;
    treated_regions = [71, 58],
    treatment_times = [1991, 1993],
    seed       = 1234,
    ccc        = "hom",
    covariates = [:male, :asian, :black],
    agg        = "sgt",
    edgecase   = true
);

select(result_trio.sub, :region, :t, :att, :se)
```

No p-value accompanies these standard errors, as the regression behind each ATT has no
residual degrees of freedom. With a single control region there is also nothing for the
jackknife to compute and only five alternative treatment assignments for the randomization
inference, so `didint()` issues warnings to that effect. For more information on these
standard errors, including a caveat for panel data, see the section
[Computation of Edge Case Standard Errors](@ref) on the "Details" page of the documentation site.

Under common adoption the edge case only arises with one treated region, one control
region, one period before treatment and one from treatment on: with more periods the
single regression that gives the ATT has residual degrees of freedom, and `edgecase`
changes nothing.

See the [Functions](@ref) for function syntax and the [Under the Hood](@ref) page for more details.
