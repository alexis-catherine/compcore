# Changelog

## compcore 0.0.0.9002

- New
  [`comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.md)
  gives the usual basis-free summaries of an ilr-scale genetic and
  residual covariance in one call: the trace heritability `h2_trace`
  (the genetic share of the total variance of the composition), its
  range over log-contrasts, the leading genetic direction g_max,
  pairwise log-ratio heritabilities and genetic correlations, and, given
  a mean, proportion-scale heritabilities and genetic correlations. Its
  documentation explains how to put a genetic covariance fitted per unit
  of a relationship matrix on the scale of the sample.
- [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md)
  gains `below_delta = FALSE`. With `TRUE`, values below `delta` count
  as zeros, so `delta` acts as a detection limit for estimated
  proportions, such as deconvolution output, that have a floor of tiny
  values instead of exact zeros. Its help page and section 7 of the
  primer say when to use it.

## compcore 0.0.0.9001

- Unusual inputs now give a clear error or a correct answer instead of a
  silent NaN, Inf or wrong value:
  - [`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
    stops on infinite values, on no rows, on duplicated part names, and
    on all-zero rows (naming them, before any advice to replace zeros).
    Filled-in names for unnamed parts no longer clash with existing
    names. Rows whose sum overflows are still closed.
  - [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md)
    requires `delta` to be one number between 0 and 1, warns when a part
    is zero in every row and when `delta` is above an observed value in
    the row, and lists at most ten parts in its message.
  - New
    [`check_logratio_variance()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
    stops when every row has the same composition or when two parts are
    proportional to each other, so a model is not fitted to a log-ratio
    with zero variance.
  - [`comp_ilr_inv()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
    checks the length of `Z` and no longer overflows for large
    coordinates.
    [`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md)
    requires a whole number `D`.
  - [`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md)
    stops on duplicated part names.
  - [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
    checks the sizes of `mu`, `VA` and `VR`, and stops unless `VA` and
    `VR` are finite, symmetric and positive semi-definite. Before, a
    matrix that was not positive semi-definite gave heritabilities
    outside \[0, 1\] and correlations beyond 1 in size. Heritabilities
    with zero phenotypic variance are NA with a warning, rather than Inf
    or NaN, here and in
    [`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md)
    and
    [`coord_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md);
    genetic correlations with a zero variance are NA.

## compcore 0.0.0.9000

- First version. Transforms, zero replacement, checks and
  proportion-scale back-transformation moved from compQG master 4494f15,
  with the
  [`compositions::ilrBase()`](https://rdrr.io/pkg/compositions/man/ilrBase.html)
  row-name fix and the zero-delta documentation.
- compQG’s internal helpers are exported under the names compQG already
  uses, as experimental:
  [`closure()`](https://alexisgarretson.com/compcore/reference/closure.md),
  [`clr()`](https://alexisgarretson.com/compcore/reference/closure.md),
  [`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
  [`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md),
  [`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md),
  [`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md),
  [`coord_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md),
  [`contrast_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md),
  [`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
  [`contrast_labels()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
  [`match_basis()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
  [`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md),
  [`check_basis()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
  and
  [`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md).
  Calls from compQG work unchanged. Attaching compcore after
  compositions masks
  [`compositions::clr()`](https://rdrr.io/pkg/compositions/man/clr.html).
- [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
  gains `seed`. Without it, results are the same as in compQG for the
  same [`set.seed()`](https://rdrr.io/r/base/Random.html).
