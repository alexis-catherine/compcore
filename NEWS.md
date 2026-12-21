# compcore 0.0.0.9002

* New `comp_vc_summary()` gives the usual basis-free summaries of an
  ilr-scale genetic and residual covariance in one call: the trace
  heritability `h2_trace` (the genetic share of the total variance of the
  composition), its range over log-contrasts, the leading genetic
  direction g_max, pairwise log-ratio heritabilities
  and genetic correlations, and, given a mean, proportion-scale
  heritabilities and genetic correlations. Its documentation explains how
  to put a genetic covariance fitted per unit of a relationship matrix on
  the scale of the sample.
* `comp_replace_zeros()` gains `below_delta = FALSE`. With `TRUE`, values
  below `delta` count as zeros, so `delta` acts as a detection limit for
  estimated proportions, such as deconvolution output, that have a floor
  of tiny values instead of exact zeros. Its help page and section 7 of
  the primer say when to use it.

# compcore 0.0.0.9001

* Unusual inputs now give a clear error or a correct answer instead of a
  silent NaN, Inf or wrong value:
  * `check_composition()` stops on infinite values, on no rows, on
    duplicated part names, and on all-zero rows (naming them, before any
    advice to replace zeros). Filled-in names for unnamed parts no longer
    clash with existing names. Rows whose sum overflows are still closed.
  * `comp_replace_zeros()` requires `delta` to be one number between 0 and
    1, warns when a part is zero in every row and when `delta` is above an
    observed value in the row, and lists at most ten parts in its message.
  * New `check_logratio_variance()` stops when every row has the same
    composition or when two parts are proportional to each other, so a
    model is not fitted to a log-ratio with zero variance.
  * `comp_ilr_inv()` checks the length of `Z` and no longer overflows for
    large coordinates. `comp_ilr_basis()` requires a whole number `D`.
  * `parse_logratios()` stops on duplicated part names.
  * `comp_to_proportion()` checks the sizes of `mu`, `VA` and `VR`, and
    stops unless `VA` and `VR` are finite, symmetric and positive
    semi-definite. Before, a matrix that was not positive semi-definite
    gave heritabilities outside [0, 1] and correlations beyond 1 in size.
    Heritabilities with zero phenotypic variance are NA with a warning,
    rather than Inf or NaN, here and in `logratio_summaries()` and
    `coord_summaries()`; genetic correlations with a zero variance are NA.

# compcore 0.0.0.9000

* First version. Transforms, zero replacement, checks and proportion-scale
  back-transformation moved from compQG master 4494f15, with the
  `compositions::ilrBase()` row-name fix and the zero-delta documentation.
* compQG's internal helpers are exported under the names compQG already
  uses, as experimental: `closure()`, `clr()`, `ilr_jacobian()`,
  `variation_matrix()`, `parse_logratios()`, `logratio_summaries()`,
  `coord_summaries()`, `contrast_summaries()`, `pair_index()`,
  `contrast_labels()`, `match_basis()`, `check_composition()`,
  `check_basis()` and `fixed_effect_cov()`. Calls from compQG work
  unchanged. Attaching compcore after compositions masks
  `compositions::clr()`.
* `comp_to_proportion()` gains `seed`. Without it, results are the same as
  in compQG for the same `set.seed()`.
