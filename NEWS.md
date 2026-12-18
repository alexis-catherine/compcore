# compcore 0.0.0.9000

* `check_composition()` (and so every transform) now stops with a clear
  message on infinite values, rows whose sum overflows, zero rows of input
  and duplicated part names, instead of returning `NaN` or ambiguous
  labels. `comp_replace_zeros()` checks that `delta` is one number in
  (0, 1); before, `delta = 0` left zeros in place and a negative `delta`
  gave negative proportions. `comp_ilr_inv()` stops when `Z` does not
  have one value per basis column, instead of recycling. Valid input
  gives the same results as before.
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
