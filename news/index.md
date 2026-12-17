# Changelog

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
