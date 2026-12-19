# Package index

## Transforms

Between proportions, centred log-ratios and ilr coordinates.

- [`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
  [`comp_ilr_inv()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
  : Isometric log-ratio transform and its inverse
- [`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md)
  : Orthonormal ilr basis
- [`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md)
  : Balance basis from a sequential binary partition
- [`closure()`](https://alexisgarretson.com/compcore/reference/closure.md)
  [`clr()`](https://alexisgarretson.com/compcore/reference/closure.md) :
  Closure and centred log-ratio
- [`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md)
  : Jacobian of the inverse ilr transform

## Zeros and checks

- [`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md)
  : Replace zeros in a composition
- [`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
  [`check_logratio_variance()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
  [`check_basis()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
  : Check a composition or a basis

## Summaries of covariance matrices

Heritabilities and genetic correlations of log-ratios, coordinates and
proportions from ilr-scale covariance matrices.

- [`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)
  : Variation matrix
- [`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md)
  : Named log-ratios as clr weights
- [`comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.md)
  : Summaries of a genetic and residual covariance of a composition
- [`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md)
  [`coord_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md)
  [`contrast_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md)
  : Heritability and genetic correlation of log-ratios
- [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
  : Covariances on the proportion scale
- [`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md)
  : Covariance of fixed-effect predictions

## Helpers

- [`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md)
  [`contrast_labels()`](https://alexisgarretson.com/compcore/reference/pair_index.md)
  [`match_basis()`](https://alexisgarretson.com/compcore/reference/pair_index.md)
  : Basis helpers
