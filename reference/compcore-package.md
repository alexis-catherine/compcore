# compcore: log-ratio transforms and summaries for compositional traits

Building blocks for compositional traits, shared by the compQG (animal
models) and qtl2comp (QTL mapping with R/qtl2) packages.

## Details

The main functions:
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md)
replaces zeros before any log-ratio is taken;
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_ilr_inv()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md)
and
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md)
move between proportions and isometric log-ratio (ilr) coordinates;
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md),
[`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md)
and
[`comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.md)
give basis-free summaries of ilr-scale covariance matrices;
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
maps them back to the proportion scale.

## Articles

- [`vignette("compcore")`](https://alexisgarretson.com/compcore/articles/compcore.md):
  get started.

- [`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.md):
  closure, log-ratios, ilr coordinates, bases and zeros.

## See also

Useful links:

- <https://alexisgarretson.com/compcore/>

- <https://github.com/alexis-catherine/compcore>

- Report bugs at <https://github.com/alexis-catherine/compcore/issues>

## Author

**Maintainer**: Alexis Garretson <alexis.garretson@genetics.utah.edu>
([ORCID](https://orcid.org/0000-0002-7260-0131))

Authors:

- Alexis Garretson <alexis.garretson@genetics.utah.edu>
  ([ORCID](https://orcid.org/0000-0002-7260-0131))

- Aaron Quinlan ([ORCID](https://orcid.org/0000-0003-1756-0859))
  \[contributor\]
