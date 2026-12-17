# compcore 0.0.0.9000

* First version. Transforms, zero replacement, checks and proportion-scale
  back-transformation moved from compQG master 4494f15, with the
  `compositions::ilrBase()` row-name fix and the zero-delta documentation.
* `comp_closure()`, `comp_clr()`, `comp_ilr_jacobian()`,
  `comp_variation_matrix()`, `comp_parse_logratios()`,
  `comp_logratio_summaries()`, `comp_coord_summaries()`,
  `comp_pair_index()`, `comp_contrast_labels()`, `comp_match_basis()`,
  `comp_check_composition()`, `comp_check_basis()` and
  `comp_fixed_effect_cov()` are exported, as experimental. compQG calls them
  under these names in place of its internal versions.
* `comp_to_proportion()` gains `seed`; the exact method no longer uses or
  changes the session's random numbers.
