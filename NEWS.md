# compcore 0.0.0.9000

* First version. Transforms, zero replacement, checks and proportion-scale
  back-transformation moved from compQG master 4494f15, with the
  `compositions::ilrBase()` row-name fix and the zero-delta documentation.
* `comp_closure()`, `comp_clr()`, `comp_ilr_jacobian()`,
  `comp_variation_matrix()`, `comp_parse_logratios()`,
  `comp_logratio_summaries()`, `comp_coord_summaries()`,
  `pair_index()`, `contrast_labels()`, `match_basis()`,
  `check_composition()`, `check_basis()` and
  `fixed_effect_cov()` are exported, as experimental. The last six keep the names compQG
  already uses for its internal versions.
* `comp_to_proportion()` gains `seed`; the exact method no longer uses or
  changes the session's random numbers.
