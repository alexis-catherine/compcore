#' compcore: log-ratio transforms and summaries for compositional traits
#'
#' Building blocks for compositional traits, shared by the compQG (animal
#' models) and qtl2comp (QTL mapping with R/qtl2) packages.
#'
#' The main functions: [comp_replace_zeros()] replaces zeros before any
#' log-ratio is taken; [comp_ilr()], [comp_ilr_inv()], [comp_ilr_basis()]
#' and [comp_sbp_basis()] move between proportions and isometric log-ratio
#' (ilr) coordinates; [variation_matrix()], [logratio_summaries()] and
#' [comp_vc_summary()] give basis-free summaries of ilr-scale covariance
#' matrices; [comp_to_proportion()] maps them back to the proportion scale.
#'
#' @section Articles:
#' * `vignette("compcore")`: get started.
#' * `vignette("compositional-primer", package = "compcore")`: closure,
#'   log-ratios, ilr coordinates, bases and zeros.
#'
#' @keywords internal
"_PACKAGE"
