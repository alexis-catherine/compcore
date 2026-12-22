# Summaries of ilr-scale covariance matrices: back on the proportion scale,
# and for named log-ratios and coordinates.

#' Covariances on the proportion scale
#'
#' Maps ilr-scale covariance matrices to heritabilities and genetic
#' correlations of the proportions themselves.
#'
#' * `"exact"`: `V_A,y = E[J] V_A,z E[J]'`, where `J` is the Jacobian of the
#'   inverse ilr transform ([ilr_jacobian()]) and the expectation is
#'   over the phenotypic distribution, by Monte Carlo. `V_P,y` is the
#'   variance of the proportions around their expected value given the fixed
#'   effects.
#' * `"delta"`: the Jacobian evaluated at the centre only. Fast, but can be
#'   far off for rare parts or large variances.
#'
#' Both are invariant to the choice of ilr basis.
#'
#' When the model has fixed effects, give `mu` as a matrix with one row per
#' individual. The `"exact"` method then averages over those rows, that is,
#' over the covariate values in the data, and `"delta"` uses their mean.
#' `fixed_variance` decides whether variance explained by the fixed
#' effects counts as phenotypic variance. `"exclude"` (default) gives the
#' conditional heritability, `V_A / (V_A + V_R)`. `"include"` adds the
#' variance of the fixed-effect predictions across records to the
#' denominator. The two agree when there are no covariates.
#'
#' Proportion-scale covariance matrices have rows summing to zero, so
#' negative genetic correlations between proportions are partly forced by
#' closure. Log-ratio summaries ([logratio_summaries()]) do not have
#' this problem.
#'
#' @param mu Mean on the ilr scale: a vector of length `D-1`, or a matrix
#'   with `D-1` columns and one row per individual.
#' @param VA,VR Additive genetic and residual covariance matrices on the
#'   ilr scale. Add any other random-effect variances to `VR`.
#' @param basis The basis that `mu`, `VA` and `VR` are expressed in.
#' @param method `"exact"` or `"delta"`.
#' @param n_mc Monte Carlo sample size for `"exact"`.
#' @param fixed_variance `"exclude"` or `"include"`; see Details.
#' @param seed Random seed for `"exact"`. With a seed, the session's
#'   random numbers are left unchanged and the seed is stored in the result.
#'   With `NULL`, `"exact"` draws from the session's random number stream,
#'   so call [set.seed()] first for a result you can reproduce.
#' @return A list with `VA` and `VP` (proportion-scale covariance
#'   matrices), `h2`, `rG`, `mean` (mean composition), `J` (the mean
#'   Jacobian) and, when given, `seed`.
#' @family composition tools
#' @export
#' @examples
#' B <- comp_ilr_basis(4, parts = c("a", "b", "c", "d"))
#' mu <- as.numeric(comp_ilr(rbind(c(0.5, 0.3, 0.195, 0.005)), B))
#' VA <- diag(0.5, 3)
#' VR <- diag(0.5, 3)
#' comp_to_proportion(mu, VA, VR, B, "exact", n_mc = 1e4, seed = 1)$h2
#' comp_to_proportion(mu, VA, VR, B, "delta")$h2
comp_to_proportion <- function(mu, VA, VR, basis,
                               method = c("exact", "delta"), n_mc = 1e5,
                               fixed_variance = c("exclude", "include"),
                               seed = NULL) {
  method <- match.arg(method)
  fixed_variance <- match.arg(fixed_variance)
  check_basis(basis, nrow(basis))
  k <- ncol(basis)
  check_sizes(mu, VA, VR, k)
  VP <- VA + VR
  if (method == "delta") {
    centre <- if (is.matrix(mu)) colMeans(mu) else mu
    Ey <- drop(comp_ilr_inv(centre, basis))
    J <- ilr_jacobian(Ey, basis)
    EJ <- J
    VAy <- J %*% VA %*% t(J)
    VF <- if (fixed_variance == "include") fixed_effect_cov(mu, k) else 0
    VPy <- J %*% (VP + VF) %*% t(J)
  } else {
    if (!is.null(seed)) withr::local_seed(seed)
    # Expected ilr value of each simulated individual: the single mean, or
    # rows drawn at random from the matrix of fixed-effect predictions.
    M <- if (is.matrix(mu)) {
      mu[sample.int(nrow(mu), n_mc, replace = TRUE), , drop = FALSE]
    } else {
      matrix(mu, n_mc, k, byrow = TRUE)
    }
    # Two independent phenotypes for each simulated individual. Half the
    # mean squared difference within a pair estimates the variance around
    # the individual's expected value, free of fixed-effect variance.
    Y1 <- comp_ilr_inv(M + MASS::mvrnorm(n_mc, rep(0, k), VP), basis)
    Y2 <- comp_ilr_inv(M + MASS::mvrnorm(n_mc, rep(0, k), VP), basis)
    Ey <- (colMeans(Y1) + colMeans(Y2)) / 2
    # E[J] = (diag(E[y]) - E[y y']) Psi
    Eyy <- (crossprod(Y1) + crossprod(Y2)) / (2 * n_mc)
    EJ <- (diag(Ey) - Eyy) %*% basis
    VAy <- EJ %*% VA %*% t(EJ)
    VPy <- if (fixed_variance == "exclude") {
      crossprod(Y1 - Y2) / (2 * n_mc)   # within-record variance only
    } else {
      stats::cov(rbind(Y1, Y2))         # everything, fixed effects included
    }
  }
  parts <- rownames(basis)
  dimnames(VAy) <- dimnames(VPy) <- list(parts, parts)
  out <- list(VA = VAy, VP = VPy, h2 = variance_ratio(diag(VAy), diag(VPy)),
              rG = safe_cor(VAy), mean = Ey, J = EJ)
  if (!is.null(seed)) out$seed <- seed
  out
}

#' Named log-ratios as clr weights
#'
#' Parses log-ratios written as `"num/den"` or `"a+b/c"` into a matrix of
#' clr weights. A `+` takes a geometric mean, so `"a+b/c"` is
#' `log(g(a, b) / c)`: weight `1/r` on each of the `r` numerator parts and
#' `-1/s` on each of the `s` denominator parts.
#'
#' A log-contrast `c' clr(y)` equals `(B' c)' z` for ilr coordinates `z` in
#' basis `B`, so `crossprod(basis, W)` gives weights on the coordinates.
#'
#' This is experimental: its name and arguments may change.
#'
#' @param logratios Character vector such as `c("fat/water",
#'   "fat+prot/lcts")`. Spaces around part names are ignored. Part names
#'   may themselves contain spaces, `+` or `/`, as in
#'   `"CD4+ + CD8+ / B cell"`.
#' @param parts Part names.
#' @return A `D x m` matrix with rows named after `parts` and columns after
#'   the log-ratios; each column sums to zero.
#' @family log-ratio summaries
#' @export
#' @examples
#' parse_logratios(c("fat/water", "fat+prot / lcts"),
#'                      c("fat", "prot", "lcts", "water"))
parse_logratios <- function(logratios, parts) {
  if (!is.character(logratios) || length(logratios) == 0 || anyNA(logratios)) {
    stop("`logratios` must be a character vector such as ",
         'c("fat/water", "prot/water").', call. = FALSE)
  }
  if (anyDuplicated(parts)) {
    stop("`parts` has duplicated names: ",
         paste(unique(parts[duplicated(parts)]), collapse = ", "), ".",
         call. = FALSE)
  }
  labels <- decode_parts(encode_parts(logratios, parts), parts)
  if (anyDuplicated(labels)) {
    stop("`logratios` has duplicates.", call. = FALSE)
  }
  W <- matrix(0, length(parts), length(labels),
              dimnames = list(parts, labels))
  for (j in seq_along(labels)) {
    W[, j] <- logratio_weights(logratios[j], parts)
  }
  W
}

#' Heritability and genetic correlation of log-ratios
#'
#' `logratio_summaries()` gives the heritability of each log-ratio in
#' `weights` (from [parse_logratios()]) and the genetic correlation of
#' each pair. These do not depend on the basis. `coord_summaries()`
#' does the same for the ilr coordinates themselves, labelled by the
#' contrast each represents; those depend on the basis, so use a basis from
#' [comp_sbp_basis()] chosen for its meaning.
#'
#' Row names follow `h2_logratio[a/b]` and `rG_logratio[a/b ~ c/d]` (or
#' `h2_coord[...]`, `rG_coord[...]`).
#'
#' These are experimental: their names and arguments may change.
#'
#' @param VA,VP Additive genetic and phenotypic covariance matrices on the
#'   ilr scale.
#' @param basis The basis they are expressed in.
#' @param weights Clr weights from [parse_logratios()], one column per
#'   log-ratio.
#' @param skip_h2 Names of heritability rows to leave out, for example ones
#'   already reported elsewhere.
#' @return A named numeric vector.
#' @family log-ratio summaries
#' @export
#' @examples
#' B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
#' VA <- matrix(c(0.4, 0.1, 0.1, 0.3), 2)
#' VP <- VA + diag(0.5, 2)
#' W <- parse_logratios(c("a/b", "a+b/c"), rownames(B))
#' logratio_summaries(VA, VP, B, W)
logratio_summaries <- function(VA, VP, basis, weights, skip_h2 = NULL) {
  W <- crossprod(basis, weights)
  contrast_summaries(VA, VP, W, colnames(weights), "logratio", skip_h2)
}

#' @rdname logratio_summaries
#' @export
coord_summaries <- function(VA, VP, basis) {
  lab <- attr(basis, "contrasts")
  if (is.null(lab)) lab <- contrast_labels(basis)
  contrast_summaries(VA, VP, diag(ncol(basis)), lab, "coord")
}

#' Summaries of a genetic and residual covariance of a composition
#'
#' The usual basis-free summaries of ilr-scale genetic (`VA`) and residual
#' (`VR`) covariance matrices, such as those from a multivariate mixed
#' model of the ilr coordinates:
#'
#' * `h2_trace`: the trace heritability, `tr(VA) / tr(VA + VR)`. The trace
#'   of an ilr-scale covariance matrix is the sum of the clr variances, the
#'   total (Aitchison) variance of the composition, so `h2_trace` is the
#'   share of that total that is genetic. It is one number for the whole
#'   composition rather than the heritability of any one log-ratio, and it
#'   always lies between `h2_min` and `h2_max`. Every orthonormal basis
#'   gives the same value. (compQG's "total heritability" is a different
#'   quantity, direct plus maternal genetic variance.)
#' * `h2_min`, `h2_max`: the range of heritability over all log-contrasts,
#'   the eigenvalues of `VP^-1 VA` with `VP = VA + VR`.
#' * `gmax_share` and `gmax[part]`: the share of `tr(VA)` on g_max, the
#'   leading genetic direction, and g_max as clr loadings, signed so that
#'   the largest loading is positive (or to agree with `gmax_ref`).
#' * `h2_logratio[a/b]` and `rG_logratio[a/b ~ c/d]`: heritability of every
#'   pairwise log-ratio and the genetic correlations among them, from
#'   [logratio_summaries()].
#' * With `mu`, `h2_prop[part]` and `rG_prop[a/b]`: heritability and
#'   genetic correlation of the proportions themselves, from
#'   [comp_to_proportion()]. Negative `rG_prop` are partly forced by
#'   closure; the log-ratio summaries are free of that.
#'
#' The names follow those of compQG, so tables from the two line up.
#'
#' @section Scale of `VA`: A heritability needs `VA` on the scale of the
#'   genetic variance among the individuals measured. Mixed models
#'   parameterise it per unit of a relationship matrix `A`, so the genetic
#'   variance in the sample is `VA` times the mean of `diag(A)` minus the
#'   mean of the off-diagonal of `A`. With a pedigree the second mean is
#'   often near zero, but with a marker-based kinship it can be large. For
#'   example, qtl2comp's `est_comp_vc()` uses `A = 2K` with qtl2's kinship
#'   `K`, as [qtl2::est_herit()] does, and its `summary()` method applies
#'   this factor: about 1 in BXD strains, 1.75 in the CC, 0.9 in the DO and
#'   0.4 to 0.5 in an F2.
#'
#' These summaries are experimental: their names and arguments may change.
#'
#' @param VA,VR Genetic and residual covariance matrices on the ilr scale,
#'   in `basis`. Add any other random-effect variances to `VR`.
#' @param basis The basis they are expressed in; its row names name the
#'   parts.
#' @param mu Optional mean on the ilr scale (a vector, or a matrix with one
#'   row per individual) for the proportion-scale summaries.
#' @param method,n_mc,seed Passed to [comp_to_proportion()] when `mu` is
#'   given.
#' @param gmax_ref Optional clr loadings; `gmax` is signed to agree with
#'   them, to compare directions across fits.
#' @return A named numeric vector.
#' @family log-ratio summaries
#' @export
#' @examples
#' B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
#' VA <- matrix(c(0.4, 0.1, 0.1, 0.3), 2)
#' VR <- diag(0.5, 2)
#' comp_vc_summary(VA, VR, B)
#' # with the proportion scale
#' mu <- as.numeric(comp_ilr(rbind(c(0.6, 0.3, 0.1)), B))
#' comp_vc_summary(VA, VR, B, mu = mu, n_mc = 1e4, seed = 1)
comp_vc_summary <- function(VA, VR, basis, mu = NULL,
                            method = c("exact", "delta"), n_mc = 1e5,
                            seed = NULL, gmax_ref = NULL) {
  method <- match.arg(method)
  check_basis(basis, nrow(basis))
  k <- ncol(basis)
  D <- nrow(basis)
  for (nm in c("VA", "VR")) {
    V <- get(nm)
    if (!is.matrix(V) || !all(dim(V) == k)) {
      stop("`", nm, "` must be a ", k, " x ", k, " matrix, one row and ",
           "column per ilr coordinate of `basis`.", call. = FALSE)
    }
    check_covariance(V, nm)
  }
  parts <- rownames(basis)
  if (is.null(parts)) parts <- paste0("p", seq_len(D))
  VP <- VA + VR
  h2_trace <- variance_ratio(sum(diag(VA)), sum(diag(VP)))
  ev <- Re(eigen(solve(VP, VA), only.values = TRUE)$values)
  eg <- eigen(VA, symmetric = TRUE)
  gmax <- drop(basis %*% eg$vectors[, 1])
  flip <- if (is.null(gmax_ref)) {
    gmax[which.max(abs(gmax))] < 0
  } else {
    sum(gmax * gmax_ref) < 0
  }
  if (flip) gmax <- -gmax
  names(gmax) <- paste0("gmax[", parts, "]")
  pr <- pair_index(D)
  W <- matrix(0, D, nrow(pr), dimnames = list(parts, paste0(
    parts[pr[, 1]], "/", parts[pr[, 2]])))
  W[cbind(pr[, 1], seq_len(nrow(pr)))] <- 1
  W[cbind(pr[, 2], seq_len(nrow(pr)))] <- -1
  lr <- logratio_summaries(VA, VP, basis, W)
  prop <- NULL
  if (!is.null(mu)) {
    bt <- comp_to_proportion(mu, VA, VR, basis, method, n_mc, seed = seed)
    h2_prop <- stats::setNames(bt$h2, paste0("h2_prop[", parts, "]"))
    rG_prop <- stats::setNames(bt$rG[pr], paste0("rG_prop[", parts[pr[, 1]],
                                                 "/", parts[pr[, 2]], "]"))
    prop <- c(h2_prop, rG_prop)
  }
  c(h2_trace = h2_trace, h2_min = min(ev), h2_max = max(ev),
    gmax_share = if (sum(eg$values) > 0) eg$values[1] / sum(eg$values) else NA,
    gmax, lr, prop)
}

#' Covariance of fixed-effect predictions
#'
#' The covariance, across records, of the fixed-effect predictions on the
#' ilr scale (divided by the number of records). It is zero when every
#' record has the same mean. [comp_to_proportion()] adds it to the
#' phenotypic variance when `fixed_variance = "include"`.
#'
#' This is experimental: its name and arguments may change.
#'
#' @param mu A vector of length `k`, or a matrix with `k` columns and one
#'   row per record.
#' @param k Number of ilr coordinates.
#' @return A `k x k` matrix.
#' @family composition tools
#' @export
#' @examples
#' fixed_effect_cov(rbind(c(0, 1), c(1, 1), c(2, 1)), 2)
fixed_effect_cov <- function(mu, k) {
  if (!is.matrix(mu) || nrow(mu) < 2) return(matrix(0, k, k))
  M <- sweep(mu, 2, colMeans(mu))
  crossprod(M) / nrow(mu)
}

#' @rdname logratio_summaries
#' @param W Weights of log-contrasts on the ilr coordinates, one column each.
#' @param labels Labels for the columns of `W`.
#' @param what Word used in the row names, such as `"logratio"`.
#' @export
contrast_summaries <- function(VA, VP, W, labels, what, skip_h2 = NULL) {
  GA <- crossprod(W, VA %*% W)
  GP <- crossprod(W, VP %*% W)
  h2 <- variance_ratio(diag(GA), diag(GP))
  names(h2) <- paste0("h2_", what, "[", labels, "]")
  h2 <- h2[!names(h2) %in% skip_h2]
  m <- ncol(W)
  if (m < 2) return(h2)
  pr <- pair_index(m)
  rG <- safe_cor(GA)[pr]
  names(rG) <- paste0("rG_", what, "[", labels[pr[, 1]], " ~ ",
                      labels[pr[, 2]], "]")
  c(h2, rG)
}

# ---- internal helpers

# Clr weights of one log-ratio label such as "fat+prot/lcts".
logratio_weights <- function(x, parts) {
  sides <- strsplit(encode_parts(x, parts), "/", fixed = TRUE)[[1]]
  if (length(sides) != 2 || any(sides == "")) {
    stop("Write each log-ratio as \"numerator/denominator\", for example ",
         '"fat/water" or "fat+prot/lcts"; got "', x, '".', call. = FALSE)
  }
  num <- decode_parts(strsplit(sides[1], "+", fixed = TRUE)[[1]], parts)
  den <- decode_parts(strsplit(sides[2], "+", fixed = TRUE)[[1]], parts)
  unknown <- setdiff(c(num, den), parts)
  if (length(unknown)) {
    # A "+" left inside a name means a joining "+" was read as part of it.
    hint <- if (any(grepl("+", unknown, fixed = TRUE))) {
      ' Put spaces around each "+" that joins parts, as in "CD4 + CD8".'
    }
    stop("Unknown part(s) in `logratios`: ",
         paste(unknown, collapse = ", "), ". The parts are ",
         paste(parts, collapse = ", "), ".", hint, call. = FALSE)
  }
  if (length(intersect(num, den)) || anyDuplicated(c(num, den))) {
    stop('Each part may appear only once in a log-ratio; got "', x, '".',
         call. = FALSE)
  }
  w <- stats::setNames(numeric(length(parts)), parts)
  w[num] <- 1 / length(num)
  w[den] <- -1 / length(den)
  w
}

# Part names can contain the characters that log-ratios are split on, as in
# "CD4+" or "B cell". encode_parts() swaps each name for one private-use
# character (longest name first, so "CD4+" is found before "CD4") and then
# drops spaces; decode_parts() puts the names back.
encode_parts <- function(x, parts) {
  keys <- intToUtf8(0xE000 + seq_along(parts), multiple = TRUE)
  for (i in order(nchar(parts), decreasing = TRUE)) {
    x <- gsub(parts[i], keys[i], x, fixed = TRUE)
  }
  gsub("\\s+", "", x)
}

decode_parts <- function(x, parts) {
  keys <- intToUtf8(0xE000 + seq_along(parts), multiple = TRUE)
  for (i in seq_along(parts)) {
    x <- gsub(keys[i], parts[i], x, fixed = TRUE)
  }
  x
}

# Ratios of variances, such as heritabilities. A denominator that is zero,
# or too small to tell from rounding error, gives NA with a warning
# instead of Inf or NaN.
variance_ratio <- function(num, den) {
  tiny <- !is.finite(den) | den <= 0 |
    den <= 1e-12 * max(c(0, den[is.finite(den)]))
  out <- num / den
  out[tiny] <- NA
  if (any(tiny)) {
    warning("Phenotypic variance is zero, or too small to compute, for ",
            sum(tiny), " of ", length(den), " entries; their ",
            "heritability is NA. This happens when a part is almost always ",
            "absent or almost always the whole.", call. = FALSE)
  }
  out
}

# Correlation matrix from a covariance matrix, with NA (and no warning
# from cov2cor) for entries whose variance is zero.
safe_cor <- function(V) {
  sd <- sqrt(pmax(diag(V), 0))
  R <- V / outer(sd, sd)
  R[sd == 0, ] <- NA
  R[, sd == 0] <- NA
  diag(R)[sd > 0] <- 1
  R
}

# mu, VA and VR must match the k coordinates of the basis.
check_sizes <- function(mu, VA, VR, k) {
  mu_ok <- if (is.matrix(mu)) ncol(mu) == k else length(mu) == k
  if (!mu_ok) {
    stop("`mu` must have ", k, " values (or ", k, " columns), one per ilr ",
         "coordinate of `basis`.", call. = FALSE)
  }
  for (nm in c("VA", "VR")) {
    V <- get(nm)
    if (!is.matrix(V) || !all(dim(V) == k)) {
      stop("`", nm, "` must be a ", k, " x ", k, " matrix, one row and ",
           "column per ilr coordinate of `basis`.", call. = FALSE)
    }
    check_covariance(V, nm)
  }
  invisible(TRUE)
}

# A covariance matrix must be finite, symmetric and positive semi-definite.
# Otherwise heritabilities can fall outside [0, 1] and correlations beyond
# +-1. Eigenvalues down to -1e-8 times the largest count as rounding.
check_covariance <- function(V, nm) {
  if (any(!is.finite(V))) {
    stop("`", nm, "` contains missing or infinite values.", call. = FALSE)
  }
  if (!isSymmetric(unname(V), tol = 1e-8)) {
    stop("`", nm, "` is not symmetric.", call. = FALSE)
  }
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(abs(ev))) {
    stop("`", nm, "` is not positive semi-definite (smallest eigenvalue ",
         signif(min(ev), 3), "), so it is not a covariance matrix.",
         call. = FALSE)
  }
  invisible(TRUE)
}
