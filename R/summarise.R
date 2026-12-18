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
#'   "fat+prot/lcts")`. Spaces are ignored.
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
  labels <- gsub("\\s+", "", logratios)
  if (anyDuplicated(labels)) {
    stop("`logratios` has duplicates.", call. = FALSE)
  }
  W <- matrix(0, length(parts), length(labels),
              dimnames = list(parts, labels))
  for (j in seq_along(labels)) {
    W[, j] <- logratio_weights(labels[j], parts)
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
  sides <- strsplit(x, "/", fixed = TRUE)[[1]]
  if (length(sides) != 2 || any(sides == "")) {
    stop("Write each log-ratio as \"numerator/denominator\", for example ",
         '"fat/water" or "fat+prot/lcts"; got "', x, '".', call. = FALSE)
  }
  num <- strsplit(sides[1], "+", fixed = TRUE)[[1]]
  den <- strsplit(sides[2], "+", fixed = TRUE)[[1]]
  unknown <- setdiff(c(num, den), parts)
  if (length(unknown)) {
    stop("Unknown part(s) in `logratios`: ",
         paste(unknown, collapse = ", "), ". The parts are ",
         paste(parts, collapse = ", "), ".", call. = FALSE)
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
