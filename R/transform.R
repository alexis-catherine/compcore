# Transforms between proportions and ilr coordinates. A composition is an
# n x D matrix, closed to sum to 1; a basis is a D x (D-1) matrix with
# orthonormal columns that sum to zero.

#' Orthonormal ilr basis
#'
#' Builds the pivot (Hron et al.) basis, in which coordinate `j` contrasts
#' part `j` with parts `j+1, ..., D`. Any other orthonormal basis of the same
#' space is a rotation of this one; pass `rotation` to get it.
#'
#' Heritabilities and genetic correlations of individual ilr coordinates
#' depend on the basis. Log-ratio and proportion-scale summaries do not.
#'
#' @param D Number of parts (at least 2).
#' @param rotation Optional `(D-1) x (D-1)` orthogonal matrix. The returned
#'   basis is `pivot %*% rotation`.
#' @param parts Optional part names, used as row names.
#' @return A `D x (D-1)` matrix.
#' @family composition tools
#' @export
#' @examples
#' Psi <- comp_ilr_basis(4)
#' round(crossprod(Psi), 10)   # identity: columns are orthonormal
#' colSums(Psi)                # zero: columns are contrasts
comp_ilr_basis <- function(D, rotation = NULL, parts = NULL) {
  if (!is.numeric(D) || length(D) != 1 || is.na(D) || D < 2 ||
      D != round(D)) {
    stop("`D` must be a single whole number, at least 2.", call. = FALSE)
  }
  Psi <- matrix(0, D, D - 1)
  for (j in seq_len(D - 1)) {
    r <- D - j
    Psi[j, j] <- sqrt(r / (r + 1))
    Psi[(j + 1):D, j] <- -1 / sqrt(r * (r + 1))
  }
  if (!is.null(rotation)) {
    rotation <- as.matrix(rotation)
    if (!all(dim(rotation) == D - 1) ||
        !isTRUE(all.equal(crossprod(rotation), diag(D - 1),
                          check.attributes = FALSE))) {
      stop("`rotation` must be a (D-1) x (D-1) orthogonal matrix.", call. = FALSE)
    }
    Psi <- Psi %*% rotation
  }
  rownames(Psi) <- parts
  colnames(Psi) <- paste0("z", seq_len(D - 1))
  attr(Psi, "contrasts") <- contrast_labels(Psi)
  Psi
}

#' Balance basis from a sequential binary partition
#'
#' Builds an ilr basis whose coordinates are "balances": each one contrasts
#' one group of parts with another, such as myeloid against lymphoid cells,
#' then neutrophils against monocytes within the myeloid group. Use it when
#' each coordinate should answer a question you care about. Then a
#' heritability or QTL effect of each coordinate is one of that particular
#' split.
#'
#' The partition is a matrix with one row per part and one column per split.
#' In each column, `1` marks the parts in the first group, `-1` those in the
#' second, and `0` the parts not involved in that split. The splits must be
#' nested: each split divides one group made by an earlier split, until
#' every part stands alone. With `D` parts there are `D - 1` splits.
#'
#' Balance `j` is
#' `sqrt(r s / (r + s)) * log(g(first group) / g(second group))`, where `g()`
#' is the geometric mean and `r` and `s` are the group sizes.
#'
#' @param partition Matrix of `1`, `-1` and `0`, with one row per part
#'   (rows named after the parts) and `D - 1` columns.
#' @return A `D x (D-1)` basis, like [comp_ilr_basis()], with the contrast
#'   each coordinate represents in `attr(basis, "contrasts")`.
#' @seealso `vignette("compcore")`.
#' @family composition tools
#' @export
#' @examples
#' partition <- cbind(
#'   myeloid_vs_lymphoid = c(neut = 1, mono = 1, eos = 1, lymph = -1),
#'   neut_vs_mono_eos    = c(1, -1, -1, 0),
#'   mono_vs_eos         = c(0, 1, -1, 0))
#' rownames(partition) <- c("neut", "mono", "eos", "lymph")
#' basis <- comp_sbp_basis(partition)
#' attr(basis, "contrasts")
comp_sbp_basis <- function(partition) {
  partition <- as.matrix(partition)
  D <- nrow(partition)
  if (D < 2 || ncol(partition) != D - 1 ||
      !all(partition %in% c(-1, 0, 1))) {
    stop("`partition` must have one row per part, one column fewer than ",
         "rows, and contain only 1, -1 and 0.", call. = FALSE)
  }
  if (is.null(rownames(partition))) {
    stop("Name the rows of `partition` after the parts.", call. = FALSE)
  }
  basis <- matrix(0, D, D - 1, dimnames = list(rownames(partition), NULL))
  for (j in seq_len(D - 1)) {
    pos <- partition[, j] == 1
    neg <- partition[, j] == -1
    r <- sum(pos); s <- sum(neg)
    if (r == 0 || s == 0) {
      stop("Split ", j, " needs at least one part on each side.", call. = FALSE)
    }
    basis[pos, j] <- sqrt(s / (r * (r + s)))
    basis[neg, j] <- -sqrt(r / (s * (r + s)))
  }
  colnames(basis) <- paste0("z", seq_len(D - 1))
  ok <- isTRUE(all.equal(crossprod(basis), diag(D - 1),
                         check.attributes = FALSE))
  if (!ok) {
    stop("The splits in `partition` are not nested.", call. = FALSE)
  }
  attr(basis, "contrasts") <- contrast_labels(basis)
  basis
}

#' Isometric log-ratio transform and its inverse
#'
#' `comp_ilr()` maps proportions to ilr coordinates; `comp_ilr_inv()` maps them back.
#' The basis is stored as the `"basis"` attribute of the result of `comp_ilr()`,
#' so `comp_ilr_inv(comp_ilr(Y))` needs no extra arguments.
#'
#' @param Y Matrix or data frame of parts (proportions, percentages or
#'   counts), one row per individual and one column per part. Each row is
#'   rescaled to sum to 1; a warning reports the range of the row sums when
#'   that changes anything. Zeros are not allowed (see [comp_replace_zeros()]).
#' @param basis A basis from [comp_ilr_basis()]. Defaults to the pivot basis.
#'   If its rows are named, they are matched to the columns of `Y` by name,
#'   and names that do not match are an error. Row names 1, 2, ... (as
#'   from `compositions::ilrBase()`) count as no names.
#' @return `comp_ilr()`: an `n x (D-1)` matrix with attribute `"basis"`.
#'   `comp_ilr_inv()`: an `n x D` matrix of proportions.
#' @references
#' Egozcue JJ, Pawlowsky-Glahn V, Mateu-Figueras G, Barcelo-Vidal C (2003).
#' Isometric logratio transformations for compositional data analysis.
#' Mathematical Geology 35:279-300. \doi{10.1023/A:1023818214614}
#' @seealso `vignette("compcore")`.
#' @family composition tools
#' @export
#' @examples
#' Y <- rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8))
#' Z <- comp_ilr(Y)
#' Z
#' comp_ilr_inv(Z)
comp_ilr <- function(Y, basis = NULL) {
  # Unnamed parts get names p1, p2, ...; a named basis is then used by
  # position, as there are no part names to match it to.
  named <- !is.null(colnames(Y))
  Y <- check_composition(Y)
  if (is.null(basis)) basis <- comp_ilr_basis(ncol(Y), parts = colnames(Y))
  check_basis(basis, ncol(Y))
  basis <- match_basis(basis, if (named) colnames(Y))
  Z <- clr(Y) %*% basis
  colnames(Z) <- colnames(basis)
  attr(Z, "basis") <- basis
  Z
}

#' @rdname comp_ilr
#' @param Z Matrix (or vector, for one individual) of ilr coordinates.
#' @export
comp_ilr_inv <- function(Z, basis = attr(Z, "basis")) {
  if (is.null(basis)) {
    stop("No basis supplied, and `Z` has no \"basis\" attribute.", call. = FALSE)
  }
  k <- ncol(basis)
  if (length(Z) %% k != 0) {
    stop("`Z` has ", length(Z), " values, which is not a multiple of the ",
         k, " coordinates in `basis`.", call. = FALSE)
  }
  Z <- matrix(as.numeric(Z), ncol = k)
  # Subtracting each row's largest log value before exp() leaves the
  # closed result unchanged and keeps exp() from overflowing.
  L <- Z %*% t(basis)
  Y <- closure(exp(L - apply(L, 1, max)))
  colnames(Y) <- rownames(basis)
  Y
}

#' Replace zeros in a composition
#'
#' Two methods are available.
#'
#' * `"multiplicative"` (Martin-Fernandez et al. 2003): each zero becomes
#'   `delta`, and the non-zero parts in that row are shrunk so the row still
#'   sums to 1. Ratios among the non-zero parts are unchanged, and rows
#'   without zeros are left alone.
#' * `"squeeze"` (Smithson and Verkuilen 2006, the "lemon squeezer"): every
#'   row, with or without zeros, is moved slightly toward the equal
#'   composition, `y' = (y (N - 1) + 1/D) / N`, where `N` is the number of
#'   rows and `D` the number of parts. For two parts this is exactly their
#'   `(y (N - 1) + 1/2) / N`. It needs no tuning value, but it changes the
#'   ratios among non-zero parts, and the amount of change depends on how
#'   many rows are in `Y`, so the same individual gets a different value if
#'   the data set grows. Apply it once to the full data set.
#'
#' Either choice affects log-ratios that involve the replaced parts, so it is
#' worth checking that conclusions are stable across methods and values of
#' `delta`.
#'
#' For count data, a `delta` near 0.65 divided by a typical row's total
#' count places zeros just below one observed count (Martin-Fernandez et al.
#' 2003); much smaller values inflate log-ratio variance and lower
#' heritability estimates. The squeeze places zeros at `1 / (D N)` whatever
#' the counts, so in large data sets it behaves like a very small `delta`.
#' Zeros in estimated proportions, such as those from cell-type
#' deconvolution, reflect estimation error rather than a missing count, so
#' that rule of thumb does not carry over; check a grid of `delta` instead.
#'
#' @section Near-zeros and `below_delta`: Estimated proportions often have
#'   no exact zeros but many values far below anything the method can
#'   resolve: BayesPrism, for example, returns values near `1e-6` for cell
#'   types it finds absent. Literal replacement leaves these alone, so they
#'   become extreme log-ratios that can dominate a scan or a heritability
#'   estimate. With `below_delta = TRUE`, every value below `delta`
#'   (after each row is closed to sum to 1) is treated as a zero and set to
#'   `delta`, and the other parts are rescaled, keeping their ratios, so the
#'   row sums to 1. `delta`
#'   acts as a detection limit. In deconvolved cell-type proportions this
#'   choice can move a QTL peak a long way (in one mouse liver data set,
#'   from `-log10 p` near 4 to above 7) while other loci do not move. Use
#'   it when a method's output has a floor of
#'   tiny values, choose `delta` near the smallest proportion you believe,
#'   and report results under both settings, keeping loci that hold under
#'   both apart from those that do not.
#'
#' Multiplicative replacement works one row at a time, so it gives the
#' same result whether data are subset before or after. The squeeze does
#' not: apply it once, to the full data set, before any subsetting.
#'
#' Two warnings point at choices worth revisiting. A part that is zero in
#' every row becomes the same value everywhere, so log-ratios against it
#' only measure the other part; it is usually better dropped. And a
#' `delta` above the smallest observed value in a row puts a zero above
#' an observation.
#'
#' @param Y Matrix or data frame of parts (proportions, percentages or
#'   counts). Each row is first rescaled to sum to 1, with a warning when
#'   that changes anything. Rows that are all zero are an error.
#' @param delta Replacement value on the proportion scale, for
#'   `method = "multiplicative"`: a single number between 0 and 1.
#' @param method `"multiplicative"` or `"squeeze"`.
#' @param below_delta If `TRUE`, values below `delta` are replaced as
#'   zeros are, with `method = "multiplicative"`. See the section on
#'   near-zeros.
#' @return A matrix of proportions with no zeros.
#' @references
#' Martin-Fernandez JA, Barcelo-Vidal C, Pawlowsky-Glahn V (2003). Dealing
#' with zeros and missing values in compositional data sets using
#' nonparametric imputation. Mathematical Geology 35:253-278.
#' \doi{10.1023/A:1023866030544}
#'
#' Smithson M, Verkuilen J (2006). A better lemon squeezer?
#' Maximum-likelihood regression with beta-distributed dependent variables.
#' Psychological Methods 11:54-71. \doi{10.1037/1082-989X.11.1.54}
#' @seealso `vignette("compcore")`.
#' @family composition tools
#' @export
#' @examples
#' Y <- rbind(c(0.6, 0.4, 0), c(0.2, 0.3, 0.5))
#' comp_replace_zeros(Y, delta = 1e-3)
#' comp_replace_zeros(Y, method = "squeeze")
#' # deconvolution output with a floor of tiny values
#' Y2 <- rbind(c(0.6, 0.399999, 1e-6), c(0.2, 0.3, 0.5))
#' comp_replace_zeros(Y2, delta = 1e-3, below_delta = TRUE)
comp_replace_zeros <- function(Y, delta = 1e-3,
                          method = c("multiplicative", "squeeze"),
                          below_delta = FALSE) {
  method <- match.arg(method)
  if (method == "multiplicative" &&
      (!is.numeric(delta) || length(delta) != 1 || is.na(delta) ||
       delta <= 0 || delta >= 1)) {
    stop("`delta` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!isTRUE(below_delta) && !isFALSE(below_delta)) {
    stop("`below_delta` must be TRUE or FALSE.", call. = FALSE)
  }
  if (below_delta && method != "multiplicative") {
    stop("`below_delta = TRUE` needs `method = \"multiplicative\"`.",
         call. = FALSE)
  }
  Y <- check_composition(Y, allow_zeros = TRUE)
  # With below_delta, values below delta (after closure) count as zeros.
  is_zero <- if (below_delta) Y < delta else Y == 0
  counts <- colSums(is_zero)
  if (any(is_zero)) {
    shown <- utils::head(which(counts > 0), 10)
    more <- sum(counts > 0) - length(shown)
    message("Replacing ", sum(is_zero),
            if (below_delta) " values below `delta`" else " zeros", " in ",
            sum(rowSums(is_zero) > 0), " rows (",
            paste(names(counts)[shown], counts[shown], sep = ": ",
                  collapse = ", "),
            if (more > 0) paste0(", and ", more, " more parts"), ").")
  }
  always_zero <- names(counts)[counts == nrow(Y)]
  if (nrow(Y) > 1 && length(always_zero)) {
    warning(if (below_delta) "Below `delta` in every row: " else
              "Zero in every row: ", paste(always_zero, collapse = ", "),
            ". After replacement these parts are the same small value in ",
            "every row, so log-ratios against them only measure the other ",
            "part. Consider dropping them.", call. = FALSE)
  }

  if (method == "squeeze") {
    N <- nrow(Y)
    if (N < 2) {
      stop("`method = \"squeeze\"` needs at least two rows, because the ",
           "amount of squeezing depends on the number of rows.", call. = FALSE)
    }
    # A weighted average of each row and the equal composition (1/D each),
    # with weight 1/N on the equal composition. Rows still sum to 1.
    return(Y * (N - 1) / N + 1 / (ncol(Y) * N))
  }

  n_zero <- rowSums(is_zero)
  if (any(delta * n_zero >= 1)) {
    stop("`delta` is too large: delta times the number of ",
         if (below_delta) "values below it" else "zeros",
         " in a row must be below 1.", call. = FALSE)
  }
  smallest <- apply(Y, 1, function(y) if (any(y > 0)) min(y[y > 0]) else NA)
  above <- if (below_delta) integer(0) else
    which(n_zero > 0 & smallest < delta)
  if (length(above)) {
    warning("`delta` (", signif(delta, 3), ") is larger than the smallest ",
            "non-zero value in ", length(above), " row(s) (as low as ",
            signif(min(smallest[above]), 3), "), so a zero would end up ",
            "above an observed value. Consider a smaller `delta`.",
            call. = FALSE)
  }
  for (i in which(n_zero > 0)) {
    z <- is_zero[i, ]
    # The parts kept are scaled to fill what the replaced ones leave; with
    # below_delta they no longer sum to 1 on their own.
    keep_sum <- if (below_delta) sum(Y[i, !z]) else 1
    Y[i, !z] <- Y[i, !z] * (1 - delta * sum(z)) / keep_sum
    Y[i, z] <- delta
  }
  Y
}

#' Closure and centred log-ratio
#'
#' `closure()` rescales each row to sum to 1. `clr()` gives the
#' centred log-ratio of each row, `log(y) - mean(log(y))`. Neither checks
#' its input; use [comp_ilr()] for checked transforms.
#'
#' These are experimental: their names and arguments may change.
#'
#' @param X,Y Numeric matrix with one row per individual. `Y` must be
#'   strictly positive.
#' @return A matrix of the same size.
#' @family composition tools
#' @export
#' @examples
#' Y <- closure(rbind(c(5, 3, 2), c(1, 1, 8)))
#' Y
#' rowSums(clr(Y))   # zero
closure <- function(X) X / rowSums(X)

#' @rdname closure
#' @export
clr <- function(Y) {
  L <- log(Y)
  L - rowMeans(L)
}

#' Jacobian of the inverse ilr transform
#'
#' The `D x (D-1)` matrix `(diag(y) - y y') Psi`, the derivative of
#' [comp_ilr_inv()] at composition `y`. It maps ilr-scale covariances to
#' first order on the proportion scale, and its expectation over the
#' phenotypic distribution gives the exact map in [comp_to_proportion()].
#'
#' This is experimental: its name and arguments may change.
#'
#' @param y A composition: a vector of proportions summing to 1.
#' @param basis The `D x (D-1)` ilr basis.
#' @return A `D x (D-1)` matrix.
#' @family composition tools
#' @export
#' @examples
#' B <- comp_ilr_basis(3)
#' ilr_jacobian(c(0.5, 0.3, 0.2), B)
ilr_jacobian <- function(y, basis) (diag(y) - tcrossprod(y)) %*% basis

#' Variation matrix
#'
#' The `D x D` matrix with `T[i, j] = Var(log(y_i / y_j))`, computed from a
#' covariance matrix `V` of ilr coordinates. It does not depend on the basis,
#' so the ratio of two variation matrices, such as additive genetic over
#' phenotypic, gives the heritability of every pairwise log-ratio.
#'
#' This is experimental: its name and arguments may change.
#'
#' @param V A `(D-1) x (D-1)` covariance matrix on the ilr scale.
#' @param basis The basis `V` is expressed in.
#' @return A symmetric `D x D` matrix with zero diagonal, named after the
#'   rows of `basis`.
#' @family composition tools
#' @export
#' @examples
#' B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
#' variation_matrix(diag(2), B)
variation_matrix <- function(V, basis) {
  C <- basis %*% V %*% t(basis)
  d <- diag(C)
  outer(d, d, "+") - 2 * C
}

#' Basis helpers
#'
#' `pair_index()` lists all pairs of parts `i < j` as a two-column
#' matrix, the order used for pairwise log-ratios. `contrast_labels()`
#' describes each basis column as `"a+b / c"` when it is a balance (equal
#' weights within each side) and as `"zj"` otherwise.
#' `match_basis()` puts the rows of a named basis in the order of
#' `parts`; names that do not match are an error, and a basis without row
#' names, or with row names `1, ..., D` as from `compositions::ilrBase()`,
#' is used by position.
#'
#' These are experimental: their names and arguments may change.
#'
#' @param D Number of parts.
#' @param basis A `D x (D-1)` ilr basis.
#' @param parts Part names, or `NULL`.
#' @return `pair_index()`: an integer matrix with two columns.
#'   `contrast_labels()`: a character vector, one label per column.
#'   `match_basis()`: the basis, reordered, with its `"contrasts"`
#'   attribute kept.
#' @family composition tools
#' @export
#' @examples
#' pair_index(3)
#' B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
#' contrast_labels(B)
#' match_basis(B, c("c", "a", "b"))
pair_index <- function(D) t(utils::combn(D, 2))

#' @rdname pair_index
#' @export
contrast_labels <- function(basis) {
  parts <- rownames(basis)
  if (is.null(parts)) parts <- paste0("p", seq_len(nrow(basis)))
  vapply(seq_len(ncol(basis)), function(j) {
    b <- basis[, j]
    pos <- b > 1e-12
    neg <- b < -1e-12
    is_balance <- diff(range(b[pos])) < 1e-9 && diff(range(b[neg])) < 1e-9
    if (!is_balance) return(paste0("z", j))
    paste0(paste(parts[pos], collapse = "+"), " / ",
           paste(parts[neg], collapse = "+"))
  }, character(1))
}

# Names that do not match are an error, since using the rows in the order
# given would attach each contrast to the wrong parts.
#' @rdname pair_index
#' @export
match_basis <- function(basis, parts) {
  rows <- rownames(basis)
  if (is.null(rows) || is.null(parts) || identical(rows, parts)) {
    return(basis)
  }
  # Row names 1, 2, ..., D, as from compositions::ilrBase(), are positions,
  # not part names, unless the parts themselves are called that.
  if (identical(rows, as.character(seq_len(nrow(basis)))) &&
      !setequal(rows, parts)) {
    return(basis)
  }
  extra <- setdiff(rownames(basis), parts)
  missing <- setdiff(parts, rownames(basis))
  if (length(extra) || length(missing) || anyDuplicated(rownames(basis))) {
    q <- function(x) paste0('"', x, '"', collapse = ", ")
    stop("Basis row names do not match the parts: ",
         if (length(extra)) paste(q(extra), if (length(extra) == 1)
           "matches no part" else "match no part"),
         if (length(extra) && length(missing)) "; ",
         if (length(missing)) paste(q(missing), if (length(missing) == 1)
           "has no basis row" else "have no basis row"),
         if (!length(extra) && !length(missing)) "duplicated row names",
         ".", call. = FALSE)
  }
  lab <- attr(basis, "contrasts")
  basis <- basis[parts, , drop = FALSE]
  attr(basis, "contrasts") <- if (is.null(lab)) contrast_labels(basis) else lab
  basis
}
