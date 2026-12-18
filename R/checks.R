# Input checks. Every exported function runs its inputs through them so
# that errors are caught early, with a message that says how to fix the
# problem. They are exported so that compQG and qtl2comp check inputs the
# same way.

#' Check a composition or a basis
#'
#' `check_composition()` returns `Y` as a numeric matrix with rows
#' summing to 1, or stops with a message that says how to fix the problem.
#' Rows summing to 100 are read as percentages, with a message; other rows
#' that do not sum to 1 are rescaled, with a warning that gives the range
#' of row sums. Unnamed parts are named `p1, p2, ...`. Missing, negative
#' or infinite values, rows that are all zero, no rows, and duplicated
#' part names are errors.
#'
#' `check_logratio_variance()` stops when every row has the same
#' composition, or when some pairwise log-ratio is the same in every row
#' (two parts proportional to each other). Variances of such log-ratios are
#' zero, which breaks models fitted to them: run it before fitting.
#'
#' `check_basis()` stops unless `basis` is a `D x (D-1)` matrix with
#' orthonormal columns that sum to zero.
#'
#' These are experimental: their names and arguments may change.
#'
#' @param Y Matrix or data frame of parts.
#' @param allow_zeros If `FALSE`, zeros are an error that names the parts
#'   and gives a line to replace them.
#' @param arg Name of the argument, used in messages.
#' @param basis Candidate basis.
#' @param D Number of parts.
#' @return `check_composition()`: the closed matrix.
#'   `check_logratio_variance()` and `check_basis()`: `TRUE`, invisibly.
#' @family composition tools
#' @export
#' @examples
#' check_composition(rbind(c(a = 50, b = 30, c = 20)))
#' check_logratio_variance(rbind(c(a = 5, b = 3, c = 2), c(1, 1, 8)))
#' check_basis(comp_ilr_basis(3), 3)
check_composition <- function(Y, allow_zeros = FALSE, arg = "Y") {
  if (is.data.frame(Y)) {
    if (!all(vapply(Y, is.numeric, logical(1)))) {
      stop("All columns of `", arg, "` must be numeric.", call. = FALSE)
    }
    Y <- as.matrix(Y)
  }
  if (!is.matrix(Y) || !is.numeric(Y)) {
    stop("`", arg, "` must be a numeric matrix or data frame.", call. = FALSE)
  }
  if (ncol(Y) < 2) {
    stop("`", arg, "` needs at least two parts (columns).", call. = FALSE)
  }
  if (nrow(Y) == 0) {
    stop("`", arg, "` has no rows.", call. = FALSE)
  }
  if (anyNA(Y)) {
    stop("`", arg, "` contains missing values.", call. = FALSE)
  }
  if (any(Y < 0)) {
    stop("`", arg, "` contains negative values.", call. = FALSE)
  }
  if (any(is.infinite(Y))) {
    stop("`", arg, "` contains infinite values.", call. = FALSE)
  }
  Y <- name_parts(Y, arg)
  # All-zero rows first: replacing zeros cannot fix them, so the advice
  # below would not help.
  empty <- which(rowSums(Y) == 0)
  if (length(empty)) {
    stop("`", arg, "` has ", length(empty), " row(s) that are all zero: ",
         describe_rows(empty, rownames(Y)), ". Remove them first.",
         call. = FALSE)
  }
  if (!allow_zeros && any(Y == 0)) {
    zero_cols <- colSums(Y == 0)
    where <- paste0(colnames(Y)[zero_cols > 0], " (", zero_cols[zero_cols > 0],
                    ")", collapse = ", ")
    stop("`", arg, "` contains ", sum(zero_cols), " zero(s): ", where,
         ". Replace them, for example with\n  ", arg,
         " <- comp_replace_zeros(", arg, ", delta = 1e-3)", call. = FALSE)
  }
  sums <- rowSums(Y)
  if (any(!is.finite(sums))) {
    # Values so large that their sum overflows: divide by the row maximum
    # first, which leaves the composition unchanged.
    Y <- Y / apply(Y, 1, max)
    sums <- rowSums(Y)
    warning("Rows of `", arg, "` rescaled to sum to 1 (some row sums were ",
            "too large to compute directly).", call. = FALSE)
  } else if (all(abs(sums - 100) < 1e-4)) {
    message("Rows of `", arg, "` sum to 100; read as percentages.")
  } else if (any(abs(sums - 1) > 1e-6)) {
    warning("Rows of `", arg, "` rescaled to sum to 1 (row sums range from ",
            signif(min(sums), 4), " to ", signif(max(sums), 4), ").",
            call. = FALSE)
  }
  Y / sums
}

#' @rdname check_composition
#' @param tol Log-ratios whose variance is at most `tol` times the
#'   largest log-ratio variance count as constant.
#' @export
check_logratio_variance <- function(Y, arg = "Y", tol = 1e-10) {
  Y <- check_composition(Y, arg = arg)
  if (nrow(Y) < 2) return(invisible(TRUE))
  # Variance of every pairwise log-ratio, from the clr covariance.
  C <- stats::cov(clr(Y))
  v <- diag(C)
  T <- outer(v, v, "+") - 2 * C
  pr <- pair_index(ncol(Y))
  vars <- T[pr]
  if (max(vars) <= 0) {
    stop("The parts of `", arg, "` do not vary between rows: every row ",
         "has the same composition.", call. = FALSE)
  }
  flat <- vars <= tol * max(vars)
  if (any(flat)) {
    parts <- colnames(Y)
    labels <- paste0(parts[pr[flat, 1]], "/", parts[pr[flat, 2]])
    stop("Some log-ratios of `", arg, "` are the same in every row: ",
         paste(utils::head(labels, 10), collapse = ", "),
         if (length(labels) > 10) paste0(", and ", length(labels) - 10,
                                         " more"),
         ". These parts are proportional to each other, so merge them or ",
         "keep only one.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @rdname check_composition
#' @export
check_basis <- function(basis, D) {
  ok <- is.matrix(basis) && nrow(basis) == D && ncol(basis) == D - 1 &&
    isTRUE(all.equal(crossprod(basis), diag(D - 1), check.attributes = FALSE)) &&
    isTRUE(all.equal(unname(colSums(basis)), rep(0, D - 1)))
  if (!ok) {
    stop("`basis` must be a ", D, " x ", D - 1, " matrix with orthonormal ",
         "columns that sum to zero; see comp_ilr_basis().", call. = FALSE)
  }
  invisible(TRUE)
}

# ---- internal helpers

# Column names: unnamed or blank parts become p1, p2, ... by position,
# skipping names already in use. Duplicated names are an error, since
# log-ratios are looked up by name.
name_parts <- function(Y, arg) {
  if (is.null(colnames(Y))) colnames(Y) <- rep("", ncol(Y))
  blank <- is.na(colnames(Y)) | colnames(Y) == ""
  for (j in which(blank)) {
    candidate <- paste0("p", j)
    while (candidate %in% colnames(Y)) candidate <- paste0(candidate, "_")
    colnames(Y)[j] <- candidate
  }
  dup <- unique(colnames(Y)[duplicated(colnames(Y))])
  if (length(dup)) {
    stop("`", arg, "` has duplicated part names: ",
         paste(dup, collapse = ", "), ".", call. = FALSE)
  }
  Y
}

# "rows 2, 5 and 9", using row names when there are any.
describe_rows <- function(i, row_names = NULL, max = 10) {
  ids <- if (is.null(row_names)) i else row_names[i]
  shown <- paste(utils::head(ids, max), collapse = ", ")
  if (length(ids) > max) shown <- paste0(shown, ", and ", length(ids) - max,
                                         " more")
  paste(if (length(ids) == 1) "row" else "rows", shown)
}
