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
#' of row sums. Unnamed parts are named `p1, p2, ...`.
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
#'   `check_basis()`: `TRUE`, invisibly.
#' @family composition tools
#' @export
#' @examples
#' check_composition(rbind(c(a = 50, b = 30, c = 20)))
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
  if (anyNA(Y)) {
    stop("`", arg, "` contains missing values.", call. = FALSE)
  }
  if (any(is.infinite(Y))) {
    stop("`", arg, "` contains infinite values.", call. = FALSE)
  }
  if (any(Y < 0)) {
    stop("`", arg, "` contains negative values.", call. = FALSE)
  }
  if (!allow_zeros && any(Y == 0)) {
    zero_cols <- colSums(Y == 0)
    if (!is.null(colnames(Y))) {
      where <- paste0(colnames(Y)[zero_cols > 0], " (", zero_cols[zero_cols > 0],
                      ")", collapse = ", ")
    } else {
      where <- paste0("column ", which(zero_cols > 0), " (",
                      zero_cols[zero_cols > 0], ")", collapse = ", ")
    }
    stop("`", arg, "` contains ", sum(zero_cols), " zero(s): ", where,
         ". Replace them, for example with\n  ", arg,
         " <- comp_replace_zeros(", arg, ", delta = 1e-3)", call. = FALSE)
  }
  if (any(rowSums(Y) == 0)) {
    stop("Some rows of `", arg, "` are all zero.", call. = FALSE)
  }
  if (nrow(Y) == 0) {
    stop("`", arg, "` has no rows.", call. = FALSE)
  }
  if (is.null(colnames(Y))) colnames(Y) <- paste0("p", seq_len(ncol(Y)))
  blank <- is.na(colnames(Y)) | colnames(Y) == ""
  colnames(Y)[blank] <- paste0("p", which(blank))
  if (anyDuplicated(colnames(Y))) {
    stop("`", arg, "` has duplicated part names: ",
         paste(unique(colnames(Y)[duplicated(colnames(Y))]), collapse = ", "),
         ".", call. = FALSE)
  }
  sums <- rowSums(Y)
  if (any(!is.finite(sums))) {
    stop("Some rows of `", arg, "` sum to more than the largest number R ",
         "can hold; divide `", arg, "` by a large constant first.",
         call. = FALSE)
  }
  if (all(abs(sums - 100) < 1e-4)) {
    message("Rows of `", arg, "` sum to 100; read as percentages.")
  } else if (any(abs(sums - 1) > 1e-6)) {
    warning("Rows of `", arg, "` rescaled to sum to 1 (row sums range from ",
            signif(min(sums), 4), " to ", signif(max(sums), 4), ").",
            call. = FALSE)
  }
  Y / sums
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
