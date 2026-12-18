# Unusual inputs: each should give a correct answer or a clear error,
# never a silent NaN, Inf or wrong value.

test_that("rows of equal parts give zero log-ratios", {
  expect_equal(unname(comp_ilr(matrix(1/3, 2, 3))[, ]), matrix(0, 2, 2))
  expect_warning(Z <- comp_ilr(matrix(1, 2, 3)), "rescaled")
  expect_equal(unname(Z[, ]), matrix(0, 2, 2))
})

test_that("infinite, overflowing and empty input is handled", {
  expect_error(check_composition(rbind(c(0.2, Inf, 0.8))), "infinite")
  expect_error(suppressMessages(comp_replace_zeros(rbind(c(0, Inf, 0.8)))),
               "infinite")
  expect_error(check_composition(matrix(numeric(0), 0, 3)), "no rows")
  # Values whose row sum overflows are still closed correctly.
  expect_warning(Y <- check_composition(rbind(c(1e308, 1e308, 1))),
                 "too large")
  expect_true(all(is.finite(Y)))
  expect_equal(unname(Y[1, 1:2]), c(0.5, 0.5))
})

test_that("all-zero rows are named before any advice to replace zeros", {
  Y <- rbind(c(0.2, 0.3, 0.5), c(0, 0, 0))
  expect_error(check_composition(Y), "1 row\\(s\\) that are all zero: row 2")
  expect_error(comp_replace_zeros(Y), "row 2")
  expect_error(comp_replace_zeros(Y, method = "squeeze"), "row 2")
  named <- Y
  rownames(named) <- c("ind1", "ind2")
  expect_error(check_composition(named), "row ind2")
})

test_that("a row that is zero except for one part can be replaced", {
  out <- suppressMessages(comp_replace_zeros(rbind(c(1, 0, 0),
                                                   c(0.2, 0.3, 0.5))))
  expect_equal(unname(out[1, ]), c(0.998, 0.001, 0.001))
})

test_that("duplicated part names are an error, and filled-in names are unique", {
  Y <- cbind(a = c(0.2, 0.4), a = c(0.3, 0.1), b = c(0.5, 0.5))
  expect_error(check_composition(Y), "duplicated part names: a")
  expect_error(parse_logratios("a/b", c("a", "a", "b")), "duplicated names")
  Y2 <- cbind(p2 = c(0.2, 0.4), c(0.3, 0.1), b = c(0.5, 0.5))
  expect_equal(anyDuplicated(colnames(check_composition(Y2))), 0)
})

test_that("delta is checked", {
  Y <- rbind(c(1, 0, 0), c(0.2, 0.3, 0.5))
  for (d in list(0, -0.01, NA, c(1e-3, 0.1), 1, "a")) {
    expect_error(comp_replace_zeros(Y, delta = d), "single number between 0")
  }
  expect_warning(suppressMessages(
    comp_replace_zeros(rbind(c(1e-5, 1 - 1e-5, 0), c(0.2, 0.3, 0.5)))),
    "smallest non-zero value in 1 row")
})

test_that("a part that is zero in every row gets a warning", {
  Y <- cbind(a = c(0.4, 0.6), b = c(0.6, 0.4), c = 0)
  expect_warning(suppressMessages(comp_replace_zeros(Y)),
                 "Zero in every row: c")
})

test_that("the zero message lists at most ten parts", {
  Y <- matrix(0, 2, 30)
  Y[, 1] <- 1
  msg <- tryCatch(comp_replace_zeros(Y, delta = 1e-3),
                  message = function(m) conditionMessage(m))
  expect_match(msg, "and 19 more parts")
})

test_that("constant log-ratios are caught", {
  same <- matrix(c(0.2, 0.3, 0.5), 5, 3, byrow = TRUE)
  expect_error(check_logratio_variance(same), "do not vary")
  Y <- cbind(a = c(0.2, 0.3, 0.1), b = c(0.2, 0.3, 0.1), c = c(0.6, 0.4, 0.8))
  expect_error(check_logratio_variance(Y), "same in every row: a/b")
  # Proportional after scaling counts too.
  Y3 <- cbind(Y, d = c(0.4, 0.2, 0.3))
  Y3[, "b"] <- 2 * Y3[, "a"]
  expect_error(suppressWarnings(check_logratio_variance(Y3)), "a/b")
  expect_true(suppressWarnings(
    check_logratio_variance(rbind(c(5, 3, 2), c(1, 1, 8)))))
  expect_true(check_logratio_variance(rbind(c(0.2, 0.3, 0.5))))
})

test_that("the inverse ilr is safe for large and mis-sized input", {
  B <- comp_ilr_basis(3)
  Y <- comp_ilr_inv(matrix(c(1000, 0), 1), B)
  expect_true(all(is.finite(Y)))
  expect_equal(unname(Y[1, 1]), 1)
  expect_error(comp_ilr_inv(c(1, 2, 3), B), "not a multiple")
  # Same answer as before for ordinary values.
  Z <- comp_ilr(rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8)))
  expect_equal(unname(comp_ilr_inv(Z)),
               rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8)))
})

test_that("D must be a whole number", {
  expect_error(comp_ilr_basis(2.5), "whole number")
  expect_error(comp_ilr_basis(NA), "whole number")
  expect_equal(dim(comp_ilr_basis(2)), c(2, 1))
})

test_that("comp_to_proportion() checks sizes and gives NA instead of Inf", {
  B <- comp_ilr_basis(3)
  expect_error(comp_to_proportion(c(0, 0, 0), diag(0.5, 2), diag(0.5, 2), B),
               "`mu` must have 2 values")
  expect_error(comp_to_proportion(c(0, 0), diag(0.5, 3), diag(0.5, 2), B),
               "`VA` must be a 2 x 2")
  expect_warning(out <- comp_to_proportion(c(40, 0), diag(0.5, 2),
                                           diag(0.5, 2), B, n_mc = 1e4,
                                           seed = 1),
                 "heritability is NA")
  expect_false(any(is.infinite(out$h2)))
  expect_true(is.na(out$h2[1]))
})

test_that("two parts work, with a genetic correlation of -1", {
  B <- comp_ilr_basis(2, parts = c("a", "b"))
  out <- comp_to_proportion(0, matrix(0.5), matrix(0.5), B, n_mc = 1e4,
                            seed = 1)
  expect_equal(unname(out$rG[1, 2]), -1)
  expect_equal(unname(out$h2[1]), unname(out$h2[2]))
})

test_that("summaries give NA, not NaN, for zero variances", {
  B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
  W <- parse_logratios(c("a/b", "b/c"), rownames(B))
  expect_warning(out <- logratio_summaries(diag(0, 2), diag(0, 2), B, W),
                 "heritability is NA")
  expect_true(all(is.na(out)))
  expect_false(any(is.nan(out)))
  out <- coord_summaries(diag(c(0.5, 0)), diag(1, 2), B)
  expect_equal(unname(out[1:2]), c(0.5, 0))
  expect_true(is.na(out[3]))
})

test_that("comp_to_proportion() needs proper covariance matrices", {
  B <- comp_ilr_basis(3)
  bad <- matrix(c(1, 2, 2, 1), 2)   # eigenvalues 3 and -1
  expect_error(comp_to_proportion(c(0, 0), bad, diag(2), B, seed = 1),
               "`VA` is not positive semi-definite")
  expect_error(comp_to_proportion(c(0, 0), diag(2), bad, B, "delta"),
               "`VR` is not positive semi-definite")
  expect_error(comp_to_proportion(c(0, 0), matrix(c(1, 0.5, 0, 1), 2),
                                  diag(2), B, "delta"), "not symmetric")
  expect_error(comp_to_proportion(c(0, 0), diag(c(1, NA)), diag(2), B,
                                  "delta"), "missing or infinite")
  # Singular but positive semi-definite matrices, such as VA = 0, are fine.
  out <- comp_to_proportion(c(0, 0), matrix(0, 2, 2), diag(2), B, "delta")
  expect_equal(unname(out$h2), rep(0, 3))
  rank1 <- tcrossprod(c(1, 1))
  expect_silent(comp_to_proportion(c(0, 0), rank1, diag(2), B, "delta"))
})
