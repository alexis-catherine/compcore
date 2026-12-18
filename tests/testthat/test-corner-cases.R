# Corner cases: degenerate compositions and invalid inputs.

test_that("compositions with every part equal give zero coordinates", {
  for (Y in list(matrix(1 / 3, 2, 3), matrix(1, 2, 3))) {
    Z <- suppressWarnings(comp_ilr(Y))
    expect_equal(unclass(Z)[, ], matrix(0, 2, 2), ignore_attr = TRUE)
  }
  expect_equal(comp_ilr_inv(c(0, 0), comp_ilr_basis(3))[1, ], rep(1 / 3, 3))
})

test_that("all-zero rows and compositions are errors", {
  expect_error(comp_ilr(matrix(0, 2, 3)), "zero")
  expect_error(comp_replace_zeros(matrix(0, 2, 3)), "all zero")
  expect_error(comp_replace_zeros(rbind(c(0.5, 0.5, 0), 0)), "all zero")
})

test_that("non-finite values are errors with a clear message", {
  expect_error(comp_ilr(rbind(c(Inf, 1, 1), 1)), "infinite")
  expect_error(comp_replace_zeros(rbind(c(Inf, 0, 1), 1)), "infinite")
  expect_error(comp_ilr(rbind(c(1e308, 1e308, 1))), "largest number")
})

test_that("empty input and duplicated part names are errors", {
  expect_error(comp_ilr(matrix(numeric(0), 0, 3)), "no rows")
  Y <- matrix(c(0.2, 0.3, 0.5), 1, dimnames = list(NULL, c("a", "a", "b")))
  expect_error(comp_ilr(Y), "duplicated part names: a")
})

test_that("delta must be a single number between 0 and 1", {
  Y <- rbind(c(0.5, 0.5, 0))
  for (bad in list(0, -0.1, 1, NA_real_, c(0.1, 0.2), "a")) {
    expect_error(comp_replace_zeros(Y, delta = bad), "between 0 and 1")
  }
  # The squeeze ignores delta.
  expect_silent(suppressMessages(
    comp_replace_zeros(rbind(Y, 1 / 3), delta = NA, method = "squeeze")))
})

test_that("a row with a single non-zero part is replaced correctly", {
  out <- suppressMessages(comp_replace_zeros(rbind(c(1, 0, 0)), delta = 0.01))
  expect_equal(out[1, ], c(p1 = 0.98, p2 = 0.01, p3 = 0.01))
})

test_that("comp_ilr_inv() checks the number of coordinates", {
  expect_error(comp_ilr_inv(c(1, 2, 3), comp_ilr_basis(3)), "2 coordinates")
})

test_that("tiny and two-part compositions work", {
  expect_true(all(is.finite(comp_ilr(rbind(c(1e-300, 0.5, 0.5))))))
  Z <- comp_ilr(rbind(c(0.3, 0.7), c(0.5, 0.5)))
  expect_equal(ncol(Z), 1)
  expect_equal(comp_ilr_inv(Z)[, 1], c(0.3, 0.5))
})
