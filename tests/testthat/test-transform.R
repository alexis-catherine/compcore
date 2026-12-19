test_that("comp_ilr_basis() is orthonormal with zero-sum columns", {
  for (D in 2:6) {
    Psi <- comp_ilr_basis(D)
    expect_equal(dim(Psi), c(D, D - 1))
    expect_equal(unname(crossprod(Psi)), diag(D - 1))
    expect_equal(unname(colSums(Psi)), rep(0, D - 1))
  }
})

test_that("a rotated basis is still a valid basis", {
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  Psi <- comp_ilr_basis(4, rotation = Q)
  expect_equal(unname(crossprod(Psi)), diag(3))
  expect_error(comp_ilr_basis(4, rotation = diag(2)), "orthogonal")
})

test_that("comp_ilr() and comp_ilr_inv() round-trip", {
  set.seed(1)
  Y <- matrix(rexp(40), 10)
  Y <- Y / rowSums(Y)
  colnames(Y) <- c("a", "b", "c", "d")
  Z <- comp_ilr(Y)
  expect_equal(dim(Z), c(10, 3))
  expect_equal(comp_ilr_inv(Z), Y)
})

test_that("rows with other totals are re-closed, with a warning", {
  Y <- rbind(c(a = 0.5, b = 0.3, c = 0.2), c(0.1, 0.6, 0.3))
  counts <- as.data.frame(Y * c(200, 1000))      # totals differ between rows
  expect_warning(Z <- comp_ilr(counts), "row sums range from 200 to 1000")
  expect_equal(comp_ilr_inv(Z), Y)
  expect_warning(suppressMessages(comp_replace_zeros(rbind(c(5, 5, 0)))), "rescaled")
  expect_no_warning(comp_ilr(Y))
})

test_that("comp_ilr() preserves Aitchison distances (it is an isometry)", {
  Y <- rbind(c(0.5, 0.3, 0.2), c(0.1, 0.6, 0.3))
  Z <- comp_ilr(Y)
  clr_y <- log(Y) - rowMeans(log(Y))
  expect_equal(sum((Z[1, ] - Z[2, ])^2), sum((clr_y[1, ] - clr_y[2, ])^2))
})

test_that("bad compositions give clear errors", {
  expect_error(comp_ilr(rbind(c(0.5, 0.5, 0))), "comp_replace_zeros")
  Y0 <- rbind(c(a = 0.5, b = 0.5, c = 0), c(0, 0.4, 0.6), c(0.2, 0.3, 0.5))
  expect_error(comp_ilr(Y0), "2 zero\\(s\\).*a \\(1\\), c \\(1\\)")
  expect_error(comp_ilr(Y0), "Y <- comp_replace_zeros\\(Y, delta = 1e-3\\)")
  expect_error(comp_ilr(rbind(c(0.5, NA, 0.5))), "missing")
  expect_error(comp_ilr(rbind(c(0.5, -0.1, 0.6))), "negative")
  expect_error(comp_ilr(matrix(1, 2, 1)), "two parts")
})

test_that("comp_replace_zeros() removes zeros and keeps rows closed", {
  Y <- rbind(c(0.6, 0.4, 0, 0), c(0.2, 0.3, 0.5, 0), c(0.25, 0.25, 0.25, 0.25))
  expect_message(out <- comp_replace_zeros(Y, delta = 0.01),
                 "Replacing 3 zeros in 2 rows \\(p3: 1, p4: 2\\)")
  expect_true(all(out > 0))
  expect_equal(rowSums(out), rep(1, 3))
  expect_equal(unname(out[3, ]), Y[3, ])              # untouched row
  expect_equal(unname(out[1, 1] / out[1, 2]), 0.6 / 0.4)  # ratios of non-zeros kept
  expect_error(suppressMessages(comp_replace_zeros(Y, delta = 0.5)), "too large")
  # unnamed columns get placeholder names in the message
  expect_message(comp_replace_zeros(cbind(y = c(1, 0.5), c(0, 0.5))),
                 "(p2: 1)", fixed = TRUE)
  # no message when there is nothing to replace
  expect_silent(comp_replace_zeros(Y[3, , drop = FALSE]))
})

# Runs only where the 'compositions' package is installed (it is in Suggests).
test_that("a basis from the compositions package gives the same coordinates", {
  skip_if_not_installed("compositions")
  Y <- rbind(c(a = 0.5, b = 0.3, c = 0.15, d = 0.05), c(0.1, 0.2, 0.3, 0.4))
  V <- compositions::ilrBase(D = 4)
  theirs <- unclass(compositions::ilr(compositions::acomp(Y)))
  ours <- comp_ilr(Y, basis = V)
  expect_equal(as.numeric(ours), as.numeric(theirs))
  expect_equal(unname(comp_ilr_inv(ours)), unname(Y))
  # the two packages' default bases are different, which is why the basis
  # must travel with the coordinates
  expect_false(isTRUE(all.equal(as.numeric(comp_ilr(Y)), as.numeric(theirs))))
})

test_that("the lemon squeezer matches Smithson and Verkuilen for two parts", {
  y <- c(0, 0.25, 0.9, 1)
  Y <- cbind(y, 1 - y)
  out <- suppressMessages(comp_replace_zeros(Y, method = "squeeze"))
  N <- length(y)
  expect_equal(unname(out[, 1]), (y * (N - 1) + 1 / 2) / N)   # their formula
  expect_true(all(out > 0 & out < 1))
  expect_equal(unname(rowSums(out)), rep(1, N))
  # with more parts: rows stay closed and every zero is gone
  Y3 <- rbind(c(0.6, 0.4, 0), c(0.2, 0.3, 0.5), c(0, 0, 1))
  out3 <- suppressMessages(comp_replace_zeros(Y3, method = "squeeze"))
  expect_true(all(out3 > 0))
  expect_equal(unname(rowSums(out3)), rep(1, 3))
  expect_error(suppressMessages(
    comp_replace_zeros(Y3[1, , drop = FALSE], method = "squeeze")),
               "at least two rows")
})

test_that("comp_sbp_basis() builds orthonormal balances with labels", {
  partition <- cbind(c(1, 1, -1, -1), c(1, -1, 0, 0), c(0, 0, 1, -1))
  rownames(partition) <- c("a", "b", "c", "d")
  B <- comp_sbp_basis(partition)
  expect_equal(crossprod(B), diag(3), ignore_attr = TRUE)
  expect_equal(unname(colSums(B)), rep(0, 3))
  expect_equal(attr(B, "contrasts"), c("a+b / c+d", "a / b", "c / d"))
  # balance 1 is sqrt(rs/(r+s)) * log(g(a,b) / g(c,d))
  y <- c(a = 0.4, b = 0.3, c = 0.2, d = 0.1)
  z <- comp_ilr(matrix(y, 1, dimnames = list(NULL, names(y))), B)
  expect_equal(z[1], sqrt(4 / 4) * log(sqrt(0.4 * 0.3) / sqrt(0.2 * 0.1)),
               ignore_attr = TRUE)
  # the round trip works
  expect_equal(c(comp_ilr_inv(z, B)), unname(y))
})

test_that("comp_sbp_basis() rejects bad partitions", {
  nested_not <- cbind(c(1, -1, 0, 0), c(1, 0, -1, 0), c(0, 0, 1, -1))
  rownames(nested_not) <- letters[1:4]
  expect_error(comp_sbp_basis(nested_not), "not nested")
  one_sided <- cbind(c(1, 1, 1), c(1, -1, 0))
  rownames(one_sided) <- letters[1:3]
  expect_error(comp_sbp_basis(one_sided), "each side")
  expect_error(comp_sbp_basis(cbind(c(1, -1, 0), c(0, 1, -1))), "Name the rows")
  expect_error(comp_sbp_basis(matrix(c(1, -1, 2), 3, 1)), "one column fewer")
})

test_that("the pivot basis is labelled part j against the parts after it", {
  B <- comp_ilr_basis(4, parts = c("a", "b", "c", "d"))
  expect_equal(attr(B, "contrasts"), c("a / b+c+d", "b / c+d", "c / d"))
})

test_that("comp_ilr() matches a named basis to the columns by name", {
  partition <- cbind(c(1, 1, -1), c(1, -1, 0))
  rownames(partition) <- c("a", "b", "c")
  B <- comp_sbp_basis(partition)
  Y <- matrix(c(0.5, 0.3, 0.2, 0.2, 0.2, 0.6), 2, byrow = TRUE,
              dimnames = list(NULL, c("a", "b", "c")))
  expect_equal(comp_ilr(Y[, c("c", "a", "b")], B), comp_ilr(Y, B),
               ignore_attr = TRUE)
  # a basis without row names is used in the order of the columns
  B0 <- B; rownames(B0) <- NULL
  expect_equal(comp_ilr(Y, B0), comp_ilr(Y, B), ignore_attr = TRUE)
  # so is one with row names 1, 2, 3, as compositions::ilrBase() gives
  B1 <- B0; rownames(B1) <- 1:3
  expect_equal(comp_ilr(Y, B1), comp_ilr(Y, B), ignore_attr = TRUE)
  # unless the parts are called 1, 2, 3, when they are matched by name
  Y1 <- Y; colnames(Y1) <- c("3", "1", "2")
  expect_equal(comp_ilr(Y1, B1), comp_ilr(Y[, c("b", "c", "a")], B0),
               ignore_attr = TRUE)
})

test_that("basis row names that do not match the parts are an error", {
  partition <- cbind(c(1, 1, -1), c(1, -1, 0))
  rownames(partition) <- c("Neut", "mono", "eos")
  B <- comp_sbp_basis(partition)
  Y <- matrix(c(0.5, 0.3, 0.2, 0.2, 0.2, 0.6), 2, byrow = TRUE,
              dimnames = list(NULL, c("eos", "neutrophil", "mono")))
  expect_error(comp_ilr(Y, B),
               paste0('"Neut" matches no part; "neutrophil" has no basis ',
                      'row'), fixed = TRUE)
  colnames(Y) <- c("x", "y", "z")
  expect_error(comp_ilr(Y, B), '"Neut", "mono", "eos" match no part',
               fixed = TRUE)
})

test_that("clr() rows sum to zero and closure() rows to one", {
  Y <- closure(rbind(c(5, 3, 2), c(1, 1, 8)))
  expect_equal(rowSums(Y), c(1, 1))
  expect_equal(rowSums(clr(Y)), c(0, 0))
  # clr is ilr times the basis transposed, for any basis
  B <- comp_ilr_basis(3)
  expect_equal(clr(Y), unclass(comp_ilr(Y, B)) %*% t(B),
               ignore_attr = TRUE)
})

test_that("ilr_jacobian() matches a numerical derivative of comp_ilr_inv()", {
  B <- comp_ilr_basis(4)
  y <- c(0.4, 0.3, 0.2, 0.1)
  z <- drop(comp_ilr(rbind(y), B))
  h <- 1e-6
  num <- matrix(0, 4, 3)
  for (j in 1:3) {
    dz <- replace(numeric(3), j, h)
    num[, j] <- (comp_ilr_inv(z + dz, B) - comp_ilr_inv(z - dz, B)) / (2 * h)
  }
  expect_equal(ilr_jacobian(y, B), num, ignore_attr = TRUE,
               tolerance = 1e-7)
})

test_that("variation_matrix() gives log-ratio variances and is basis-free", {
  set.seed(2)
  B <- comp_ilr_basis(4, parts = c("a", "b", "c", "d"))
  A <- matrix(rnorm(9), 3)
  V <- crossprod(A) + diag(3)
  Tm <- variation_matrix(V, B)
  expect_equal(dimnames(Tm), list(c("a", "b", "c", "d"), c("a", "b", "c", "d")))
  expect_equal(unname(diag(Tm)), rep(0, 4))
  # Var(log(a/b)) by simulation of z
  Z <- MASS::mvrnorm(2e5, rep(0, 3), V)
  L <- Z %*% t(B)                       # clr
  expect_equal(Tm["a", "b"], var(L[, 1] - L[, 2]), tolerance = 0.02)
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  expect_equal(variation_matrix(t(Q) %*% V %*% Q, B %*% Q), Tm,
               ignore_attr = TRUE)
})

test_that("pair_index() lists pairs i < j in order", {
  expect_equal(pair_index(3), rbind(c(1, 2), c(1, 3), c(2, 3)))
})

test_that("below_delta replaces values under delta as zeros", {
  Y <- rbind(a = c(0.6, 0.4 - 1e-6, 1e-6), b = c(0.2, 0.3, 0.5),
             c = c(0.5, 0.5, 0))
  literal <- suppressMessages(comp_replace_zeros(Y, delta = 1e-3))
  expect_equal(unname(literal[1, ]), Y[1, ])
  expect_message(comp_replace_zeros(Y, delta = 1e-3, below_delta = TRUE),
                 "2 values below `delta` in 2 rows")
  out <- suppressMessages(comp_replace_zeros(Y, delta = 1e-3,
                                             below_delta = TRUE))
  expect_equal(unname(out[1, 3]), 1e-3)
  expect_equal(unname(out[1, 1] / out[1, 2]), 0.6 / (0.4 - 1e-6))
  expect_equal(unname(rowSums(out)), rep(1, 3))
  expect_equal(unname(out[2, ]), Y[2, ])
  # exact zeros are handled as before
  expect_equal(out[3, ], literal[3, ])
  expect_error(comp_replace_zeros(Y, below_delta = TRUE, method = "squeeze"),
               "multiplicative")
  expect_error(comp_replace_zeros(Y, below_delta = NA), "TRUE or FALSE")
  expect_error(suppressWarnings(comp_replace_zeros(Y, delta = 0.6, below_delta = TRUE)),
               "too large")
})
