# The numbers users read, checked against answers that do not come from the
# package: values worked out by hand, or by numerical integration.

# Three parts whose log amounts vary independently, so every variance can be
# added up by hand. Genetic variances are 1, 2, 3 and residual variances
# 3, 2, 1, which makes the phenotypic variance of each log amount 4.
worked_example <- function() {
  B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
  list(B = B,
       VA = t(B) %*% diag(c(1, 2, 3)) %*% B,
       VR = t(B) %*% diag(c(3, 2, 1)) %*% B)
}

test_that("ilr coordinates match a hand calculation", {
  # z1 = sqrt(2/3) log(a / sqrt(b c)), z2 = sqrt(1/2) log(b / c)
  Z <- comp_ilr(rbind(c(a = 0.5, b = 0.4, c = 0.1)))
  expect_equal(as.numeric(Z),
               c(sqrt(2 / 3) * log(0.5 / 0.2), sqrt(1 / 2) * log(4)))
})

test_that("log-ratio h2 and rG match the worked example", {
  w <- worked_example()
  s <- comp_vc_summary(w$VA, w$VR, w$B)
  # Var(log(a / b)) is the sum of the two variances: 3 genetic of 8 in all.
  expect_equal(s[["h2_logratio[a/b]"]], 3 / 8)
  expect_equal(s[["h2_logratio[a/c]"]], 4 / 8)
  expect_equal(s[["h2_logratio[b/c]"]], 5 / 8)
  # log(sqrt(a b) / c) has weights 1/2, 1/2, -1.
  W <- parse_logratios(c("a+b/c", "a/c"), c("a", "b", "c"))
  lr <- logratio_summaries(w$VA, w$VA + w$VR, w$B, W)
  expect_equal(lr[["h2_logratio[a+b/c]"]], (1 / 4 + 2 / 4 + 3) / (4 * 1.5))
  expect_equal(lr[["rG_logratio[a+b/c ~ a/c]"]],
               (1 / 2 + 3) / sqrt((1 / 4 + 2 / 4 + 3) * 4))
  # Two log-ratios covary through the part they share: +1 from a, -2 from
  # b (numerator of one, denominator of the other), +3 from c.
  expect_equal(s[["rG_logratio[a/b ~ a/c]"]], 1 / sqrt(3 * 4))
  expect_equal(s[["rG_logratio[a/b ~ b/c]"]], -2 / sqrt(3 * 5))
  expect_equal(s[["rG_logratio[a/c ~ b/c]"]], 3 / sqrt(4 * 5))
})

test_that("whole-composition summaries match the worked example", {
  w <- worked_example()
  s <- comp_vc_summary(w$VA, w$VR, w$B)
  # Total variance is 2/3 of the summed log-amount variances: 4 of 8.
  expect_equal(s[["h2_trace"]], 0.5)
  # VA has trace 4 and determinant (1*2 + 1*3 + 2*3) / 3 = 11/3, so its
  # eigenvalues are 2 -+ sqrt(1/3). VP is 4 in every direction.
  expect_equal(s[["h2_min"]], (2 - sqrt(1 / 3)) / 4)
  expect_equal(s[["h2_max"]], (2 + sqrt(1 / 3)) / 4)
  expect_equal(s[["gmax_share"]], (2 + sqrt(1 / 3)) / 4)
})

test_that("g_max is the direction that was put in", {
  # All genetic variance is in "a against b and c together".
  w <- worked_example()
  v <- c(2, -1, -1) / sqrt(6)
  s <- comp_vc_summary(t(w$B) %*% tcrossprod(v) %*% w$B, w$VR, w$B)
  expect_equal(s[["gmax_share"]], 1)
  expect_equal(unname(s[paste0("gmax[", c("a", "b", "c"), "]")]), v)
})

test_that("delta-method proportion h2 and rG match the worked example", {
  # A small change in the log amounts changes proportion a by
  # y_a (change in a - average change, weighted by y). At y = 0.5, 0.3, 0.2
  # that is 0.5 (0.5 a - 0.3 b - 0.2 c), and likewise for b and c.
  w <- worked_example()
  y <- c(a = 0.5, b = 0.3, c = 0.2)
  p <- comp_to_proportion(drop(comp_ilr(rbind(y), w$B)), w$VA, w$VR, w$B,
                          "delta")
  va <- c(0.25 * 1 + 0.09 * 2 + 0.04 * 3,      # a: 0.5, -0.3, -0.2
          0.25 * 1 + 0.49 * 2 + 0.04 * 3,      # b: -0.5, 0.7, -0.2
          0.25 * 1 + 0.09 * 2 + 0.64 * 3)      # c: -0.5, -0.3, 0.8
  vp <- 4 * c(0.38, 0.78, 0.98)
  expect_equal(unname(p$h2), va / vp)
  expect_equal(unname(diag(p$VA)), unname(y)^2 * va)
  expect_equal(p$rG["a", "b"],
               (-0.25 * 1 - 0.21 * 2 + 0.04 * 3) / sqrt(va[1] * va[2]))
  expect_equal(unname(p$mean), unname(y))
})

test_that("exact proportion h2 matches numerical integration", {
  # With two parts, y is the inverse logit of a normal variable eta, and
  # h2 = E[y (1 - y)]^2 Var_A(eta) / Var(y). A rare part with a large
  # variance is where the exact and delta methods differ most.
  B <- comp_ilr_basis(2, parts = c("rare", "rest"))
  eta <- stats::qlogis(0.03)
  va <- 0.8
  vr <- 1.2
  over_eta <- function(f) stats::integrate(function(x)
    f(stats::plogis(x)) * stats::dnorm(x, eta, sqrt(va + vr)),
    -Inf, Inf, rel.tol = 1e-10)$value
  m <- over_eta(function(y) y)
  h2 <- over_eta(function(y) y * (1 - y))^2 * va /
    over_eta(function(y) (y - m)^2)

  # eta = sqrt(2) z, so variances on the ilr scale are halved.
  p <- comp_to_proportion(eta / sqrt(2), matrix(va / 2), matrix(vr / 2), B,
                          "exact", n_mc = 4e5, seed = 1)
  expect_equal(p$h2[["rare"]], h2, tolerance = 0.02)
  expect_equal(p$mean[["rare"]], m, tolerance = 0.01)
  # The delta method gives va / (va + vr) here, which is clearly different.
  expect_gt(abs(h2 - va / (va + vr)), 0.05)
})
