test_that("proportion-scale h2 and rG do not depend on the basis", {
  tp <- test_params()
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  basis2 <- tp$basis %*% Q
  for (method in c("delta", "exact")) {
    # The two exact runs use different random draws, so they agree only to
    # Monte Carlo error.
    a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, method,
                            n_mc = 1e5, seed = 4)
    b <- comp_to_proportion(drop(t(Q) %*% tp$mu), t(Q) %*% tp$VA %*% Q,
                            t(Q) %*% tp$VR %*% Q, basis2, method,
                            n_mc = 1e5, seed = 5)
    tol <- if (method == "exact") 0.05 else 1e-8
    expect_equal(a$h2, b$h2, tolerance = tol)
    expect_equal(a$rG, b$rG, tolerance = tol)
  }
})

test_that("delta and exact methods agree when variances are small", {
  tp <- test_params(c(a = 0.4, b = 0.3, c = 0.3), var_amount = 0.01)
  d <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")
  e <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "exact",
                          n_mc = 2e4, seed = 3)
  expect_equal(d$h2, e$h2, tolerance = 0.05)
})

test_that("the exact map equals the best linear predictor of y from a", {
  # Stein's lemma: Cov(y, a) VA^-1 Cov(a, y) = E[J] VA E[J]'
  tp <- test_params(c(a = 0.6, b = 0.3, c = 0.1), var_amount = 1)
  set.seed(7)
  n <- 2e5
  A <- MASS::mvrnorm(n, rep(0, 2), tp$VA)
  E <- MASS::mvrnorm(n, rep(0, 2), tp$VR)
  Y <- comp_ilr_inv(sweep(A + E, 2, tp$mu, "+"), tp$basis)
  C <- stats::cov(Y, A)
  VAy_mc <- C %*% solve(tp$VA, t(C))
  VAy <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 2e5,
                            seed = 8)$VA
  expect_equal(unname(VAy), unname(VAy_mc), tolerance = 0.05)
})

test_that("a seed makes exact results reproducible and leaves the RNG alone", {
  tp <- test_params()
  set.seed(99)
  before <- .Random.seed
  a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 500,
                          seed = 3)
  expect_identical(.Random.seed, before)
  b <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 500,
                          seed = 3)
  expect_identical(a, b)
  expect_equal(a$seed, 3)
})

test_that("without a seed, exact results follow set.seed() as in compQG", {
  tp <- test_params()
  set.seed(1); a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 500)
  set.seed(1); b <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 500)
  expect_identical(a, b)
  expect_null(a$seed)
  expect_named(a, c("VA", "VP", "h2", "rG", "mean", "J"))
})

test_that("a matrix of identical means gives the same answer as a vector", {
  tp <- test_params(c(a = 0.5, b = 0.3, c = 0.2))
  M <- matrix(tp$mu, 50, 2, byrow = TRUE)
  expect_equal(comp_to_proportion(M, tp$VA, tp$VR, tp$basis, "delta")$h2,
               comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, "delta")$h2)
  a <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis, n_mc = 1e4, seed = 1)
  b <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 1e4, seed = 1)
  expect_equal(a$h2, b$h2, tolerance = 0.1)
})

test_that("fixed_variance = 'include' adds the variance between means", {
  tp <- test_params(c(a = 0.5, b = 0.3, c = 0.2))
  M <- rbind(tp$mu - c(1, 1.5), tp$mu + c(1, 1.5))
  ex <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, "delta")
  inc <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, "delta",
                            fixed_variance = "include")
  expect_true(all(inc$h2 < ex$h2))
  ex <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 2e4, seed = 2)
  inc <- comp_to_proportion(M, tp$VA, tp$VR, tp$basis, n_mc = 2e4, seed = 2,
                            fixed_variance = "include")
  expect_true(all(inc$h2 < ex$h2))
})

test_that("named log-ratios: h2 and rG are basis-free and match the clr", {
  tp <- test_params()
  parts <- rownames(tp$basis)
  W <- parse_logratios(c("a/d", "b / d", "a+b/c"), parts)
  expect_equal(colnames(W), c("a/d", "b/d", "a+b/c"))
  expect_equal(unname(W[, 3]), c(0.5, 0.5, -1, 0))
  VP <- tp$VA + tp$VR
  a <- logratio_summaries(tp$VA, VP, tp$basis, W)
  C_A <- tp$basis %*% tp$VA %*% t(tp$basis)
  G <- t(W) %*% C_A %*% W
  expect_equal(unname(a["rG_logratio[a/d ~ b/d]"]),
               G[1, 2] / sqrt(G[1, 1] * G[2, 2]))
  # pairwise log-ratio h2 is the ratio of variation matrices
  expect_equal(unname(a["h2_logratio[a/d]"]),
               variation_matrix(tp$VA, tp$basis)["a", "d"] /
                 variation_matrix(VP, tp$basis)["a", "d"])
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  b <- logratio_summaries(t(Q) %*% tp$VA %*% Q, t(Q) %*% VP %*% Q,
                               tp$basis %*% Q, W)
  expect_equal(a, b)
  expect_false("h2_logratio[a/d]" %in%
                 names(logratio_summaries(tp$VA, VP, tp$basis, W,
                                               skip_h2 = "h2_logratio[a/d]")))

  expect_error(parse_logratios("a-b", parts), "numerator/denominator")
  expect_error(parse_logratios("a/z", parts), "Unknown part")
  expect_error(parse_logratios("a+b/b", parts), "only once")
  expect_error(parse_logratios(c("a/b", "a / b"), parts), "duplicates")
})

test_that("coordinate h2 is diag(VA) / diag(VP), labelled by contrast", {
  partition <- cbind(c(1, 1, -1, -1), c(1, -1, 0, 0), c(0, 0, 1, -1))
  rownames(partition) <- c("a", "b", "c", "d")
  B <- comp_sbp_basis(partition)
  VA <- diag(c(0.3, 0.2, 0.1))
  VP <- VA + diag(3)
  s <- coord_summaries(VA, VP, B)
  expect_equal(unname(s[1:3]), diag(VA) / diag(VP))
  expect_equal(names(s)[1:3], c("h2_coord[a+b / c+d]", "h2_coord[a / b]",
                                "h2_coord[c / d]"))
})

test_that("fixed_effect_cov() is the covariance of the means", {
  M <- rbind(c(0, 1), c(1, 1), c(2, 1))
  expect_equal(fixed_effect_cov(M, 2), matrix(c(2 / 3, 0, 0, 0), 2))
  expect_equal(fixed_effect_cov(c(1, 2), 2), matrix(0, 2, 2))
})

test_that("comp_vc_summary() gives basis-free summaries", {
  parts <- c("a", "b", "c", "d")
  B1 <- comp_ilr_basis(4, parts = parts)
  B2 <- comp_sbp_basis(rbind(a = c(1, 1, 0), b = c(1, -1, 0),
                             c = c(-1, 0, 1), d = c(-1, 0, -1)))
  set.seed(3)
  M <- matrix(rnorm(9), 3)
  VA <- crossprod(M) / 3
  VR <- diag(c(0.5, 0.3, 0.4))
  s1 <- comp_vc_summary(VA, VR, B1)
  # the same covariance in another basis: Q' V Q with Q = B1' B2
  Q <- crossprod(B1, B2[parts, ])
  s2 <- comp_vc_summary(crossprod(Q, VA %*% Q), crossprod(Q, VR %*% Q),
                        B2[parts, ])
  expect_equal(s1, s2)
  expect_equal(unname(s1["h2_trace"]),
               sum(diag(VA)) / sum(diag(VA + VR)))
  expect_true(s1["h2_min"] <= s1["h2_trace"] && s1["h2_trace"] <= s1["h2_max"])
  gmax <- s1[grep("^gmax\\[", names(s1))]
  expect_equal(sum(gmax), 0)
  expect_equal(sum(gmax^2), 1)
  expect_true(max(gmax) >= max(-gmax))
  expect_equal(s1[["h2_logratio[a/b]"]],
               logratio_summaries(VA, VA + VR, B1, parse_logratios("a/b",
                                                                   parts))[[1]])
  expect_length(grep("^rG_logratio", names(s1)), choose(6, 2))
  mu <- c(0.2, -0.1, 0.3)
  s3 <- comp_vc_summary(VA, VR, B1, mu = mu, method = "delta")
  bt <- comp_to_proportion(mu, VA, VR, B1, "delta")
  expect_equal(unname(s3[paste0("h2_prop[", parts, "]")]), unname(bt$h2))
  expect_error(comp_vc_summary(VA[1:2, 1:2], VR, B1), "3 x 3")
})

test_that("log-ratios can name parts containing spaces, + or /", {
  parts <- c("B cell", "CD4+", "CD8+", "NK/ILC")
  W <- parse_logratios(c("B cell/CD4+", "CD4+ + CD8+ / B cell",
                         "NK/ILC / CD8+"), parts)
  expect_equal(colnames(W), c("B cell/CD4+", "CD4++CD8+/B cell",
                              "NK/ILC/CD8+"))
  expect_equal(unname(W[, 1]), c(1, -1, 0, 0))
  expect_equal(unname(W[, 2]), c(-1, 0.5, 0.5, 0))
  expect_equal(unname(W[, 3]), c(0, 0, -1, 1))
  
  # "CD4" and "CD4+" are different parts.
  W <- parse_logratios(c("CD4/CD8", "CD4+/CD8"), c("CD4", "CD4+", "CD8"))
  expect_equal(unname(W), cbind(c(1, 0, -1), c(0, 1, -1)))
  
  expect_error(parse_logratios("B cells/CD4+", parts),
               "Unknown part(s) in `logratios`: B cells.", fixed = TRUE)
  
  # "CD4+CD8" reads as the part "CD4+" next to "CD8"; the error says how to
  # write it, and writing it that way works.
  parts <- c("CD4", "CD4+", "CD8", "Mono")
  expect_error(parse_logratios("CD4+CD8/Mono", parts), "Put spaces around")
  W <- parse_logratios("CD4 + CD8/Mono", parts)
  expect_equal(unname(W[, 1]), c(0.5, 0, 0.5, -1))
})