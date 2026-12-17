# Parameters for tests: a mean composition, and genetic and residual
# covariances on the ilr scale with some correlation between coordinates.
test_params <- function(y = c(a = 0.5, b = 0.3, c = 0.15, d = 0.05),
                        var_amount = 0.5, seed = 11) {
  D <- length(y)
  basis <- comp_ilr_basis(D, parts = names(y))
  mu <- as.numeric(comp_ilr(rbind(y), basis))
  withr::with_seed(seed, {
    A <- matrix(stats::rnorm((D - 1)^2), D - 1)
    R <- matrix(stats::rnorm((D - 1)^2), D - 1)
  })
  VA <- var_amount * (crossprod(A) / (D - 1) + diag(0.2, D - 1))
  VR <- var_amount * (crossprod(R) / (D - 1) + diag(0.2, D - 1))
  list(mu = mu, VA = VA, VR = VR, basis = basis)
}
