# Formula, design matrix and score helpers used by the per-observation CDR equations.
grab_fixed_formula <- function(model) {
  stats::formula(model)[-2L]
}

grab_design_matrix <- function(data, rhs_formula) {
  stats::model.matrix(rhs_formula, data = data)
}

grab_psiFUN <- function(model, data) {
  design <- stats::model.matrix(model$formula, data = data)
  response_formula <- stats::formula(model)[-3L]
  response <- as.numeric(stats::model.frame(response_formula, data)[[1L]])
  family <- model$family
  dispersion <- summary(model)$dispersion

  function(beta) {
    eta <- drop(design %*% beta)
    mu <- family$linkinv(eta)
    # The nuisance models use Gaussian identity and binomial logit links.
    derivative <- if (family$link == "logit") design * stats::dlogis(eta) else design
    variance <- matrix(dispersion * family$variance(mu), 1L, 1L)
    t(derivative) %*% solve(variance) %*% (response - mu)
  }
}

cdr_covariance <- function(estFUN, data, models, scale, roots) {
  p <- length(roots)
  bread <- matrix(0, p, p)
  meat <- matrix(0, p, p)
  for (i in seq_len(nrow(data))) {
    equation <- estFUN(data[i, , drop = FALSE], models, scale)
    bread <- bread - jacobian(equation, roots, method = "simple")
    meat <- meat + tcrossprod(equation(roots))
  }
  # Both matrices are sums over observations, so the sandwich needs no extra 1/n.
  bread_inverse <- solve(bread)
  bread_inverse %*% meat %*% t(bread_inverse)
}
