# The sandwich for a vector of sample means uses the uncentered score
# cross-product at the roots and the square of the sample size.
observations <- data.frame(x = c(1, 4, 6, 7), y = c(2, 0, 3, 8))
roots <- colMeans(observations)
mean_score <- function(data, models, scale) {
  values <- as.numeric(data[1, ])
  function(theta) values - theta
}

actual <- PSor:::cdr_covariance(mean_score, observations, NULL, NULL, roots)
expected <- crossprod(sweep(as.matrix(observations), 2, roots)) / nrow(observations)^2
stopifnot(isTRUE(all.equal(unname(actual), unname(expected), tolerance = 1e-9)))
