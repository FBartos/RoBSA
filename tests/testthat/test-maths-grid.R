test_that("the reflected density grid covers the continuous panel mass", {
  v <- c(.05, .2, .4, .7, 1.1)
  w <- c(.03, .12, .15, .1, .2)
  curve <- .kernel_density(v, w, c(0, Inf))$data
  expect_length(curve$x, 1024L)

  # On the positive half-line each kernel and its reflection integrate
  # to one together. Allow for the finite window and grid in this example.
  y <- curve$y
  area <- sum(diff(curve$x) * (y[-1L] + y[-length(y)]) / 2)
  expect_lt(abs(area - sum(w)), .001)
})
