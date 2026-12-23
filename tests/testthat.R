# testthat is in Suggests: without it (e.g. _R_CHECK_DEPENDS_ONLY_) there is
# nothing to run.
if (requireNamespace("testthat", quietly = TRUE)) {
  library(testthat)
  library(didgpu)
  test_check("didgpu")
}
