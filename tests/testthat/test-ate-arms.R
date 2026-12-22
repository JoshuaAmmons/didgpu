# Av_tot_eff per switching direction (see .ate_acc in R/core_r.R). The
# single-ratio form sum_k N_k DID_k / sum_k N_k Delta_k holds only while each
# direction's own sum_k N^s_k Delta^s_k is non-zero. Where it is 0,
# DIDmultiplegtDYN's weight on that direction is 0 (w_plus = 0 for switchers
# in, 1 for switchers out), so the ATE is the other direction's.

test_that("both directions: the single ratio over event-times", {
  a <- didgpu:::.ate_acc(G = 3L, want_se = FALSE)
  a <- didgpu:::.ate_acc_add(a, 2, 0.5, 1, NULL, 3, 0.2, 1, NULL)
  a <- didgpu:::.ate_acc_add(a, 1, 0.7, 2, NULL, 1, -0.1, 1, NULL)
  r <- didgpu:::.ate_from_acc(a, 3L)
  expect_equal(r$ate, (2 * 0.5 + 3 * 0.2 + 1 * 0.7 + 1 * -0.1) / (2 + 3 + 2 + 1))
  expect_true(is.na(r$se))
})

test_that("a direction whose dose changes cancel out is left out", {
  # switchers in: Delta = +1 at event-time 1, -1 at event-time 2
  a <- didgpu:::.ate_acc(G = 4L, want_se = TRUE)
  u <- c(1, -1, 0.5, 0)
  a <- didgpu:::.ate_acc_add(a, 2, 0.9, 1, u, 3, 0.2, 0.5, u / 2)
  a <- didgpu:::.ate_acc_add(a, 2, 0.4, -1, u, 3, 0.1, 0.5, u / 3)
  r <- didgpu:::.ate_from_acc(a, 4L)
  expect_equal(r$ate, (3 * 0.2 + 3 * 0.1) / (3 * 0.5 + 3 * 0.5))
  u_out <- -(3 * u / 2 + 3 * u / 3) / 3
  expect_equal(r$se, didgpu:::.se_from_u(u_out, 4L, NULL))
})

test_that("no direction with a non-zero dose change gives NA", {
  a <- didgpu:::.ate_acc(G = 2L)
  a <- didgpu:::.ate_acc_add(a, 2, 0.9, 1, NULL, 0, 0, NA, NULL)
  a <- didgpu:::.ate_acc_add(a, 2, 0.4, -1, NULL, 0, 0, NA, NULL)
  expect_true(is.na(didgpu:::.ate_from_acc(a, 2L)$ate))
  expect_true(is.na(didgpu:::.ate_from_acc(NULL)$ate))
})
