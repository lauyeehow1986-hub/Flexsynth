test_that("nn_distance and disclosure_risk handle extreme 32-bit integers without overflow", {
  # Mirrors Socrata data.ny.gov__qwti-3ybe caught in Round 17 1,000-dataset validation
  real <- data.frame(
    id = 1:20,
    pseudonym = as.integer(c(-2022284458L, 1593234025L, -2009063255L, 1097902069L,
                             rep(c(-1500000000L, 1500000000L), 8L))),
    grp = factor(rep(c("A", "B"), 10L))
  )
  syn <- real
  syn$pseudonym[2L] <- 1593234024L

  dr <- expect_no_warning(disclosure_risk(real, syn, quasi = c("pseudonym", "grp")))
  expect_s3_class(dr, "flexsynth_disclosure")
  expect_true(all(is.finite(dr$dcr$syn_to_real)))
  expect_true(all(is.finite(dr$dcr$real_to_real)))
  expect_equal(dr$dcr$syn_to_real[2L], 0, tolerance = 1e-6)
})
