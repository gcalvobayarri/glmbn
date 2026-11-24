test_that("the shipped examples run with the public package interface", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  quick <- new.env()
  football <- new.env()
  utils::capture.output(sys.source(system.file("examples", "quick-start.R",
                                              package = "mixedbn", mustWork = TRUE), quick))
  utils::capture.output(sys.source(system.file("examples", "futbol.R",
                                              package = "mixedbn", mustWork = TRUE), football))

  expect_s3_class(quick$fit, "mixedbn_fit")
  expect_equal(quick$fit$score, score_network(quick$dag, quick$example$data, quick$families))
  expect_s3_class(football$ajuste, "mixedbn_fit")
  expect_equal(football$pred_goles$size, football$escenarios$tiros)
  expect_equal(football$pred_asistencias$size, football$escenarios$pases)
})
