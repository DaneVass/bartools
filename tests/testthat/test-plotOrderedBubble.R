test_that("plotOrderedBubble accepts factor group metadata", {
  data(test.dge)
  test.dge$samples$Treatment <- factor(test.dge$samples$Treatment)

  plot <- plotOrderedBubble(
    test.dge,
    orderSample = "T0-1",
    group = "Treatment"
  )

  expect_s3_class(plot, "ggplot")
})
