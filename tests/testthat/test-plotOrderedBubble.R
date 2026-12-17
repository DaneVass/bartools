test_that("plotOrderedBubble accepts factor group metadata", {
  data(test.dge)
  groupValues <- as.character(test.dge$samples$Treatment)
  groupLevels <- rev(unique(groupValues))
  test.dge$samples$Treatment <- factor(groupValues, levels = groupLevels)

  plot <- plotOrderedBubble(
    test.dge,
    orderSample = "T0-1",
    group = "Treatment"
  )

  expect_s3_class(plot, "ggplot")
  expect_equal(
    as.character(ggplot2::ggplot_build(plot)$layout$layout$Treatment),
    groupLevels
  )
})
