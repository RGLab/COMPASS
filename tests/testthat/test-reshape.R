test_that("reshaping preserves types, values and missing entries", {
  melt <- getFromNamespace("melt_", "COMPASS")
  for (x in list(c(1L, NA_integer_), c(0.25, NA_real_),
                 c(TRUE, NA), c("CD4+", NA_character_))) {
    m <- cbind(a = x, b = rev(x))
    rownames(m) <- c("s1", "s2")
    d <- data.frame(id = x, a = x, b = rev(x), stringsAsFactors = FALSE)
    long <- melt(d, id.vars = "id")

    expect_identical(long$id, rep(x, 2L))
    expect_identical(long$value, c(x, rev(x)))
    expect_identical(melt(m)$value, c(x, rev(x)))
    expect_identical(transpose_list(list(x, rev(x))), list(x, rev(x)))
  }
})
