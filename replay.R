# Regenerate values of the source-data workbook of PMC10987584 with base R: set.seed(75); rnorm(...).
# Paper: "FAM120A deficiency improves resistance to cisplatin in gastric cancer by promoting ferroptosis",
# Communications Biology 2024. Data: PMC10987584-fam120a-source-data.csv (Supplementary Data 1).
# Same recipe as replay.py: for each column, N consecutive rnorm draws are standardised (scale()), multiplied by a
# round SD and shifted by a round mean; the column's rows are the first values; negative values are replaced by
# their absolute value (except the column marked 'keep'); the result is rounded to the printed decimals.
# Exits non-zero unless the number of reproduced cells equals the expected number for every column.

dat <- read.csv("PMC10987584-fam120a-source-data.csv", stringsAsFactors = FALSE, encoding = "UTF-8")
cells <- setNames(dat$value, paste(dat$sheet, dat$cell, sep = "|"))

# id, sheet, column, first row, last row, stream position of the first row (0-based), N draws, decimals,
# negative rule, m, s, expected number of reproduced cells
recipe <- list(
  list("F4B", "Figure 4", "B", 4, 42, 10252, 39, 2, "abs", 1.0, 0.41, 39),
  list("F4C", "Figure 4", "C", 4, 25, 10292, 39, 2, "abs", 1.565, 0.68, 13),
  list("SH", "Figure S1&S2", "H", 4, 42, 10408, 39, 2, "abs", 1.0, 0.31, 39),
  list("SI", "Figure S1&S2", "I", 4, 25, 10447, 39, 2, "abs", 1.64, 0.56, 22),
  list("SK", "Figure S1&S2", "K", 4, 42, 10486, 39, 2, "abs", 1.0, 0.42, 39),
  list("SL", "Figure S1&S2", "L", 4, 25, 10525, 39, 2, "abs", 1.4, 0.4, 17),
  list("SN", "Figure S1&S2", "N", 4, 42, 10564, 39, 2, "keep", 1.0, 0.52, 39),
  list("SO", "Figure S1&S2", "O", 4, 25, 10603, 39, 2, "abs", 0.86, 0.34, 22),
  list("F1B", "Figure 1", "B", 4, 90, 10656, 87, 0, "abs", 50.0, 39.0, 69),
  list("F1C", "Figure 1", "C", 4, 90, 10743, 87, 0, "abs", 123.0, 102.0, 70),
  list("F1E", "Figure 1", "E", 4, 90, 11004, 87, 2, "abs", 1.0, 0.8, 78),
  list("F1F", "Figure 1", "F", 4, 90, 11091, 87, 2, "abs", 2.3, 1.7, 85),
  list("F6B", "Figure 6", "B", 4, 90, 11352, 87, 2, "abs", 1.0, 0.7, 85),
  list("F6C", "Figure 6", "C", 4, 90, 11439, 87, 2, "abs", 2.6, 2.4, 87),
  list("F2B", "Figure 2", "B", 4, 42, 11700, 39, 2, "abs", 1.8, 1.9, 39),
  list("F2C", "Figure 2", "C", 4, 25, 11739, 39, 2, "abs", 3.2, 2.8, 13)
)

set.seed(75)
z <- rnorm(11800)
ok_all <- 0; exp_all <- 0; bad <- FALSE
for (r in recipe) {
  id <- r[[1]]; sheet <- r[[2]]; col <- r[[3]]; r0 <- r[[4]]; r1 <- r[[5]]; pos <- r[[6]]
  big_n <- r[[7]]; dec <- r[[8]]; neg <- r[[9]]; m <- r[[10]]; s <- r[[11]]; expect <- r[[12]]
  blk <- z[(pos + 1):(pos + big_n)]
  g <- m + s * as.vector(scale(blk))[1:(r1 - r0 + 1)]
  if (neg == "abs") g <- abs(g)
  pub <- as.numeric(cells[paste(sheet, paste0(col, r0:r1), sep = "|")])
  ok <- sum(abs(round(g, dec) - pub) < 1e-9)
  cat(sprintf("%s (%s %s%d:%s%d): %d of %d cells reproduced%s\n", id, sheet, col, r0, col, r1, ok, length(pub),
              if (ok == expect) "" else sprintf("  <-- expected %d", expect)))
  if (ok != expect) bad <- TRUE
  ok_all <- ok_all + ok; exp_all <- exp_all + expect
}
cat(sprintf("\n%d of %d claimed cells reproduced in R\n", ok_all, exp_all))
quit(status = if (!bad && ok_all == exp_all) 0 else 1)
