# Figure 3C: the 28 G3 genes with the largest SC-SIC minus intestinal EC difference (logFC of the Figure 2C donor fit),
# left to right by that difference, in each primary intestinal EC and SC-SIC study: log2(1 + CPM) of counts pooled over
# the samples of the study, with the color key shared with 3B.
draw_C <- function() {
  .VH <<- C3_H
  grid.points(XU(.09), YU(B_HEAD + .06), pch = 16, size = unit(.09, "in"), gp = gpar(col = GROUP_COL[["G3"]]))
  grid.text(GLAB[["G3"]], XU(.17), YU(B_HEAD + .06), just = c("left", "centre"), gp = gp(PT, "bold"))
  grid.text(G3_SUB, XU(.17 + LB$g3_w + .08), YU(B_HEAD + .06), just = c("left", "centre"), gp = gp(PT))
  draw_block(LV3, B3$gene)
  # color key under the row labels, beside the gene names
  y0 <- BOT + .06
  grid.text(expression("Expression, log"[2]*"(1 + CPM),"), XU(.04), YU(y0), just = c("left", "top"), gp = gp())
  grid.text("counts pooled per study", XU(.04), YU(y0 + .14), just = c("left", "top"), gp = gp())
  bw <- 1.05; yb <- y0 + .38
  ramp_bar(lv_col(seq(LV_RANGE[1], LV_RANGE[2], length.out = 256)), .04, yb, bw)
  br <- seq(0, LV_RANGE[2], 4); bx <- .04 + (br - LV_RANGE[1]) / diff(LV_RANGE) * bw
  grid.segments(XU(bx), YU(yb + .085), XU(bx), YU(yb + .085 - .025), gp = gpar(col = "white", lwd = .8))
  grid.text(br, XU(bx), YU(yb + .085 + .035), just = c("centre", "top"), gp = gp())
}
draw_panel <- function() place_panel("C", B_W, C3_H, draw_C)
