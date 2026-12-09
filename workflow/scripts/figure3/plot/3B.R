# Figure 3B: the 28 G1 genes (columns) in each primary intestinal EC and SC-SIC study (rows): log2(1 + CPM) of counts
# pooled over the samples of the study. The color scale is shared with 3C and its key is drawn under 3C.
draw_B <- function() {
  .VH <<- B_H
  grid.points(XU(.09), YU(B_HEAD + .06), pch = 16, size = unit(.09, "in"), gp = gpar(col = GROUP_COL[["G1"]]))
  grid.text(GLAB[["G1"]], XU(.17), YU(B_HEAD + .06), just = c("left", "centre"), gp = gp(PT, "bold"))
  draw_block(LV, B$gene)
}
draw_panel <- function() place_panel("B", B_W, B_H, draw_B)
