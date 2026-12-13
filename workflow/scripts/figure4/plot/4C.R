# Figure 4C: promoter accessibility of each gene group as a percent of the typical gene promoter of the same cell type
# (median gene and middle half of the group genes), Zhu 2023 on days 21, 32 and 39 and Augsornworawat 2023 on days 33,
# 40 and 47, months 6 and 12 of culture and the graft pool median.

source(file.path(dirname(PLOT_SCRIPT), "page.R"))
draw_panel <- function() { draw_letter("C"); draw_D() }
