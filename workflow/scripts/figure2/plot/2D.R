# Figure 2D: the three gene groups on the x axis of 2C, in two parts sharing one x axis title. Above: the 2C volcano with
# the genes of each group in the group color over every other tested gene in grey. Below: the groups by the number of intestinal
# studies in which each gene is 2-fold up in EC (rows), the mixed genes (2 of 3 studies) in the middle row, with a
# sub-heading naming the rows. The plots are built in volcano_and_groups.R.

source(file.path(dirname(PLOT_SCRIPT), "volcano_and_groups.R"))
D_YTITLE <- "Intestinal studies with the gene\n2-fold up in EC"

draw_panel <- function() {
  plot_at(plot_V, "V_plot")
  text_at(D_YTITLE, at("D_ytitle")[["x"]], at("D_ytitle")[["y"]])
  plot_at(plot_D, "D_plot")
}
