# Figure 4B: median expression difference from primary intestinal EC (log2; dashed line) of SC-SIC, SC-beta and SC-alpha on
# the gene groups G1, G2 and G3, as an arrow from the start of each row (open circle) to its end; behind each arrow a pale bar
# spans the middle half of the group genes at the end. Rows are labeled by study and "Line: start -> end".

source(file.path(dirname(PLOT_SCRIPT), "page.R"))
draw_panel <- function() { draw_letter("B"); draw_gg() }
