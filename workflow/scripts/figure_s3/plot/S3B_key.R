# Figure S3B key, below S3B: the point kinds S3B draws (group alone, group with its mixed genes), the adjusted p = 0.05
# line, and bold and plain term names (bold: also drawn in Figure 2E). Built in enrichment_panels.R.

source(file.path(dirname(PLOT_SCRIPT), "enrichment_panels.R"))

draw_panel <- function() draw_key(key_for(PB$pd$D), yK)
