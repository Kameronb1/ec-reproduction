# Figure 2D key, below the panel, one entry per line: the color of each gene group (dots with a thin black outline, in
# the same proportion to the dot as in the panel) and the grey of the other tested genes.

GROUP_KEY <- c(G1 = "G1: EC genes low in SC-SICs", G2 = "G2: shared EC genes", G3 = "G3: SC-SIC-specific program")
# the group dots of the panel: ggplot size 1.5, stroke 0.15; outline lwd = stroke * .stroke / 2 over dot size = size * .pt + that
KEY_DOT_IN <- .085
KEY_EDGE_LWD <- local({ s <- 1.5 * (0.15 / 1.5) * .stroke / 2; s / (1.5 * .pt + s) * KEY_DOT_IN * 72 })
group_dot_item <- function(label, col) list(label = label, w_sym = .14, draw = function(x, y)
  grid.points(x = unit(x + .04, "in"), y = unit(H - y - .04, "in"), pch = 21, size = unit(KEY_DOT_IN, "in"), gp = gpar(col = "black", fill = col, lwd = KEY_EDGE_LWD)))

draw_panel <- function() { k <- at("D_key")
  key_grid(c(lapply(names(GROUP_KEY), function(g) group_dot_item(GROUP_KEY[[g]], GROUP_COLS[[g]])),
             list(dot_item("Other tested genes", "grey82"))), k[["x"]], k[["w"]], k[["y"]], ncol = 1) }
