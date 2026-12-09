# Figure 3D: for each published gene list of serotonin-producing SC-islet cells (SC-SICs), the share of the genes of each
# gene group in the top of the list (filled bar), with the share in the top of the SC-beta list of the same study as a
# dotted line (Liu 2025: gene programs; Fiancette 2026: clusters of the H1 and H3 lines).
T9 <- as.data.table(read_table("preprint_gene_lists.tsv"))
T9[, g := gene_set]
SRC <- c("Liu 2025: gene programs\nSC-SIC program, SC-beta program", "Fiancette 2026, H1 cells: clusters\nSC-SIC cluster, beta cluster",
         "Fiancette 2026, H3 cells: clusters\nSC-SIC cluster, beta cluster")
T9[, src := factor(SRC[match(paste(preprint, cell_line), c("Liu 2025 (preprint) H1 and HUES8 knockout village", "Fiancette 2026 (preprint) H1",
                                                           "Fiancette 2026 (preprint) H3"))], SRC)]
stopifnot(!anyNA(T9$src), nrow(T9) == 9L)
GSIZE <- c(G1 = 28L, G2 = 34L, G3 = 84L)
if (!all(T9$genes_in_set == GSIZE[T9$g])) stop("group sizes are not 28, 34, 84")
T9 <- T9[order(src, match(g, c("G1", "G2", "G3")))]
T9[, `:=`(n = genes_in_set, top = genes_meeting_rule, beta_top = sc_beta_genes_meeting_rule)]
T9[, `:=`(pct = 100 * top / n, bpct = 100 * beta_top / n, lab = sprintf("%d of %d", top, n), yn = as.numeric(factor(g, c("G3", "G2", "G1"))))]
pc <- ggplot(T9) +
  geom_rect(aes(xmin = 0, xmax = 100, ymin = yn - .34, ymax = yn + .34, colour = I(GROUP_COL[g])), fill = "white", linewidth = .35) +
  geom_rect(aes(xmin = 0, xmax = pct, ymin = yn - .34, ymax = yn + .34, fill = I(GROUP_COL[g])), colour = NA) +
  geom_segment(aes(x = bpct, xend = bpct, y = yn - .44, yend = yn + .44), colour = "grey15", linewidth = .6, lineend = "butt", linetype = "11") +
  geom_text(aes(x = 103, y = yn, label = lab), hjust = 0, size = PT / .pt, family = FONT) +
  facet_wrap(~src, nrow = 1) +
  scale_y_continuous(breaks = 1:3, labels = c("G3", "G2", "G1"), expand = expansion(add = .1)) +
  scale_x_continuous(breaks = seq(0, 100, 25), expand = expansion(add = c(1, 1))) +
  coord_cartesian(xlim = c(0, 100), clip = "off") +                # the count labels sit right of the 100% end
  labs(x = "Group genes in the top of the list (%)", y = NULL) + panel_theme() +
  theme(panel.grid.major.x = element_line(colour = GRID_COL, linewidth = .2), panel.spacing.x = unit(.50, "in"),
        strip.text = element_text(margin = margin(2, 0, 3, 0), lineheight = .95),
        axis.text.y = element_text(colour = "black", size = PT, margin = margin(0, 2, 0, 0)),
        plot.margin = margin(2, 36, 2, 2))
draw_D <- function() {
  .VH <<- D_H
  pushViewport(viewport(x = 0, y = unit(D_H - D_PLOT_H, "in"), width = unit(D_W, "in"), height = unit(D_PLOT_H, "in"), just = c("left", "bottom")))
  print(pc, newpage = FALSE); popViewport()
  ky <- D_PLOT_H + .10
  three_sq <- key_item("In the top of the SC-SIC list", .36, function(x, y) for (i in 1:3)
    grid.rect(XU(x + (i - 1) * .1), YU(y), width = unit(.085, "in"), height = unit(.085, "in"), just = c("left", "top"),
              gp = gpar(fill = GROUP_COL[[i]], col = NA)))
  dot_tick <- key_item("In the top of the SC-beta list of the same study", .11, function(x, y)
    grid.lines(XU(c(x + .04, x + .04)), YU(c(y - .02, y + .10)), gp = gpar(col = "grey15", lwd = 1.6, lineend = "butt", lty = "11")))
  key_row(list(sq_item("All genes of the group", "white", "grey45", .9), three_sq, dot_tick), 0, D_W, ky)
  key_row(list(text_item("Top of the list: Liu 2025, z score > 2; Fiancette 2026, among the first 500 markers")), 0, D_W, ky + .16)
}
draw_panel <- function() place_panel("D", D_W, D_H, draw_D)
