# Supplementary Figure S8A: every serotonin receptor gene (HTR1A to HTR7) and SLC6A4 (SERT, the uptake transporter) in
# beta, alpha and delta cells: the share of cells of each study with the gene detected after SoupX correction (corrected
# count of at least 0.5, as in Figure 1D and S8B), SC-islet studies in the upper lane and adult islet studies in the
# lower lane of each gene (groups of at least 30 cells, the cells of Figure 1D). A grey line spans the studies; the
# square-root x axis spreads out the low shares. HTR1F and SLC6A4 are in bold. Column headers count studies and cells
# (panel_a_header_counts.tsv); key below.

RECEPTORS <- c("HTR1A", "HTR1B", "HTR1D", "HTR1E", "HTR1F", "HTR2A", "HTR2B", "HTR2C", "HTR3A", "HTR3B", "HTR3C", "HTR3D",
               "HTR3E", "HTR4", "HTR5A", "HTR6", "HTR7")
GENES_A <- c(RECEPTORS, "SLC6A4")
A <- read_table("panel_a_values.tsv")
stopifnot(nrow(A) == 414, all(A$source %in% c("SC-islet", "adult islet")))
A$cell <- sub("^(SC-|Adult )", "", A$grp)
A <- A[order(A$source != "SC-islet", A$study, match(A$cell, names(COL)), match(A$gene, GENES_A)), ]   # drawing order
gy <- setNames(seq_along(GENES_A), GENES_A); gy["SLC6A4"] <- gy["SLC6A4"] + 1   # a gap before the uptake gene
SEP_A <- gy[["HTR7"]] + 1                                        # the dotted rule and the "Uptake" label
LANE <- .22                                                      # SC-islet lane above, adult islet lane below each gene
A$y <- -(gy[A$gene] + ifelse(A$source == "SC-islet", -LANE, LANE))
# header counts: studies; cells
HC <- read_table("panel_a_header_counts.tsv")
cnt <- function(cl, src) { d <- HC[HC$cell == cl & HC$source == src, ]; stopifnot(nrow(d) == 1)
  sprintf("%d; %s", d$studies, trimws(format(d$cells, big.mark = ","))) }
HEAD_SC <- setNames(sprintf("SC-%s (%s)", names(COL), vapply(names(COL), cnt, "", src = "SC-islet")), names(COL))
HEAD_AD <- setNames(sprintf("Adult %s (%s)", names(COL), vapply(names(COL), cnt, "", src = "adult islet")), names(COL))
STRIP <- sprintf('atop("%s", "%s")', HEAD_SC, HEAD_AD)
A$mark <- factor(ifelse(A$source == "adult islet", "adult", ifelse(A$nucleus, "nucleus", "cell")), levels = c("cell", "nucleus", "adult"))
A$fillkey <- ifelse(A$mark == "nucleus", "white", A$cell)
RGA <- do.call(rbind, lapply(split(A, list(A$gene, A$cell, A$source), drop = TRUE), function(e)     # range across studies
  data.frame(cell = e$cell[1], source = e$source[1], gene = e$gene[1], y = e$y[1], lo = min(e$share), hi = max(e$share))))
labA <- lapply(GENES_A, function(g) if (g %in% c("HTR1F")) bquote(bolditalic(.(g))) else
  if (g == "SLC6A4") quote(bolditalic("SLC6A4") ~ bold("/ SERT")) else bquote(italic(.(g))))
BAND_A <- data.frame(y = -gy[seq(1, length(RECEPTORS), 2)])     # shaded bands behind every other receptor
KEY_A <- c(cell = "SC-islet study (single-cell)", nucleus = "SC-islet study (single-nucleus)", adult = "Adult islet study")
KEY_RANGE <- "Range across studies"
PT_FILLED <- c(size = 1.35, stroke = .22); PT_RING <- c(size = 1.9, stroke = .45)
# column headers: cell type in bold, counts plain (vphantom: the same depth for every header)
CELL_HEAD <- c(beta = "Beta cells", alpha = "Alpha cells", delta = "Delta cells")
CF <- setNames(sprintf('bold("%s") * vphantom(bold("p"))', CELL_HEAD), names(COL))
NF <- setNames(STRIP, names(COL))
A$cellf <- factor(CF[A$cell], levels = CF); A$countf <- factor(NF[A$cell], levels = NF)
RGA$cellf <- factor(CF[RGA$cell], levels = CF); RGA$countf <- factor(NF[RGA$cell], levels = NF)
A_PTS <- A[A$mark != "nucleus", ]; A_RING <- A[A$mark == "nucleus", ]
A_XLAB <- "Cells with the transcript detected after ambient-RNA correction (%, square-root scale)"
plot_A <- ggplot(A, aes(share, y)) +
  geom_rect(data = BAND_A, aes(ymin = y - .5, ymax = y + .5), xmin = -Inf, xmax = Inf, inherit.aes = FALSE, fill = BAND_FILL) +
  geom_hline(yintercept = -SEP_A, colour = "#9A9A9A", linetype = "dotted", linewidth = .3) +
  geom_segment(data = RGA, aes(x = lo, xend = hi, y = y, yend = y, linetype = KEY_RANGE), inherit.aes = FALSE, colour = "grey70", linewidth = .3) +
  geom_point(data = A_PTS, aes(shape = mark, fill = fillkey), colour = "black", size = PT_FILLED[["size"]], stroke = PT_FILLED[["stroke"]]) +
  geom_point(data = A_RING, aes(shape = mark), fill = NA, colour = "black", size = PT_RING[["size"]], stroke = PT_RING[["stroke"]]) +  # hollow ring, drawn last
  scale_fill_manual(values = c(COL, white = "white"), guide = "none") +
  scale_shape_manual(values = c(cell = 21, nucleus = 21, adult = 23), labels = KEY_A, name = NULL, drop = FALSE) +
  scale_linetype_manual(values = setNames("solid", KEY_RANGE), name = NULL) +
  guides(shape = guide_legend(order = 1, nrow = 1, override.aes = list(fill = c("grey45", NA, "grey45"), colour = "black",
                                                             size = c(PT_FILLED[["size"]], PT_RING[["size"]], PT_FILLED[["size"]]),
                                                             stroke = c(PT_FILLED[["stroke"]], PT_RING[["stroke"]], PT_FILLED[["stroke"]]))),
         linetype = guide_legend(order = 2, override.aes = list(colour = "grey70", linewidth = .3))) +
  facet_grid(. ~ cellf + countf, labeller = label_parsed) +
  scale_x_continuous(trans = "sqrt", limits = c(0, 1), breaks = c(0, .01, .05, .1, .25, .5, 1),
                     labels = c("0", "1", "5", "10", "25", "50", "100"), expand = expansion(add = c(.035, .03))) +
  scale_y_continuous(breaks = c(0, -gy, -SEP_A), labels = as.expression(c(list(quote(bold("Receptors"))), labA, list(quote(bold("Uptake"))))),
                     expand = expansion(add = c(.55, .75))) +
  labs(x = A_XLAB, y = NULL) +
  theme_panel() +
  theme(strip.text.x = element_text(face = "plain", size = HD, hjust = .5, margin = margin(0, 0, 2, 0)),
        axis.text.y = element_text(colour = "black", size = TX, hjust = 1, margin = margin(r = 3)), axis.ticks.y = element_blank(),
        axis.line.y = element_line(colour = "black", linewidth = .35), panel.spacing.x = unit(.22, "in"),
        legend.position = "bottom", legend.justification = "center", legend.key.size = unit(.11, "in"), legend.key.width = unit(.22, "in"),
        legend.key.spacing.x = unit(.15, "in"), legend.spacing.x = unit(.25, "in"),
        legend.text = element_text(colour = "black", size = TX, margin = margin(l = 3)),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(6, 0, 0, 0), plot.margin = margin(0, 8, 2, 2))

# A small header names the counts of the column headers: right edge on that of the row labels, bottom on the count line.
draw_panel <- function() {
  g <- ggplotGrob(plot_A)
  g <- gtable::gtable_add_grob(g, textGrob("(studies; cells)", x = unit(1, "npc") - unit(2.52, "pt"), y = unit(5.0, "pt"),
                                           hjust = 1, vjust = 0, gp = gpar(fontfamily = FONT, fontsize = TX, col = "black")),
                               t = min(g$layout$t[grepl("^strip-t", g$layout$name)]), l = min(g$layout$l[grepl("^axis-l", g$layout$name)]),
                               clip = "off", name = "row-label-header")
  draw_letter("A", A_TOP)
  draw_at(g, A_X, A_TOP + .02, A_W, A_H)
}
