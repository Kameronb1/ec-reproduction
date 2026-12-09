# Supplementary Figure S8B: HTR1F (receptor), SLC6A4 (SERT, uptake), MAOA and MAOB (breakdown) in SC-beta (upper lane)
# and SC-alpha (lower lane) for the eight graft comparisons and three extended-culture comparisons of Figure 4: an arrow
# per comparison from the share of cells with a SoupX-corrected count of at least 0.5 at the start (start mark) to the
# graft or extended culture, each side the unweighted mean over its samples. Rows in the order and with the row text of
# Figure 4 (s8_rows.tsv: study, then line, start and end). Key and the single-nucleus footnote below.

ROWS_G <- c("A-HUES8", "A-WS4", "B-0-M1", "B-0-M3", "B-3-M6-CTRL", "B-3-M6-STZ", "H-10w", "P-TXP")   # graft rows
ROWS_C <- c("B-w0-w6", "P-w2-m6", "P-w2-m12")                                                      # extended-culture rows
ROWS_B <- c(ROWS_G, ROWS_C)
YPOS <- c(setNames(seq_along(ROWS_G), ROWS_G), setNames(length(ROWS_G) + c(1.75, 2.75, 3.75), ROWS_C))   # a gap before the culture rows
ROW_TEXT <- read.delim(file.path(dirname(PLOT_SCRIPT), "s8_rows.tsv"), check.names = FALSE, fileEncoding = "UTF-8")
stopifnot(!anyDuplicated(ROW_TEXT$id), setequal(ROW_TEXT$id, ROWS_B))
STUDY_B <- setNames(ROW_TEXT$study, ROW_TEXT$id); REST_B <- setNames(ROW_TEXT$row_text, ROW_TEXT$id)
SEC_B <- c(graft = "Grafts (in mice)", cult = "Extended culture (in vitro)")
GRP_B <- c(SC_BETA = "SC-beta", SC_ALPHA = "SC-alpha")
MEAS_B <- c(HTR1F = 'bolditalic("HTR1F")', SLC6A4 = 'bolditalic("SLC6A4")~bold("/ SERT")', MAOA = 'bolditalic("MAOA")', MAOB = 'bolditalic("MAOB")')
ROLE_B <- c(HTR1F = 'plain("(receptor)")', SLC6A4 = 'plain("(uptake)")', MAOA = 'plain("(breakdown)")', MAOB = 'plain("(breakdown)")')
BW <- read_table("panel_b_values.tsv")
stopifnot(setequal(BW$row, ROWS_B), nrow(BW) == 88)
BW <- BW[sort.list(paste(BW$row, BW$kind, BW$group, BW$gene, sep = "\r")), ]   # drawing order: by row, kind, group, gene
LB <- .21                                                        # SC-beta lane above, SC-alpha below
TICK_H <- .14                                                    # half-height of the start mark, row units
XPAD_B <- c(.06, .04)                                            # .06: a head ending near 0 is drawn whole
BW$y <- -(YPOS[BW$row] + ifelse(BW$group == "SC_BETA", -LB, LB))
BW$genef <- factor(MEAS_B[BW$gene], levels = MEAS_B)
BW$rolef <- factor(ROLE_B[BW$gene], levels = unique(ROLE_B))
BW$grpf <- factor(GRP_B[BW$group], levels = GRP_B)
BAND_B <- data.frame(y = -YPOS[ROWS_B[seq(1, length(ROWS_B), 2)]])        # row bands continue across both blocks
SEP_Y <- -(length(ROWS_G) + .875)                                # the dotted rule and "Extended culture (in vitro)"
HEAD_IN <- .045 * cos(28 * pi / 180)                             # arrowhead fill along the shaft, inches
LW_HEAD <- .1                                                    # thin head outline
KEY_START <- "Start"; KEY_END <- "Graft / extended culture"
NUC_NOTE <- "(nuclei): single-nucleus RNA sequencing
3-mo grafts (pooled): one of the three grafts not ambient-RNA-corrected"         # footnote, drawn as the plot caption
LABELS_B <- as.expression(c(list(bquote(bold(.(SEC_B[["graft"]])))),
                            lapply(ROWS_B, function(r) bquote(bold(.(STUDY_B[[r]])) * .(paste0(", ", REST_B[[r]])))),
                            list(bquote(bold(.(SEC_B[["cult"]]))))))
B_XLAB <- "Cells with an ambient-RNA-corrected count of at least 0.5 (%, mean over samples)"
TICK_KEY_IN <- .072                                              # the Start key mark: as tall as the drawn marks
KEY_START_W <- .06                                               # narrow key box, so the mark sits beside its word
# key glyphs drawn like the data: shaft to the base of the head, then the closed head with the thin mitered outline
draw_key_arrow_b <- function(data, params, size) {
  col <- scales::alpha(data$colour %||% "grey25", data$alpha %||% 1)
  tip <- unit(.9, "npc"); base <- tip - unit(HEAD_IN, "in")
  grid::gTree(children = grid::gList(
    grid::segmentsGrob(x0 = unit(.1, "npc"), x1 = base, y0 = .5, y1 = .5, gp = grid::gpar(col = col, lwd = .45 * .pt, lineend = "butt")),
    grid::segmentsGrob(x0 = base, x1 = tip, y0 = .5, y1 = .5, arrow = arrow(length = unit(.045, "in"), angle = 28, type = "closed"),
                       gp = grid::gpar(col = col, fill = col, lwd = LW_HEAD * .pt, linejoin = "mitre", lineend = "butt")))) }
draw_key_tick_b <- function(data, params, size) {
  col <- scales::alpha(data$colour %||% "grey25", data$alpha %||% 1)
  grid::segmentsGrob(x0 = .5, x1 = .5, y0 = unit(.5, "npc") - unit(TICK_KEY_IN / 2, "in"), y1 = unit(.5, "npc") + unit(TICK_KEY_IN / 2, "in"),
                     gp = grid::gpar(col = col, lwd = .6 * .pt, lineend = "butt")) }
# head: the length of the arrowhead in data units; a change shorter than it is drawn as the head alone, with no start mark
mkB <- function(head) {
  BW$long <- abs(BW$share_after - BW$share_before) > head
  BW$shaft_end <- BW$share_after - sign(BW$share_after - BW$share_before) * head
  ggplot(BW) +
  geom_rect(data = BAND_B, aes(ymin = y - .5, ymax = y + .5), xmin = -Inf, xmax = Inf, inherit.aes = FALSE, fill = BAND_FILL) +
  geom_hline(yintercept = SEP_Y, colour = "#9A9A9A", linetype = "dotted", linewidth = .3) +
  geom_segment(aes(x = share_before, xend = share_after, y = y, yend = y, colour = grpf), key_glyph = draw_key_arrow_b,   # heads
               arrow = arrow(length = unit(.045, "in"), angle = 28, type = "closed"), linewidth = LW_HEAD, linejoin = "mitre") +
  geom_segment(data = BW[BW$long, ], aes(x = share_before, xend = shaft_end, y = y, yend = y, colour = grpf), linewidth = .45, lineend = "butt", show.legend = FALSE) +   # shafts
  geom_segment(data = BW[BW$long, ], aes(x = share_before, xend = share_before, y = y - TICK_H, yend = y + TICK_H, colour = grpf),   # start marks
               linewidth = .6, lineend = "butt", show.legend = FALSE) +
  geom_segment(aes(x = share_before, xend = share_after, y = y, yend = y, linetype = KEY_END), alpha = 0, key_glyph = draw_key_arrow_b,   # key only
               arrow = arrow(length = unit(.045, "in"), angle = 28, type = "closed"), linewidth = .45) +
  geom_segment(data = BW[1, ], aes(x = share_before, xend = share_before, y = y, yend = y, linewidth = KEY_START), alpha = 0, key_glyph = draw_key_tick_b) +   # key only
  scale_colour_manual(values = c("SC-beta" = COL[["beta"]], "SC-alpha" = COL[["alpha"]]), name = NULL) +
  scale_linetype_manual(values = setNames("solid", KEY_END), name = NULL) +
  scale_linewidth_manual(values = setNames(.6, KEY_START), name = NULL) +
  guides(linewidth = guide_legend(order = 1, override.aes = list(alpha = 1, colour = "grey25"), theme = theme(legend.key.width = unit(KEY_START_W, "in"))),
         linetype = guide_legend(order = 2, override.aes = list(alpha = 1, colour = "grey25")),
         colour = guide_legend(order = 3)) +
  facet_grid(. ~ genef + rolef, labeller = label_parsed) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1), minor_breaks = c(.25, .75), labels = c("0", "50", "100"), expand = expansion(add = XPAD_B)) +
  scale_y_continuous(breaks = c(0, -YPOS[ROWS_B], SEP_Y), labels = LABELS_B, expand = expansion(add = c(.5, .8))) +
  labs(x = B_XLAB, y = NULL, caption = NUC_NOTE) +
  theme_panel() +
  theme(strip.text.x = element_text(face = "plain", size = HD, hjust = .5, margin = margin(0, 0, 2, 0)),
        axis.text.y = element_text(colour = "black", size = TX, hjust = 1, margin = margin(r = 3)), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), panel.spacing.x = unit(.1, "in"),
        panel.grid.minor.x = element_line(colour = GRID_COL, linewidth = .2),
        legend.position = "bottom", legend.location = "plot", legend.justification = "left", legend.box = "horizontal", legend.box.just = "left",
        legend.key.size = unit(.11, "in"), legend.key.width = unit(.22, "in"), legend.key.spacing.x = unit(.15, "in"), legend.spacing.x = unit(.15, "in"),
        legend.text = element_text(colour = "black", size = TX, margin = margin(l = 3)),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(4, 0, 0, 0),
        plot.caption = element_text(hjust = 0, colour = "black", size = TX, margin = margin(t = 3), lineheight = 1.05), plot.caption.position = "plot",
        plot.margin = margin(0, 2, 2, 2)) }
# the length of the arrowhead in data units: HEAD_IN over the width of one facet, measured on the open device
ARROW <- HEAD_IN * (1 + sum(XPAD_B)) / facet_w_in(ggplotGrob(mkB(0)), B_W)
plot_B <- mkB(ARROW)

draw_panel <- function() {
  draw_letter("B", B_TOP)
  draw_at(ggplotGrob(plot_B), B_X, B_TOP + .02, B_W, B_H)
}
