# Figure 3A: per sample, the median over the genes of each gene group of log2(1 + CPM), for every population, with four adult
# human brain populations (Siletti 2023, per donor) in their own block; the bar is the median of the samples.
M <- as.data.table(read_table("group_medians.tsv"))
MB <- as.data.table(read_table("brain_group_medians.tsv"))
stopifnot(all(MB$nuclei), setequal(unique(MB$pop), grep("^Brain ", names(POP_COL), value = TRUE)))
M <- rbindlist(list(M, MB), fill = TRUE)
ORD <- names(POP_COL)                                      # rows, top to bottom
stopifnot(setequal(unique(M$pop), ORD))
N_INT <- sum(ORD %in% c("Primary intestinal EC", "Other primary EEC", "HIO graft EC"))
NS <- M[g == "G1", .N, by = pop]; ROWLAB <- setNames(sprintf("%s (%d)", ORD, NS$N[match(ORD, NS$pop)]), ORD)
M[, `:=`(y = NR + 1 - match(pop, ORD), facet = factor(GLAB[g], GLAB))]
# Vertical spread within a row is for display only: one uniform draw per point (seed 1), in table order, except that the
# three points of HIO graft sample wt1.2 take the last three draws.
local({
  last <- M$pop == "HIO graft EC" & M$unit == "wt1.2"; stopifnot(sum(last) == 3L)
  v <- numeric(nrow(M)); set.seed(1); v[c(which(!last), which(last))] <- runif(nrow(M), -.2, .2)
  M[, yj := y + v]
})
setorder(M, nuclei)                                        # nuclei (open) drawn on top
MED <- M[, .(v = median(median_level)), by = .(y, facet)]
CHIP <- data.table(facet = factor(GLAB, GLAB), fill = GROUP_COL)
SEP <- NR + 1 - c(N_INT, N_INT + 4, N_INT + 6) - .5        # under the intestinal, SC-islet and adult islet rows
XMAX <- 8.6
pa <- ggplot(M, aes(median_level, yj)) +
  geom_rect(data = CHIP, aes(xmin = -Inf, xmax = Inf, ymin = NR + .62, ymax = NR + .86, fill = I(fill)), inherit.aes = FALSE) +
  annotate("segment", x = seq(0, 8, 2), xend = seq(0, 8, 2), y = .5, yend = NR + .5, colour = GRID_COL, linewidth = .2) +
  geom_hline(yintercept = SEP, colour = "grey70", linewidth = .3) +
  geom_errorbar(data = MED, aes(xmin = v, xmax = v, y = y), width = .78, linewidth = .6, colour = "grey15", orientation = "y", inherit.aes = FALSE) +
  geom_point(aes(colour = pop, shape = nuclei), size = 1.3, stroke = .55, fill = "white") +
  facet_wrap(~facet, nrow = 1) +
  scale_colour_manual(values = POP_COL) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21)) +
  scale_y_continuous(breaks = seq_len(NR), labels = rev(ROWLAB[ORD]), limits = c(.5, NR + .86), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, XMAX), breaks = seq(0, 8, 2), expand = expansion(mult = c(.02, .01))) +
  labs(x = expression("Median over the genes of the group, log"[2] * "(1 + CPM); one point per sample"), y = NULL) +
  panel_theme() + theme(panel.grid.major.x = element_blank(), panel.spacing.x = unit(.16, "in"), strip.text = element_text(margin = margin(1, 0, 1, 0)))
# bold row labels for the two populations the paper compares
bold_rows <- function(g) {
  if (inherits(g, "text") && length(g$label) > 0 && is.character(g$label)) {
    g$gp$fontface <- ifelse(grepl("^(Primary intestinal EC|SC-SIC) \\(", g$label), "bold", "plain"); g$gp$font <- NULL; return(g) }
  if (!is.null(g$children)) g$children <- do.call(gList, lapply(g$children, bold_rows))
  if (!is.null(g$grobs)) g$grobs <- lapply(g$grobs, bold_rows)
  g }
draw_A <- function() {
  .VH <<- A_H
  pushViewport(viewport(x = 0, y = unit(A_H - A_PLOT_H, "in"), width = unit(A_W, "in"), height = unit(A_PLOT_H, "in"), just = c("left", "bottom")))
  gt <- ggplotGrob(pa)
  for (i in which(grepl("^axis-l", gt$layout$name))) gt$grobs[[i]] <- bold_rows(gt$grobs[[i]])
  s <- gt$layout[gt$layout$name == "strip-t-1-1", ]; a <- gt$layout[gt$layout$name == "axis-l-1-1", ]
  hdr <- textGrob("Population (samples)", x = unit(1, "npc") - unit(2.8, "pt"), y = unit(1, "pt"), just = c("right", "bottom"), gp = gp(PT, "bold"))
  gt <- gtable::gtable_add_grob(gt, hdr, t = s$t, l = a$l, clip = "off", name = "row-header")
  gt <- gtable::gtable_add_rows(gt, unit(DESC_H, "in"), pos = s$t)                       # the plain line under each group header
  for (k in 1:3) { sk <- gt$layout[gt$layout$name == paste0("strip-t-", k, "-1"), ]
    gt <- gtable::gtable_add_grob(gt, desc_grob(GDESC[[k]]), t = sk$t + 1, l = sk$l, r = sk$r, clip = "off", name = paste0("desc-", k)) }
  grid.draw(gt)
  popViewport()
  key_row(list(dot_item("Whole cells"), dot_item("Single nuclei", open = TRUE), tick_item("Median of samples"),
               text_item("Brain: adult human brain, Siletti 2023")), 0, A_W, A_PLOT_H + .12)
}
draw_panel <- function() place_panel("A", A_W, A_H, draw_A)
