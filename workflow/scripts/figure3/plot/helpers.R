# Drawing helpers shared by the Figure 3 panels (3A-3D): text sizes, colors, the plot theme, key shapes, the heat map
# geometry of 3B and 3C, and the page layout. Sourced by workflow/scripts/common/draw_panel.R, which defines the page
# size W x H (inches), DPI and read_table(). Each panel is drawn at its place on the Figure 3 page, with its letter.
suppressPackageStartupMessages({ library(grid); library(ggplot2); library(data.table) })

FONT <- "Arial"; PT <- 7.5; PT_GENE <- 7
GRID_COL <- "#E4E4E4"
GROUP_COL <- c(G1 = "#43A5B6", G2 = "#A89A2E", G3 = "#B4553F")                      # gene groups
POP_COL <- c("Primary intestinal EC" = "#43A5B6", "Other primary EEC" = "#8C8C8C", "HIO graft EC" = "#6943AC",
             "SC-SIC" = "#AA3377", "SC-beta" = "#4477AA", "SC-alpha" = "#117733", "SC-delta" = "#AE8C44",
             "Adult islet beta" = "#1C3A63", "Adult islet alpha" = "#0B4F26",
             "Brain serotonin neurons" = "#222222", "Brain dopamine neurons" = "#4D4D4D", "Brain GABA neurons, thalamus" = "#7A7A7A",
             "Brain oligodendrocytes" = "#7A5C48")

# the gene groups as named in the figures, with one plain line under each 3A header
GLAB <- c(G1 = "G1: EC genes low in SC-SICs (28)", G2 = "G2: shared EC genes (34)", G3 = "G3: SC-SIC-specific program (84)")
GDESC <- c(G1 = "intestinal and receptor genes", G2 = "includes the four markers", G3 = "enriched for synaptic genes")

# R caches the height of "M" per device; measuring at an unused size clears it, so text lands the same on every device
reset_metric_cache <- function() {
  pushViewport(viewport(gp = gpar(fontfamily = FONT, fontsize = 1.234))); convertHeight(stringHeight("M"), "in"); popViewport()
}

panel_theme <- function() theme_minimal(base_family = FONT, base_size = PT) + theme(
  text = element_text(colour = "black", size = PT), axis.text = element_text(colour = "black", size = PT),
  axis.title = element_text(colour = "black", size = PT), strip.text = element_text(colour = "black", size = PT, face = "bold", hjust = 0),
  legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
  panel.grid.major.x = element_line(colour = GRID_COL, linewidth = .2),
  axis.line.x = element_line(colour = "black", linewidth = .35), axis.ticks.x = element_line(colour = "black", linewidth = .3),
  axis.ticks.length = unit(1.3, "pt"), plot.margin = margin(2, 6, 2, 2))

# grid text and shapes with inches measured from the top-left of the current viewport (height .VH)
.VH <- NA_real_
YU <- function(y) unit(.VH - y, "in"); XU <- function(x) unit(x, "in")
gp <- function(pt = PT, face = "plain", ...) gpar(fontfamily = FONT, fontsize = pt, fontface = face, col = "black", ...)
str_in <- function(s, pt = PT, face = "plain") {
  pushViewport(viewport(gp = gpar(fontfamily = FONT, fontsize = pt, fontface = face))); on.exit(popViewport())
  vapply(s, function(z) convertWidth(stringWidth(z), "in", valueOnly = TRUE), 0, USE.NAMES = FALSE)
}
with_measure <- function(expr) { f <- tempfile(fileext = ".png"); png(f, 7.5, 10, units = "in", res = 600, type = "cairo")
  on.exit({ dev.off(); unlink(f) }); force(expr) }

# a color ramp 0.085 in tall
ramp_bar <- function(cols, x, y, w)
  grid.raster(matrix(cols, nrow = 1), XU(x), YU(y), width = unit(w, "in"), height = unit(.085, "in"), just = c("left", "top"), interpolate = TRUE)

# key items drawn as shapes (symbol from x, row top y, label after w_sym) and a centered row of them
key_item <- function(label, w_sym, draw) list(label = label, w_sym = w_sym, draw = draw)
key_row <- function(items, left, width, y, gap = .16) {
  widths <- vapply(items, function(it) it$w_sym + str_in(it$label), 0)
  x <- left + (width - (sum(widths) + gap * (length(items) - 1))) / 2
  if (x < left - 1e-6) stop("key row wider than its box: ", round(sum(widths) + gap * (length(items) - 1), 3), " > ", width)
  for (i in seq_along(items)) { items[[i]]$draw(x, y)
    grid.text(items[[i]]$label, XU(x + items[[i]]$w_sym), YU(y + .0425), just = c("left", "centre"), gp = gp())
    x <- x + widths[i] + gap }
}
sq_item <- function(label, fill, col = NA, lwd = .5) key_item(label, .14, function(x, y)
  grid.rect(XU(x), YU(y), width = unit(.085, "in"), height = unit(.085, "in"), just = c("left", "top"), gp = gpar(fill = fill, col = col, lwd = lwd)))
text_item <- function(label) key_item(label, 0, function(x, y) NULL)      # a plain note in a key row
dot_item <- function(label, open = FALSE) key_item(label, .14, function(x, y)
  grid.points(XU(x + .0425), YU(y + .0425), pch = if (open) 21 else 16, size = unit(.08, "in"), gp = gpar(col = "grey25", fill = "white", lwd = .9)))
tick_item <- function(label) key_item(label, .11, function(x, y)
  grid.lines(XU(c(x + .04, x + .04)), YU(c(y - .005, y + .09)), gp = gpar(col = "grey15", lwd = 1.6, lineend = "butt")))

# a panel letter, 11 pt bold, top-left at (x, y) page inches
letter_at <- function(l, x, y) grid.text(l, x = unit(x, "in"), y = unit(H - y, "in"), just = c("left", "top"), gp = gp(11, "bold"))

# =============================== 3B and 3C: the G1 and G3 heat maps (genes as columns, studies as rows) ===============================
# Rows: the primary intestinal EC and SC-SIC studies in the shared study order. 3B: the 28 G1 genes in the order of
# g1_pooled_levels.tsv. 3C: the 28 G3 genes with the largest SC-SIC minus intestinal EC difference (logFC of the Figure 2C
# donor fit), left to right by that difference. Both heat maps share one color scale.
COLS <- data.table(study = c("Elmentaite 2020 + 2021", "Egozi 2021", "Hickey 2023", "Augsornworawat 2020",
                             "Balboa 2022", "Du 2022", "Augsornworawat 2023", "Zhu 2023", "Siehler 2024"),
                   pop = c(rep("Primary intestinal EC", 3), rep("SC-SIC", 6)))
COLS[, label := study][study %in% c("Hickey 2023", "Augsornworawat 2023"), label := paste(study, "(nuclei)")]
HDR <- c("Primary intestinal EC" = "Primary\nintestinal EC", "SC-SIC" = "SC-SIC")
COLS[, grp := as.integer(factor(pop, unique(pop)))]
B <- as.data.table(read_table("g1_pooled_levels.tsv"))
LV <- as.matrix(B[, COLS$study, with = FALSE])                        # 28 G1 genes x 9 studies (drawn transposed)
B3 <- as.data.table(read_table("g2_g3_pooled_levels.tsv", figure = "figure_s2"))[g == "G3"]
FIT <- as.data.table(read_table("donor_fit.tsv.gz", figure = "figure2"))
B3[, difference := FIT$logFC[match(gene, FIT$gene)]]
if (nrow(B3) != 84L || anyNA(B3$difference) || any(B3$difference <= 0)) stop("expected 84 G3 genes, all higher in SC-SICs")
B3 <- B3[order(-difference)][1:28]
LV3 <- as.matrix(B3[, COLS$study, with = FALSE])                      # 28 G3 genes x 9 studies
LV_RANGE <- c(0, ceiling(max(LV, LV3)))                               # one color scale for both heat maps
MAGMA <- viridisLite::magma(256, begin = .08, end = .96); MAGMA_AT <- seq(0, 1, length.out = 256)^1.5
lv_col <- function(v) scales::gradient_n_pal(MAGMA, MAGMA_AT, "Lab")(scales::rescale(v, from = LV_RANGE))
B_W <- 7.3
G3_SUB <- "28 of 84 shown: the largest SC-SIC minus intestinal EC differences"
LB <- with_measure(list(gene_w = max(str_in(B$gene, PT_GENE, "italic")), gene3_w = max(str_in(B3$gene, PT_GENE, "italic")),
                        lab_w = max(str_in(COLS$label, PT_GENE)),
                        hdr_w = max(unlist(lapply(strsplit(HDR, "\n"), function(s) str_in(s, PT, "bold")))),
                        g3_w = str_in(GLAB[["G3"]], PT, "bold"),
                        t1_w = str_in("Expression, log2(1 + CPM),"), t2_w = str_in("counts pooled per study")))
B_GX <- .04 + LB$hdr_w                                               # right edge of the group names
B_BARX <- B_GX + .06                                                 # group color bar (0.07 in wide)
HM_X <- B_BARX + .07 + .06 + LB$lab_w + .05                          # left edge of the heat map
CW <- min(.19, (B_W - HM_X - .02) / nrow(B))                         # column width
RH <- .13; GAPR <- .06                                               # row height, gap between the two population blocks
if (CW < .16 || RH < .11) stop("heat map cells too small")
B_HEAD <- .04; B_T <- .24                                            # header line, then the grid
ROWS <- B_T + (seq_len(nrow(COLS)) - 1) * RH + (COLS$grp - 1) * GAPR  # top of each study row
BOT <- max(ROWS) + RH
GENE_ROT <- 45; SN <- sin(GENE_ROT * pi / 180); CS <- cos(GENE_ROT * pi / 180)
GENE_EM <- PT_GENE / 72.27                                           # one em of the gene names
GENE_X <- HM_X + (seq_len(nrow(B)) - .5) * CW
NAME_DY <- .04 + GENE_EM / 2 * CS                                    # the top corner of a name clears the grid by 0.04 in
name_room <- function(w) NAME_DY + w * SN + GENE_EM / 2 * CS         # grid bottom to the lowest ink of the longest name
if (CW * SN - GENE_EM < .025) stop("angled gene names would touch")
KEY_H <- .14 + .14 + .10 + .085 + .16                                 # two title lines, gap, ramp, tick labels
KEY_RIGHT <- .04 + max(LB$t1_w, LB$t2_w, 1.05 + with_measure(str_in("12")) / 2)
NAME_LEFT3 <- min(GENE_X - with_measure(str_in(B3$gene, PT_GENE, "italic")) * CS - GENE_EM / 2 * SN)
if (KEY_RIGHT > NAME_LEFT3 - .08 || KEY_RIGHT > HM_X - .05) stop("3C color key reaches the gene names or the heat map")
B_H <- BOT + name_room(LB$gene_w) + .02                               # 3B ends under the G1 gene names
C3_H <- BOT + max(name_room(LB$gene3_w), .06 + KEY_H) + .02           # 3C ends under the G3 gene names or the key
draw_block <- function(lv, genes) {
  for (j in seq_len(nrow(COLS)))
    grid.rect(XU(GENE_X), YU(ROWS[j] + RH / 2), width = unit(CW, "in"), height = unit(RH, "in"),
              gp = gpar(fill = lv_col(lv[, j]), col = "white", lwd = .2 * 72.27 / 25.4))
  for (k in unique(COLS$grp)) { i <- which(COLS$grp == k); yt <- min(ROWS[i]); hh <- length(i) * RH
    grid.rect(XU(HM_X), YU(yt), width = unit(length(genes) * CW, "in"), height = unit(hh, "in"), just = c("left", "top"), gp = gpar(fill = NA, col = "grey75", lwd = .45))
    grid.rect(XU(B_BARX), YU(yt), width = unit(.07, "in"), height = unit(hh, "in"), just = c("left", "top"), gp = gpar(fill = POP_COL[[COLS$pop[i[1]]]], col = NA))
    grid.text(HDR[[COLS$pop[i[1]]]], XU(B_GX), YU(yt + hh / 2), just = c("right", "centre"), gp = gp(PT, "bold", lineheight = .9)) }
  grid.text(COLS$label, XU(HM_X - .05), YU(ROWS + RH / 2), just = c("right", "centre"), gp = gp(PT_GENE))
  grid.text(genes, XU(GENE_X), YU(BOT + NAME_DY), rot = GENE_ROT, just = c("right", "centre"), gp = gp(PT_GENE, "italic"))
}

# =============================== page layout ===============================
# 3A height: 13 population rows of 0.205 in, the header band (bold group name and one plain line under it) and the key.
desc_grob <- function(s) ggplot2::element_grob(element_text(family = FONT, size = PT, colour = "black", face = "plain", hjust = 0, vjust = 1,
                                                            margin = margin(1.5, 0, 3, 0)), label = s, margin_y = TRUE)
DESC_H <- with_measure(max(vapply(GDESC, function(s) convertHeight(grobHeight(desc_grob(s)), "in", valueOnly = TRUE), 0)))
DESC_H <- ceiling(DPI * (DESC_H - 2 / 72.27)) / DPI + 2 / 72.27      # whole-pixel shift of everything below the header band
NR <- length(POP_COL)
A_ROW <- .205; A_W <- 7.3; A_PLOT_H <- .52 + (NR + .36) * A_ROW + DESC_H - 2 / 72.27; A_H <- A_PLOT_H + .30
D_W <- 7.3; D_PLOT_H <- 1.22; D_KEY_H <- .42; D_H <- D_PLOT_H + D_KEY_H
# panels stacked full width from 0.08 in, 0.20 in from the left edge; letters at 0.02 in from the left edge
TOP <- .08; LW <- .20
PAGE_Y <- c(A = TOP, B = TOP + A_H + .12)
PAGE_Y[["C"]] <- PAGE_Y[["B"]] + B_H + .06
PAGE_Y[["D"]] <- PAGE_Y[["C"]] + C3_H + .12
# draw one panel (w x h inches, drawn by draw()) at its page place, then its letter
place_panel <- function(letter, w, h, draw) {
  reset_metric_cache()
  y <- PAGE_Y[[letter]]
  pushViewport(viewport(x = unit(LW, "in"), y = unit(H - y - h, "in"), width = unit(w, "in"), height = unit(h, "in"), just = c("left", "bottom")))
  draw(); popViewport()
  letter_at(letter, .02, y + .02)
}
