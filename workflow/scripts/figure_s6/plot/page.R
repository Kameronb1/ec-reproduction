# The Supplementary Figure S6 page, shared by its panel scripts: the tables, the measured layout and one drawing function
# per panel. Each panel script sources this file and draws its own part.
#   A  the four-marker score in grafts and extended culture (four_marker.R)
#   B  the 26 Reactome cholesterol-synthesis genes: change from the earlier in vitro samples in 8 grafts and 5 comparisons
#      kept in culture, per cell type (tiles; colors end at +-3 log2; a dot where the mean change is at least 0.5 log2 with
#      the same sign in every earlier and later sample pair), and the median change of each row (bars and values). Balboa 2022
#      week 0 -> week 3 is in the table but not drawn.
#   C  promoter openness of G1-G3 as a percent of the typical promoter of the same cell type, Hickey 2023 primary
#      intestinal EC and other enteroendocrine cells, by region; the axis of Figure 4C
#   D  promoter change after grafting (Augsornworawat 2023, day 33 -> graft pool) against 10,000 random gene sets; the
#      percent scale of Figure 4D (4D draws the distal rows of the same table)
# Positions are in inches from the top-left corner of the page. The layout is measured on a cairo device of the page size.

text_arrow <- function(s, x, y, just = "left") {             # text on the baseline y, each arrow drawn bold
  parts <- strsplit(s, "→", fixed = TRUE)[[1]]; if (endsWith(s, "→")) parts <- c(parts, "")
  runs <- c(rbind(parts, c(rep("→", length(parts) - 1L), "")))[seq_len(2L * length(parts) - 1L)]
  faces <- rep(c("plain", "bold"), length.out = length(runs)); w <- mapply(str_in, runs, 7, faces)
  if (just == "right") x <- x - sum(w)
  for (k in seq_along(runs)) { x0 <- x + sum(w[seq_len(k - 1L)])
    if (runs[k] == "→") grid.lines(x = unit(x0 + w[k] * c(.10, .90), "in"), y = unit(rep(H - y + .034, 2), "in"),
                                     arrow = arrow(angle = 25, length = unit(.032, "in"), type = "closed"),
                                     gp = gpar(col = "black", fill = "black", lwd = 1.1, linejoin = "mitre"))
    else if (nzchar(runs[k])) text_bl(runs[k], x0, y) } }
rect_in <- function(x0, x1, y0, y1, fill, col = NA, lwd = .5, alpha = 1)   # page inches, y down from the top
  grid.rect(unit(x0, "in"), unit(H - y0, "in"), width = unit(x1 - x0, "in"), height = unit(y1 - y0, "in"), just = c("left", "top"),
            gp = gpar(fill = fill, col = col, lwd = lwd, alpha = alpha, linejoin = "mitre"))
seg_in <- function(x0, y0, x1, y1, col = "black", lwd = .5, lty = 1)
  grid.segments(unit(x0, "in"), unit(H - y0, "in"), unit(x1, "in"), unit(H - y1, "in"), gp = gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
minus <- function(s) gsub("-", "−", s, fixed = TRUE)

# ---- text -----------------------------------------------------------------------------------------------------------------
RIGHT <- 7.44; SEC_PT <- 7.5
SECTION <- c(graft = "Grafts (in mice)", cult = "Kept in culture (in vitro)")
TAB_HEAD <- c(study = "Study", line = "Line: start → end", n1 = "Samples", n2 = "start → end")
B_HEAD <- c(genes = "26 cholesterol-synthesis genes (Reactome), smallest fall in grafts at left", med1 = "Median change", med2 = "(log2)")
B_KEY <- c(scale = "Change from the earlier in vitro samples, log2(1 + CPM)",
           dot1 = "Mean change of at least 0.5 log2, with the same sign", dot2 = "in every earlier and later sample pair")
GL <- c("G1: EC genes low in SC-SICs", "G2: shared EC genes", "G3: SC-SIC-specific program")
POOL_NOTE <- "Each graft pool: three grafts from three mice, pooled"
CD_KEY <- c(median = "Median gene of the group", bars = "Middle half of the group genes", random = "Middle 95% of 10,000 random gene sets")
C_FACET <- c(EC = "Primary intestinal EC", `other enteroendocrine` = "Other enteroendocrine")
C_YLAB <- "Promoter openness\n(% of the typical\npromoter)"                                # the y title of Figure 4C
D_YLAB <- "% more opening\nthan the promoter\nof the typical gene"                          # that of Figure 4D, for promoters
D_XLAB <- "Graft pool (day 33 → graft)"
D_STUDY <- "Augsornworawat 2023"                                                         # the panel names its study
# marks sized to the space: C bars a little wider than the dots and apart; D dots narrower than the grey bars
PT_C <- 2.0; LW_C <- .6; BAR_HW <- .1; PT_D <- 1.4; LW_D <- 2.9; D_DODGE <- .95; KEY_PITCH <- .135   # D: bars .086 in, dots .055 in
C_BAR_IN <- .095                                                   # key: the width of a C bar on the page

# ---- B data ---------------------------------------------------------------------------------------------------------------
TT <- read_table("s2_cholesterol_tiles.tsv"); MED <- read_table("s2_cholesterol_medians.tsv")
DROP <- "B-w0-w3"; stopifnot(DROP %in% TT$comparison, DROP %in% MED$comparison)
TT <- TT[TT$comparison != DROP, ]; MED <- MED[MED$comparison != DROP, ]
# rows: graft rows in the order of Figure 4B; kept-in-culture rows in the shared study order (Balboa 2022, Augsornworawat
# 2023, Zhu 2023), then Veres 2019
ROWS <- data.frame(
  id = c("A-HUES8", "A-WS4", "B-0-M1", "B-0-M3", "B-3-M6-CTRL", "B-3-M6-STZ", "H-10w", "P-TXP",
         "B-w0-w6", "P-w2-m6", "P-w2-m12", "Z-D21-D39", "V-w0-w5"),
  block = rep(c("graft", "cult"), c(8, 5)),
  study = c("Augsornworawat 2020", "Augsornworawat 2020", rep("Balboa 2022", 4), "Du 2022", "Augsornworawat 2023",
            "Balboa 2022", "Augsornworawat 2023", "Augsornworawat 2023", "Zhu 2023", "Veres 2019"),
  short = c("HUES8: stage 6 → 6-mo graft", "WS4corr: stage 6 → 6-mo graft", "H1: stage 7 wk 0 → 1-mo graft", "H1: stage 7 wk 0 → 3-mo grafts (pooled)",
            "H1: stage 7 wk 3 → 6-mo graft (control host)", "H1: stage 7 wk 3 → 6-mo graft (STZ host)", "hCiPSC: stage 6 day 2 → 10-wk graft",
            "HUES8 (nuclei): day 33 → 6-mo graft pools", "H1: stage 7 wk 0 → wk 6", "HUES8 (nuclei): day 33 → mo 6",
            "HUES8 (nuclei): day 33 → mo 12", "H1: day 21 → day 39", "HUES8: stage 6 wk 0 → wk 5"), stringsAsFactors = FALSE)
stopifnot(setequal(ROWS$id, TT$comparison), setequal(ROWS$id, MED$comparison))
# "start -> end" sample counts: the Figure 4 row table for its eleven rows (a pooled end, "a+b+c", counts its samples);
# ref_n and test_n of the tiles table for the two culture controls (Zhu 2023, Veres 2019)
RSM <- read_table("row_samples.tsv", "figure4")
nsamp <- function(L) vapply(L, function(s) length(unlist(strsplit(s, "+", fixed = TRUE))), 0L)
N_ROW <- setNames(sprintf("%d → %d", nsamp(strsplit(RSM$ref_samples, ";")), nsamp(strsplit(RSM$test_samples, ";"))), RSM$id)
N_TILE <- vapply(split(TT, TT$comparison), function(x) { stopifnot(length(unique(x$ref_n)) == 1, length(unique(x$test_n)) == 1)
  sprintf("%d → %d", x$ref_n[1], x$test_n[1]) }, "")
ROWS$samples <- ifelse(ROWS$id %in% names(N_ROW), N_ROW[ROWS$id], N_TILE[ROWS$id])
POPS <- c("SC_SIC", "SC_BETA", "SC_ALPHA")
GO <- unique(TT$gene[order(TT$gene_column)]); NG <- length(GO); stopifnot(NG == 26)
PAL <- scales::pal_div_gradient("#2A7F8E", "grey97", "#B4553F", "Lab")      # +-3 log2 at the ends
fill_of <- function(v) PAL(scales::rescale_mid(pmin(pmax(v, -3), 3), to = c(0, 1), from = c(-3, 3), mid = 0))

# ---- C, D data ---------------------------------------------------------------------------------------------------------------
GCOL5 <- c(G1 = "#43A5B6", G2 = "#A89A2E", G3 = "#B4553F")                   # Figure 4C-D gene-group colours
GCOL5_LIGHT <- vapply(GCOL5, function(c) grDevices::rgb(t(.4 * grDevices::col2rgb(c) + .6 * 255), maxColorValue = 255), "")
BAND5 <- "#D9D9D9"; pct5 <- function(d) 100 * (2^d - 1)
hk <- read_table("c5_relative_zhu_hickey.tsv", "figure4"); hk <- hk[hk$study == "Hickey 2023", ]
RX <- c(`small intestine` = 1, colon = 2.15); GDX <- c(G1 = -.25, G2 = 0, G3 = .25)
hk$P <- factor(C_FACET[hk$population], C_FACET); hk$x <- unname(RX[hk$region] + GDX[hk$g])
# the percent axis of Figure 4C: y = 100 x 2^rel (% of the typical promoter), 0 to 280 %, breaks every 50 %, line at 100 %
C_PCT <- function(v) 100 * 2^v; C_YLIM <- c(0, 280); C_BREAKS <- seq(0, 250, 50)
stopifnot(nrow(hk) == 12, !anyNA(hk$P), !anyNA(hk$x), min(C_PCT(hk$q25)) > C_YLIM[1], max(C_PCT(hk$q75)) < C_YLIM[2])
gr <- read_table("c5_graft_relative_by_population.tsv", "figure4"); gr <- gr[gr$window == "promoter", ]
gr$y <- pct5(gr$group_rel); gr$lo <- pct5(gr$null_q025_rel); gr$hi <- pct5(gr$null_q975_rel)
gr$u <- factor(c(txp_1 = "1", txp_2 = "2", txp_3 = "3")[gr$graft], c("1", "2", "3")); gr$win <- factor(gr$population, c("SC-SIC", "SC-beta", "SC-alpha"))
stopifnot(nrow(gr) == 27, !anyNA(gr$u), !anyNA(gr$win))

th5 <- function() theme_minimal(base_family = "Arial", base_size = 7.5) + theme(
  text = element_text(color = "black", size = 7.5), axis.text = element_text(color = "black", size = 7),
  axis.title = element_text(color = "black", size = 7), strip.text = element_text(color = "black", size = 7, face = "bold", margin = margin(1, 0, 2, 0)),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(color = "#E4E4E4", linewidth = .2),
  axis.line.x = element_line(color = "black", linewidth = .35), axis.ticks.x = element_line(color = "black", linewidth = .3),
  axis.ticks.length = unit(1.3, "pt"), plot.margin = margin(2, 4, 2, 2), legend.position = "none", plot.background = element_blank())
zero_h5 <- geom_hline(yintercept = 0, color = "#777777", linewidth = .3)
pC <- ggplot(hk, aes(x, C_PCT(rel), color = g)) + geom_hline(yintercept = 100, color = "#777777", linewidth = .3) +
  geom_rect(aes(xmin = x - BAR_HW, xmax = x + BAR_HW, ymin = C_PCT(q25), ymax = C_PCT(q75)), fill = unname(GCOL5_LIGHT[hk$g]), colour = NA) +
  geom_line(aes(group = g), linewidth = LW_C) + geom_point(aes(fill = g), shape = 21, colour = "black", stroke = .15, size = PT_C) +
  facet_wrap(~P, nrow = 1) + scale_color_manual(values = GCOL5) + scale_fill_manual(values = GCOL5) +
  scale_x_continuous(breaks = unname(RX), labels = c("Small\nintestine", "Colon"), limits = c(.5, 2.65)) +
  scale_y_continuous(breaks = C_BREAKS, labels = paste0(C_BREAKS, "%")) + coord_cartesian(ylim = C_YLIM) +
  labs(x = quote("Region (" * bold("Hickey 2023") * ")"), y = C_YLAB) + th5() +
  theme(panel.spacing = unit(8, "pt"), axis.text.x = element_text(size = 7, lineheight = .9))
pD <- ggplot(gr, aes(u, y, group = g)) + zero_h5 +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(D_DODGE), linewidth = LW_D, color = BAND5) +
  geom_point(aes(fill = g), shape = 21, colour = "black", stroke = .15, size = PT_D, position = position_dodge(D_DODGE)) + facet_wrap(~win, nrow = 1) +
  scale_fill_manual(values = GCOL5) + labs(x = D_XLAB, y = D_YLAB, caption = D_STUDY) + th5() +
  theme(panel.spacing = unit(5, "pt"), axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_text(size = 7),
        plot.caption = element_text(face = "bold", size = 7, hjust = .5, colour = "black", margin = margin(1, 0, 0, 0)), plot.caption.position = "panel")

# ==== layout (inches from the top-left of the page), measured on a cairo device ====================================================
# A: at the edges of Figure 4 (.06 and RIGHT), at the top of the page; fm_build() measures on its own device
GAP_ROWS <- .12                                                     # between the three rows of the page: A, B, then C and D
LT_A <- .10
source(file.path(dirname(PLOT_SCRIPT), "four_marker.R"))
FM <- fm_build(LT_A, .06, RIGHT)
MEASURE <- tempfile(fileext = ".png"); open_png(MEASURE)
# B: label table, cell-type chips, heatmap, median bars and their values
TB_X_STUDY <- .14
STUDY_W <- max(vapply(unique(ROWS$study), str_in, 0, size = 7, face = "bold"), str_in(TAB_HEAD[["study"]], 7))
TB_X_LINE <- TB_X_STUDY + STUDY_W + .12
LINE_W <- max(vapply(ROWS$short, str_in, 0, size = 7), str_in(TAB_HEAD[["line"]], 7))
N_W <- max(str_in(TAB_HEAD[["n1"]], 7), str_in("start  → end", 7), vapply(ROWS$samples, str_in, 0, size = 7))
TB_N_RIGHT <- TB_X_LINE + LINE_W + .10 + N_W
CHIP0 <- TB_N_RIGHT + .09; CHIP1 <- CHIP0 + .075; HM0 <- CHIP1 + .035
VAL_W <- max(vapply(minus(MED$lab), str_in, 0, size = 7)); BAR1 <- RIGHT - VAL_W - .06; BAR0 <- BAR1 - .56
HM1 <- BAR0 - .10; GW <- (HM1 - HM0) / NG
BAR_LIM <- c(-2.4, .3); bx <- function(v) BAR0 + (v - BAR_LIM[1]) / diff(BAR_LIM) * (BAR1 - BAR0)
stopifnot(GW >= .095, min(MED$change) > BAR_LIM[1], max(MED$change) < BAR_LIM[2])
GENE_H <- max(vapply(GO, str_in, 0, size = 7, face = "italic"))
LT_B <- FM$BOTTOM + GAP_ROWS
HEAD_BASE <- LT_B + .12                                            # the gene-header line, beside the letter
GENE_BOT <- HEAD_BASE + .08 + GENE_H                               # rotated gene names end here
TAB_BASE <- GENE_BOT                                               # table heads on this baseline
RH <- .08; CH <- 3 * RH; CG <- .028                               # a cell-type row, a comparison, the gap between comparisons
SEC_GAP <- .17                                                     # section header line height
Y0 <- TAB_BASE + .07 + SEC_GAP                                     # top of the first graft comparison
ROWS$top <- NA_real_; y <- Y0
for (i in seq_len(nrow(ROWS))) { if (i > 1 && ROWS$block[i] != ROWS$block[i - 1]) y <- y + SEC_GAP + .02; ROWS$top[i] <- y; y <- y + CH + CG }
B_BOT <- max(ROWS$top) + CH
SEC_BASE <- c(graft = Y0 - CG / 2 - .055, cult = ROWS$top[ROWS$block == "cult"][1] - CG / 2 - .055)
row_top <- function(id, pop) ROWS$top[match(id, ROWS$id)] + (match(pop, POPS) - 1) * RH
Y_AX <- B_BOT + .03
KY <- Y_AX + .19                                                    # key line of B (top)
CB0 <- 2.55; CB1 <- CB0 + 1.85; DOT_X <- CB1 + .32
stopifnot(DOT_X + .08 + max(str_in(B_KEY[["dot1"]]), str_in(B_KEY[["dot2"]])) < RIGHT)
B_END <- KY + .25
# C | D: one row; three key lines under both
LT_C <- B_END + GAP_ROWS
CD_Y <- LT_C + .067; CD_H <- 1.65
C_X <- .06; C_W <- 3.05; D_X <- C_X + C_W + .14; D_W <- RIGHT - D_X
T2 <- align_h(list(pC, pD))
CD_KEY_TOP <- CD_Y + CD_H + .05 + KEY_PITCH * (0:2)
CD_END <- CD_KEY_TOP[3] + KEY_PITCH
invisible(dev.off()); unlink(MEASURE)
stopifnot(CD_END < H - .1)

# ==== drawing ==================================================================================================================
BAND_IDS <- ROWS$id[seq(1, nrow(ROWS), by = 2)]                      # alternate comparisons shaded, unbroken from the table to the values
draw_B <- function() {
  text_at("B", .10, LT_B, 11, "bold")
  for (i in which(ROWS$id %in% BAND_IDS)) rect_in(.06, RIGHT, ROWS$top[i] - CG / 2, ROWS$top[i] + CH + CG / 2, "black", alpha = BAND_ALPHA)
  # headers
  text_bl(B_HEAD[["genes"]], (HM0 + HM1) / 2, HEAD_BASE, just = "centre")
  for (k in seq_along(GO)) grid.text(GO[k], unit(HM0 + (k - .5) * GW, "in"), unit(H - GENE_BOT, "in"), rot = 90, hjust = 0, vjust = .5,
                                     gp = gpar(fontfamily = "Arial", fontsize = 7, fontface = "italic"))
  text_bl(B_HEAD[["med1"]], (BAR0 + RIGHT) / 2, TAB_BASE - 7.5 / 72, just = "centre"); text_bl(B_HEAD[["med2"]], (BAR0 + RIGHT) / 2, TAB_BASE, just = "centre")
  stopifnot((BAR0 + RIGHT) / 2 + str_in(B_HEAD[["med1"]], 7) / 2 < RIGHT + .03)
  text_bl(TAB_HEAD[["study"]], TB_X_STUDY, TAB_BASE); text_arrow(TAB_HEAD[["line"]], TB_X_LINE, TAB_BASE)
  text_bl(TAB_HEAD[["n1"]], TB_N_RIGHT, TAB_BASE - 7.5 / 72, just = "right"); text_arrow(TAB_HEAD[["n2"]], TB_N_RIGHT, TAB_BASE, just = "right")
  for (k in names(SECTION)) text_bl(SECTION[[k]], .06, SEC_BASE[[k]], size = SEC_PT, face = "bold")
  # label table: a study is named on its first row in each section
  first <- c(TRUE, ROWS$study[-1] != ROWS$study[-nrow(ROWS)] | ROWS$block[-1] != ROWS$block[-nrow(ROWS)])
  for (i in seq_len(nrow(ROWS))) { b <- ROWS$top[i] + CH / 2 + asc_in("H", 7) / 2
    if (first[i]) text_bl(ROWS$study[i], TB_X_STUDY, b, face = "bold")
    text_arrow(ROWS$short[i], TB_X_LINE, b); text_arrow(ROWS$samples[i], TB_N_RIGHT, b, just = "right")
    for (p in POPS) rect_in(CHIP0, CHIP1, row_top(ROWS$id[i], p), row_top(ROWS$id[i], p) + RH, POP_COL[[p]], col = "white", lwd = .3 * ggplot2::.pt) }
  # bar grid and zero line
  for (v in c(-2, -1)) seg_in(bx(v), Y0 - CG / 2, bx(v), B_BOT, col = "grey80", lwd = .5)
  # tiles (white hairline borders), dots
  x0 <- HM0 + (TT$gene_column - 1) * GW; top <- row_top(TT$comparison, TT$population)
  rect_in(x0, x0 + GW, top, top + RH, fill_of(TT$change), col = "white", lwd = .3 * ggplot2::.pt)
  d <- which(TT$dot); grid.points(unit(x0[d] + GW / 2, "in"), unit(H - top[d] - RH / 2, "in"), pch = 16, size = unit(.75 * 72.27 / 25.4 + .2, "pt"), gp = gpar(col = "grey15"))
  # median bars and values
  mt <- row_top(MED$comparison, MED$population)
  rect_in(pmin(bx(0), bx(MED$change)), pmax(bx(0), bx(MED$change)), mt + .018, mt + RH - .018, POP_COL[MED$population])
  for (j in seq_len(nrow(MED))) text_bl(minus(MED$lab[j]), RIGHT, mt[j] + RH / 2 + asc_in("0", 7) / 2, just = "right")
  seg_in(bx(0), Y0 - CG / 2, bx(0), Y_AX, lwd = .6); seg_in(bx(BAR_LIM[1]), Y_AX, bx(BAR_LIM[2]), Y_AX, lwd = .5)
  for (v in c(-2, -1, 0)) { seg_in(bx(v), Y_AX, bx(v), Y_AX + .025); text_at(minus(as.character(v)), bx(v) - str_in(minus(as.character(v)), 7) / 2, Y_AX + .04, 7) }
  # key: cell-type chips; colour scale; dot rule
  x <- .14; yc <- KY + .045
  for (p in POPS) { rect_in(x, x + .075, yc - .04, yc + .04, POP_COL[[p]]); text_at(POP_LAB[[p]], x + .12, KY - .005, 7); x <- x + .12 + str_in(POP_LAB[[p]], 7) + .18 }
  stopifnot(x < CB0 - .1)
  text_at(B_KEY[["scale"]], CB0, KY - .135, 7)
  e <- seq(CB0, CB1, length.out = 231); v <- -3 + (seq_len(230) - .5) / 230 * 6
  rect_in(e[-231], e[-1], yc - .045, yc + .045, fill_of(v), col = fill_of(v), lwd = .2)
  for (k in -3:3) { xk <- CB0 + (k + 3) / 6 * (CB1 - CB0); seg_in(xk, yc + .045, xk, yc + .07)
    s <- c("≤ −3", "−2", "−1", "0", "1", "2", "≥ 3")[k + 4]; text_at(s, xk - str_in(s, 7) / 2, yc + .08, 7) }
  grid.points(unit(DOT_X, "in"), unit(H - yc, "in"), pch = 16, size = unit(.75 * 72.27 / 25.4 + .2, "pt"), gp = gpar(col = "grey15"))
  text_at(B_KEY[["dot1"]], DOT_X + .08, KY - .005, 7); text_at(B_KEY[["dot2"]], DOT_X + .08, KY - .005 + .117, 7) }
draw_C <- function() { text_at("C", .10, LT_C, 11, "bold"); draw_at(T2[[1]], C_X, CD_Y, C_W, CD_H) }
draw_D <- function() { text_at("D", D_X + .02, LT_C, 11, "bold"); draw_at(T2[[2]], D_X, CD_Y, D_W, CD_H) }
# the C and D key: the three gene groups on one centred line, then the two other entries of each panel under it
draw_CD_key <- function() {
  K0 <- key_line_row(lapply(1:3, function(k) list(type = "pt", label = GL[k], fill = GCOL5[[k]], pt = PT_C)), .06, RIGHT - .06, CD_KEY_TOP[1])
  K1 <- col_keys(list(list(list(type = "pt", label = CD_KEY[["median"]], fill = "grey75", pt = PT_C), list(type = "bars3", label = CD_KEY[["bars"]]))),
                 C_X, C_W, CD_KEY_TOP[2:3])
  K2 <- col_keys(list(list(list(type = "vbar", label = CD_KEY[["random"]]), list(type = "note", label = POOL_NOTE))),
                 D_X, D_W, CD_KEY_TOP[2:3])
  stopifnot(K0[1] > 0, K0[2] < RIGHT, K1[2] < D_X, K1[1] > 0, K2[1] > 0, K2[2] < RIGHT) }
key_line_row <- function(items, left, width, y, gap = .3) {         # entries side by side on one line, centred
  lw <- function(it) .16
  ww <- vapply(items, function(it) lw(it) + str_in(it$label), 0); total <- sum(ww) + gap * (length(ww) - 1)
  x <- left + (width - total) / 2; x0 <- x
  for (i in seq_along(items)) { key_column(items[i], x, y, lw); x <- x + ww[i] + gap }
  invisible(c(x0, x0 + total)) }
KEY_COL_GAP <- .14                                                   # space between the columns of a key
col_keys <- function(cols, left, width, tops) {                     # columns of entries, one entry per line (types pb, pt, bars3, vbar, note)
  lw <- function(it) if (it$type == "note") 0 else if (it$type == "bars3") .26 else .16
  cw <- vapply(cols, function(items) max(vapply(items, function(it) lw(it) + str_in(it$label), 0)), 0)
  total <- sum(cw) + KEY_COL_GAP * (length(cw) - 1); x0 <- left + (width - total) / 2
  xs <- x0 + c(0, cumsum(cw + KEY_COL_GAP))[seq_along(cw)]
  for (j in seq_along(cols)) key_column(cols[[j]], xs[j], tops, lw)
  invisible(c(x0, x0 + total)) }
key_column <- function(items, x0, tops, lw) {
  PLWD <- .15 * ggplot2::.stroke / 2
  for (i in seq_along(items)) { it <- items[[i]]; y <- tops[i]; yy <- H - y - .045; x <- x0
    if (it$type == "pt") grid.points(unit(x + .06, "in"), unit(yy, "in"), pch = 21, size = unit(1, "char"), gp = gpar(col = "black", fill = it$fill, lwd = PLWD, fontsize = it$pt * ggplot2::.pt + .15 * ggplot2::.stroke / 2))
    if (it$type == "vbar") grid.rect(unit(x + .06, "in"), unit(yy, "in"), width = unit(LW_D * ggplot2::.pt / 96, "in"), height = unit(.11, "in"), gp = gpar(fill = BAND5, col = NA))
    if (it$type == "bars3") for (k in 1:3) grid.rect(unit(x + .025 + (k - 1) * .07, "in"), unit(yy, "in"), width = unit(.05, "in"), height = unit(.11, "in"), gp = gpar(fill = GCOL5_LIGHT[[k]], col = NA))
    if (it$type == "pb") { grid.rect(unit(x + .06, "in"), unit(yy, "in"), width = unit(C_BAR_IN, "in"), height = unit(.13, "in"), gp = gpar(fill = it$bar, col = NA))
      grid.points(unit(x + .06, "in"), unit(yy, "in"), pch = 21, size = unit(1, "char"), gp = gpar(col = "black", fill = it$fill, lwd = PLWD, fontsize = it$pt * ggplot2::.pt + .15 * ggplot2::.stroke / 2)) }
    text_at(it$label, x + lw(it), y - .005) } }
draw_A <- function() { text_at("A", .10, LT_A, 11, "bold"); FM$draw() }
