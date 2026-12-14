# Drawing helpers of Supplementary Figure S7: text, colors, theme, keys, the four panels' plots and their places on the
# page. Sourced by workflow/scripts/common/draw_panel.R, which opens the page device (7.5 x 10 in, 600 dpi, cairo) and
# defines read_table() and result_path(). The tables are results of Figure 5 (regulon screen and CDX2 knockout). Every
# position is in inches from the top-left of the page corner. Panels lower on the page are placed under the measured height of
# the panels above them, so each plot script lays out the whole page and draws only its own panel (render_s7()).
#   A  every target set (the targets of one regulator in one network) of the 26 regulators of Figure 5B as a dot, with a
#      tick at each regulator median, in four comparisons: SC-islets (SC-SIC minus SC-beta), intestine (EC minus other
#      enteroendocrine, median over the intestinal studies), and, under "Not used for selection", adult islets (other
#      endocrine minus beta) and HIO graft EC (McCauley 2023), with the count of reproducible target sets keeping the
#      intestinal direction there; rows as Figure 5B (direction group, then SC-islet median)
#   B  G2 and G3 among the pooled targets of the 19 regulators with targets higher in SC-SICs, rows in the order of A
#   C  cell-type shares in the CDX2 wild-type and knockout SC-islets, with the published shares
#   D  the 78 reproducible scored regulons after CDX2 knockout relative to matched random gene sets; the two reproducible
#      CDX2(+) regulons named by network

if (.Platform$OS.type == "windows") stopifnot(nzchar(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

W <- 7.5; H <- 10                                   # page size (in)
pt <- 7                                             # page text size (pt); every string is 7 pt or larger, letters 11 pt
TXT <- 7 / ggplot2::.pt; FONT <- "Arial"; REF_COL <- "#777777"; EDGE <- .15   # hairline black edge of every point
GCOL <- c(G1 = "#43A5B6", G2 = "#A89A2E", G3 = "#B4553F")          # gene groups G1-G3
GL <- c("G1: EC genes low in SC-SICs", "G2: shared EC genes", "G3: SC-SIC-specific program")
POP_COL <- c("SC-SIC" = "#AA3377", "SC-beta" = "#4477AA", "SC-alpha" = "#117733")
BAND <- "#D9D9D9"                                   # row bands
SC_SIC <- POP_COL[["SC-SIC"]]; SC_BETA <- POP_COL[["SC-beta"]]
G2COL <- GCOL[["G2"]]; G3COL <- GCOL[["G3"]]
DOTCOL <- c(pass_ec = SC_SIC, pass_beta = SC_BETA, fail = "grey45")    # Figure 5B colors
minus <- function(v) sub("^-", "−", format(v, trim = TRUE, drop0trailing = TRUE))
tb <- function(x) !is.na(x) & as.character(x) %in% c("TRUE", "True", "true")
fig5 <- function(name) read_table(name, figure = "figure5")

th <- function(grid_x = TRUE, grid_y = FALSE) theme_minimal(base_family = "Arial", base_size = pt) + theme(
  text = element_text(color = "black", size = pt), axis.text = element_text(color = "black", size = 7),
  axis.title = element_text(color = "black", size = 7), plot.title = element_text(color = "black", size = 7.5, face = "bold", margin = margin(0, 0, 2, 0)),
  strip.text = element_text(color = "black", size = 7, face = "bold", margin = margin(1, 0, 2, 0)),
  panel.grid.minor = element_blank(),
  panel.grid.major.x = if (grid_x) element_line(color = "#E4E4E4", linewidth = .2) else element_blank(),
  panel.grid.major.y = if (grid_y) element_line(color = "#E4E4E4", linewidth = .2) else element_blank(),
  axis.line.x = element_line(color = "black", linewidth = .35), axis.ticks.x = element_line(color = "black", linewidth = .3),
  axis.ticks.length = unit(1.3, "pt"), plot.margin = margin(2, 4, 2, 2), legend.position = "none", plot.title.position = "panel")
NOXL <- theme(axis.line.x = element_blank(), axis.ticks.x = element_blank())
text_at <- function(s, x, y, size = pt, bold = FALSE, col = "black", just = c("left", "top"), vp_h = H)
  grid.text(s, x = unit(x, "in"), y = unit(vp_h - y, "in"), just = just, gp = gpar(fontfamily = "Arial", fontsize = size, fontface = if (bold) "bold" else "plain", col = col))
str_in <- function(s, size = pt) { pushViewport(viewport(gp = gpar(fontfamily = "Arial", fontsize = size))); v <- convertWidth(stringWidth(s), "in", valueOnly = TRUE); popViewport(); v }
heading <- function(letter, x, y) text_at(letter, x, y, 11, TRUE)   # panel letter, 11 pt bold, top-left at (x, y)

# ---- A: values (regulator_medians.R): every target set, the regulator medians and the HIO graft EC counts ----------------------
HALF <- c("Targets higher\nin SC-SICs", "Targets lower\nin SC-SICs")
S <- fig5("regulons/regulator_target_sets.tsv")
names(S)[names(S) == "adult_other_minus_beta"] <- "adult"; names(S)[names(S) == "hio_graft_ec"] <- "hio"
M <- fig5("regulons/regulator_medians.tsv")
names(M)[names(M) == "adult_other_minus_beta"] <- "adult"; names(M)[names(M) == "hio_graft_ec"] <- "hio"
M$half <- factor(sub(" in ", "\nin ", M$group), HALF); M$bold <- tb(M$bold)
stopifnot(nrow(M) == 26, nrow(S) == 122, !anyNA(M$half), all(M$row == seq_len(nrow(M))), all(S$factor %in% M$factor))
M$tf <- sub("\\(.*$", "", M$factor); M$sym <- ifelse(grepl("\\(\\+\\)$", M$factor), "+", "−")
M$expr <- ifelse(M$bold, sprintf('bolditalic("%s")~bold("(%s)")', M$tf, M$sym), sprintf('italic("%s")~"(%s)"', M$tf, M$sym))
M$plain_expr <- sprintf('italic("%s")~"(%s)"', M$tf, M$sym)
M$y <- rev(M$row)
SUMM <- fig5("regulons/regulator_summary.tsv")
SAME_ADULT <- SUMM$same_direction[SUMM$comparison == "adult islets (other endocrine minus beta)"]
N_REG <- SUMM$regulators[SUMM$comparison == "adult islets (other endocrine minus beta)"]
stopifnot(length(SAME_ADULT) == 1, N_REG == nrow(M))
S$off <- ave(seq_len(nrow(S)), S$factor, FUN = function(i) if (length(i) == 1) 0 else seq(-.30, .30, length.out = length(i)))
S$y <- M$y[match(S$factor, M$factor)] + S$off; S$half <- M$half[match(S$factor, M$factor)]
CN <- fig5("regulons/regulator_hio_counts.tsv"); stopifnot(all(CN$factor == M$factor))
CT <- fig5("regulons/regulator_hio_total.tsv"); stopifnot(nrow(CT) == 1)
BANDS <- transform(M[M$row %% 2 == 0, c("factor", "half", "y", "row")], ymin = y - .5, ymax = y + .5)
HB <- do.call(rbind, lapply(HALF, function(h) { yy <- M$y[M$half == h]; data.frame(half = factor(h, HALF), y = c(min(yy) - .5, max(yy) + .5)) }))

# ---- A: one column of dots per comparison (facets: the two direction groups) -------------------------------------------------
PITCH <- .105; HGAP <- .08                              # row pitch; gap between the two groups (in)
thA <- theme_minimal(base_family = FONT, base_size = 7) + theme(
  text = element_text(colour = "black", size = 7), axis.text = element_text(colour = "black", size = 7),
  axis.text.x = element_text(margin = margin(2, 0, 0, 0)),
  panel.grid = element_blank(), axis.line.x = element_line(colour = "black", linewidth = .35),
  axis.ticks.x = element_line(colour = "black", linewidth = .3), axis.ticks.length.x = unit(1.3, "pt"), axis.ticks.length.y = unit(0, "pt"),
  strip.text = element_blank(), strip.placement = "outside", panel.spacing.y = unit(HGAP, "in"), plot.margin = margin(0, 0, 0, 0),
  legend.position = "none")
dotcol <- function(key, lims, brk, lab_y = FALSE) {
  d <- S; d$x <- d[[key]]; d <- d[d$x >= lims[1] & d$x <= lims[2], ]
  md <- M; md$x <- md[[key]]; md <- md[md$x >= lims[1] & md$x <= lims[2], ]
  gl <- merge(BANDS[, c("half", "ymin", "ymax")], data.frame(x = brk))       # grid lines redrawn over the bands
  ggplot() + geom_vline(data = data.frame(x = brk), aes(xintercept = x), colour = "#E4E4E4", linewidth = .2) +
    geom_rect(data = BANDS, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), fill = BAND, colour = NA) +
    geom_segment(data = gl, aes(x = x, xend = x, y = ymin, yend = ymax), colour = "#F2F2F2", linewidth = .2) +
    (if (lims[1] < 0 && lims[2] > 0) geom_vline(xintercept = 0, colour = REF_COL, linewidth = .3) else list()) +
    geom_point(data = d, aes(x, y, fill = col), shape = 21, colour = "black", stroke = EDGE, size = 1.05) +
    geom_segment(data = md, aes(x = x, xend = x, y = y - .42, yend = y + .42), colour = "black", linewidth = .5, lineend = "butt") +
    scale_fill_manual(values = DOTCOL, guide = "none") +
    facet_grid(half ~ ., scales = "free_y", space = "free_y", switch = "y") +
    geom_blank(data = HB, aes(x = mean(lims), y = y), inherit.aes = FALSE) +
    scale_y_continuous(breaks = M$y, labels = if (lab_y) parse(text = M$expr) else NULL, expand = c(0, 0)) +
    scale_x_continuous(limits = lims, breaks = brk, labels = minus, expand = c(0, 0), oob = scales::oob_keep) +
    coord_cartesian(clip = "off") + labs(x = NULL, y = NULL) + thA +
    (if (lab_y) theme(strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = .5, face = "bold", size = 7, lineheight = .95, margin = margin(0, 6, 0, 0)),
                      axis.text.y = element_text(size = 7, hjust = 1, margin = margin(0, 2, 0, 0))) else theme(axis.text.y = element_blank()))
}
LIM <- list(sc = c(-1, 1) * max(abs(S$sc)) * 1.07, intestine = c(-1, 1) * max(abs(S$intestine)) * 1.07)
CUT <- .075                                            # adult axis break: values above it in a condensed stub on the right
LIM$adult <- c(min(S$adult) * 1.07, CUT); LIM$stub <- c(CUT, max(S$adult) * 1.05)
LIM$hio <- c(min(S$hio) * 1.07, max(S$hio) * 1.05)
stopifnot(min(S$adult) < 0, sum(S$adult > CUT) == 2, max(abs(S$intestine)) < .125, max(abs(S$sc)) < .4, min(S$hio) < 0, max(S$hio) < .32)
BRK <- list(sc = c(-.2, 0, .2), intestine = c(-.1, 0, .1), adult = c(-.05, 0, .05), stub = .3, hio = c(-.1, 0, .1, .2))
for (k in names(LIM)) stopifnot(all(BRK[[k]] > LIM[[k]][1] & BRK[[k]] < LIM[[k]][2]))
G <- list(sc = dotcol("sc", LIM$sc, BRK$sc, TRUE), intestine = dotcol("intestine", LIM$intestine, BRK$intestine),
          adult = dotcol("adult", LIM$adult, BRK$adult), stub = dotcol("adult", LIM$stub, BRK$stub), hio = dotcol("hio", LIM$hio, BRK$hio))
NIN <- c(sc = sum(S$sc >= LIM$sc[1] & S$sc <= LIM$sc[2]), intestine = sum(S$intestine >= LIM$intestine[1] & S$intestine <= LIM$intestine[2]),
         adult = sum(S$adult >= LIM$adult[1] & S$adult <= LIM$adult[2]) + sum(S$adult > LIM$stub[1] & S$adult <= LIM$stub[2]),
         hio = sum(S$hio >= LIM$hio[1] & S$hio <= LIM$hio[2]))
stopifnot(all(NIN == 122))                             # every target set is drawn in every column

# ---- A: geometry (in from the page top-left), measured on the open page device ------------------------------------------------
PW <- c(sc = 1.13, intestine = 1.13, adult = .95, stub = .22, hio = 1.00); W_CNT <- .66
GAPC <- .16; GAP_HELD <- .24; GAPSTUB <- .05; GAP_CNT <- .04
LET_X <- .10; LET_Y <- .10
grobs <- lapply(G, function(p) ggplotGrob(p + theme(plot.background = element_blank())))
stopifnot(length(unique(vapply(grobs, function(g) length(g$heights), 0))) == 1)
hh <- do.call(unit.pmax, lapply(grobs, function(g) g$heights))
NH <- c(sum(M$half == HALF[1]), sum(M$half == HALF[2]))
grobs <- lapply(names(grobs), function(k) { g <- grobs[[k]]; g$heights <- hh
  pr <- sort(unique(g$layout$t[grepl("^panel", g$layout$name)])); stopifnot(length(pr) == 2)
  g$heights[pr[1]] <- unit(NH[1] * PITCH, "in"); g$heights[pr[2]] <- unit(NH[2] * PITCH, "in")
  pc <- unique(g$layout$l[grepl("^panel", g$layout$name)]); stopifnot(length(pc) == 1); g$widths[pc] <- unit(PW[[k]], "in"); g })
names(grobs) <- names(G)
gw <- function(g) convertWidth(sum(g$widths), "in", valueOnly = TRUE)
gh <- function(g) convertHeight(sum(g$heights), "in", valueOnly = TRUE)
left_of_panel <- function(g) { pc <- unique(g$layout$l[grepl("^panel", g$layout$name)]); convertWidth(sum(g$widths[seq_len(pc - 1)]), "in", valueOnly = TRUE) }
top_of_panel <- function(g) { pr <- min(g$layout$t[grepl("^panel", g$layout$name)]); convertHeight(sum(g$heights[seq_len(pr - 1)]), "in", valueOnly = TRUE) }
XG <- c(sc = LET_X + .02); XP <- c(sc = XG[["sc"]] + left_of_panel(grobs$sc))
XP[["intestine"]] <- XP[["sc"]] + PW[["sc"]] + GAPC
XP[["adult"]] <- XP[["intestine"]] + PW[["intestine"]] + GAP_HELD
XP[["stub"]] <- XP[["adult"]] + PW[["adult"]] + GAPSTUB
XP[["hio"]] <- XP[["stub"]] + PW[["stub"]] + GAP_HELD     # wider gap: the stub "0.3" and the HIO "−0.1" stay apart
for (k in names(XP)[-1]) XG[[k]] <- XP[[k]] - left_of_panel(grobs[[k]])
X_CNT <- XP[["hio"]] + PW[["hio"]] + GAP_CNT; RIGHT <- X_CNT + W_CNT
CNT_HEAD <- c("Regulons with", "intestinal", "direction")
HEAD_W <- max(vapply(CNT_HEAD, str_in, 0, size = 7))
stopifnot(RIGHT < W - .10, HEAD_W <= W_CNT, str_in(CT$lab, 7) < W_CNT)
SPAN_Y <- LET_Y + .07                                   # "Not used for selection" (centre) and its rule
HEAD_BOT <- SPAN_Y + .44                                # baseline band of the last head line; heads bottom-aligned
PANEL_TOP <- HEAD_BOT + .06
TOPS <- PANEL_TOP - vapply(grobs, top_of_panel, 0)       # grob tops so every panel starts at PANEL_TOP
ROWS_H <- sum(NH) * PITCH + HGAP
row_y <- function(r) PANEL_TOP + (r - .5) * PITCH + ifelse(r > NH[1], HGAP, 0)   # row centre (in from the page top)

# ---- B: G2 and G3 among the targets of the 19 regulators with targets higher in SC-SICs; rows in the order of A -------------
SV <- fig5("regulons/supplement_values.tsv"); U <- SV[SV$part == "targets_G2_of_G2G3", ]
up <- M[M$half == HALF[1], ]; Bd <- U[match(up$factor, U$factor), ]
stopifnot(!anyNA(Bd$factor), nrow(Bd) == 19)
B <- data.frame(factor = Bd$factor, expr = up$plain_expr, g2 = as.integer(Bd$count), n = as.integer(Bd$total), e2 = Bd$expected)
B$g3 <- B$n - B$g2; B$y <- rev(seq_len(nrow(B)))
R2 <- mean(B$e2 / B$n)                                      # G2 share of all G2 + G3 genes (34 of 118)
stopifnot(abs(R2 - 34 / 118) < .005)
TS <- fig5("regulons/tests.tsv"); TS <- TS[TS$level == "factor", ]
B$lean <- ifelse(B$g2 > B$e2, "G2", "G3")
B$q <- TS$q[match(paste(B$factor, paste0("lean_", B$lean)), paste(TS$unit, TS$test))]; stopifnot(!anyNA(B$q))
B$txt <- sprintf("%d, %d of %d", B$g2, B$g3, B$n); B$txt2 <- paste(B$lean, sprintf("%.2f", B$q))
PITCH_B <- .115; BARF <- .64
pB <- ggplot(B) +
  geom_rect(aes(xmin = 0, xmax = g2 / n, ymin = y - BARF / 2, ymax = y + BARF / 2), fill = G2COL) +
  geom_rect(aes(xmin = g2 / n, xmax = 1, ymin = y - BARF / 2, ymax = y + BARF / 2), fill = G3COL) +
  geom_vline(xintercept = R2, linetype = "22", linewidth = .45, colour = "black") +
  scale_y_continuous(breaks = B$y, labels = parse(text = B$expr), limits = c(.5, nrow(B) + .5), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1), labels = c("0%", "50%", "100%"), expand = c(0, 0)) +
  coord_cartesian(clip = "off") + labs(x = "Share of the G2 + G3 targets of each entry", y = NULL) + th(FALSE) +
  theme(axis.text.y = element_text(hjust = 1, size = 7, margin = margin(r = 3)), plot.margin = margin(0, 0, 0, 0),
        axis.title.x = element_text(size = 7, margin = margin(3, 0, 0, 0)))
B_PW <- 2.30; B_TW <- c(.08, .95, .06, .62)

# ---- C: knockout cell-type proportions ----------------------------------------------------------------------------------------
fa <- fig5("cdx2_knockout/figure5d_comparison.tsv"); fa <- fa[fa$arm == "all_stages", ]
LABK <- c(SC_EC = "SC-SIC", SC_beta = "SC-beta", SC_alpha = "SC-alpha", SC_delta = "SC-delta", ENP3 = "ENP3")
fa$lab <- factor(LABK[fa$label], LABK); fa$x <- ifelse(fa$genotype == "WT", 1, 2)
wt <- fa[fa$genotype == "WT", ]; ko <- fa[fa$genotype == "CDX2-KO", ]; ko <- ko[match(wt$label, ko$label), ]
ratio <- ko$ours[wt$label == "SC_EC"] / wt$ours[wt$label == "SC_EC"]   # knockout share over wild-type share
stopifnot(nrow(fa) == 10)
KCOL <- c(`SC-SIC` = SC_SIC, `SC-beta` = SC_BETA, `SC-alpha` = POP_COL[["SC-alpha"]], `SC-delta` = "#AE8C44", ENP3 = "grey60")
KL <- data.frame(lab = as.character(ko$lab), y = 100 * ko$ours); KL <- KL[order(KL$y), ]
KL$ly <- KL$y; for (i in seq_len(nrow(KL))[-1]) KL$ly[i] <- max(KL$y[i], KL$ly[i - 1] + 7.5)
KL$text <- ifelse(KL$lab == "SC-SIC", sprintf("SC-SIC ×%.2f", ratio), KL$lab); KLL <- KL[(KL$ly - KL$y) > 2.5, ]
pC <- ggplot(fa, aes(x, 100 * ours, colour = lab, group = lab)) +
  annotate("segment", x = .8, xend = 2.2, y = seq(0, 60, 20), yend = seq(0, 60, 20), colour = "#E4E4E4", linewidth = .2) +
  geom_line(aes(linewidth = lab == "SC-SIC")) +
  geom_segment(aes(x = x + ifelse(x == 1, -.12, .12) - .045, xend = x + ifelse(x == 1, -.12, .12) + .045, y = 100 * zhu_fig5d, yend = 100 * zhu_fig5d),
               linewidth = .35, lineend = "butt") +
  geom_point(aes(fill = lab), shape = 21, colour = "black", stroke = EDGE, size = 1.35) +
  geom_segment(data = KLL, aes(x = 2.20, xend = 2.29, y = y, yend = ly), inherit.aes = FALSE, linewidth = .2, colour = "black") +
  geom_text(data = KL, aes(x = 2.32, y = ly, label = text, fontface = ifelse(lab == "SC-SIC", "bold", "plain")), inherit.aes = FALSE,
            hjust = 0, size = TXT, family = FONT, colour = "black") +
  annotate("text", x = c(1, 2), y = -6, label = c("Wild", "CDX2"), fontface = c("plain", "italic"), vjust = 1, size = TXT, family = FONT) +
  annotate("text", x = c(1, 2), y = -6 - 4.6, label = c("type", "knockout"), vjust = 1, size = TXT, family = FONT) +
  scale_linewidth_manual(values = c(`TRUE` = 1.0, `FALSE` = .45), guide = "none") + scale_colour_manual(values = KCOL, guide = "none") +
  scale_fill_manual(values = KCOL, guide = "none") +
  scale_x_continuous(limits = c(.8, 3.25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 66), breaks = seq(0, 60, 20), oob = scales::oob_keep) + coord_cartesian(clip = "off") +
  labs(x = NULL, y = "% of nuclei\n(five types = 100%)") + th(FALSE, FALSE) + NOXL +
  theme(axis.text.x = element_blank(), plot.margin = margin(2, 4, 22, 2))

# ---- D: the reproducible scored regulons after knockout -----------------------------------------------------------------
KC <- fig5("cdx2_knockout/regulon_targets/context_regulons.tsv")
KC <- KC[KC$scored %in% c("True", TRUE) & KC$reproducible %in% c("True", TRUE), ]
stopifnot(nrow(KC) == 78)
KHALF <- c(h = "Targets higher\nin SC-SICs", l = "Targets lower\nin SC-SICs")
KC$g <- factor(ifelse(KC$factor_direction == "SC-SIC higher", "h", "l"), c("h", "l")); KC$half <- factor(KHALF[as.character(KC$g)], KHALF)
set.seed(7); KC$jy <- 1 + runif(nrow(KC), -.16, .16)       # vertical jitter of the dots within a row
KC$cdx <- grepl("__CDX2\\(", KC$regulon); stopifnot(sum(KC$cdx) == 2)
K_NM <- c(GSE167880 = "Balboa 2022", GSE185036 = "Du 2022") # the networks of the two reproducible CDX2(+) regulons
KC$lab <- ifelse(KC$cdx, K_NM[KC$network], ""); stopifnot(!anyNA(KC$lab)); KC$jy[KC$cdx] <- 1
KM <- aggregate(excess_over_random ~ g + half, KC, median)
KN <- aggregate(cbind(below = excess_over_random < 0, n = 1) ~ g + half, KC, sum); KN$txt <- sprintf("%d of %d", KN$below, KN$n)
XB <- range(KC$excess_over_random); XB <- XB + c(-.03, .03) * diff(XB)
pD <- ggplot(KC) +
  geom_vline(xintercept = 0, colour = REF_COL, linewidth = .3) +
  geom_point(data = KC[!KC$cdx, ], aes(excess_over_random, jy), shape = 21, fill = "grey72", colour = "black", stroke = EDGE, size = 1.1) +
  geom_segment(data = KM, aes(x = excess_over_random, xend = excess_over_random, y = 1 - .2, yend = 1 + .2), colour = "black", linewidth = .6) +
  geom_point(data = KC[KC$cdx, ], aes(excess_over_random, jy), shape = 21, fill = SC_SIC, colour = "black", stroke = EDGE, size = 2.1) +
  geom_text(data = KC[KC$cdx, ], aes(excess_over_random, jy + .25, label = lab), size = TXT, family = FONT, vjust = 0) +
  geom_text(data = KN, aes(x = XB[2] + .04 * diff(XB), y = 1, label = txt), hjust = 0, size = TXT, family = FONT) +
  geom_text(data = data.frame(half = factor(KHALF[1], KHALF)), aes(x = XB[2] + .04 * diff(XB), y = 1.95, label = "Below 0"), hjust = 0, vjust = 1,
            size = TXT, family = FONT, fontface = "bold") +
  facet_grid(half ~ ., switch = "y") +
  scale_y_continuous(breaks = NULL, limits = c(.68, 1.72), expand = c(0, 0), oob = scales::oob_keep) +
  scale_x_continuous(limits = XB, breaks = seq(-.2, .6, .2), labels = minus, expand = c(0, 0), oob = scales::oob_keep) +
  coord_cartesian(clip = "off") +
  labs(x = quote(italic("CDX2") ~ "knockout minus wild type, relative to matched random gene sets (pseudobulk, log2)"), y = NULL) +
  th(TRUE, FALSE) +
  theme(plot.margin = margin(14, 44, 2, 2), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 7, lineheight = .95, margin = margin(0, 5, 0, 0)),
        panel.background = element_rect(fill = "#F3F3F3", colour = NA), panel.spacing.y = unit(.06, "in"),
        axis.title.x = element_text(size = 7, margin = margin(3, 0, 0, 0)))

# ---- keys (shapes in a row; labels may be plotmath expressions) -----------------------------------------------------------
kw <- function(it) { if (is.call(it$label)) it$label <- as.expression(it$label)
  w <- if (is.expression(it$label)) { pushViewport(viewport(gp = gpar(fontfamily = FONT, fontsize = 7)))
    v <- convertWidth(stringWidth(it$label), "in", valueOnly = TRUE); popViewport(); v } else str_in(it$label, 7)
  w + switch(it$type, ln = .30, dash = .17, txt = 0, .15) }
keyrow <- function(items, cx, y, gap = .18, head = NULL) {   # y: inches from the page top (row centre)
  hw <- if (is.null(head)) 0 else str_in(head, 7) + .12
  ww <- vapply(items, kw, 0); x <- cx - (hw + sum(ww) + gap * (length(ww) - 1)) / 2; yy <- unit(H - y, "in")
  if (!is.null(head)) { grid.text(head, unit(x, "in"), yy, just = c("left", "centre"), gp = gpar(fontfamily = FONT, fontsize = 7)); x <- x + hw }
  for (i in seq_along(items)) { it <- items[[i]]
    if (it$type == "pt") grid.points(unit(x + .05, "in"), yy, pch = 21, size = unit(it$size %||% 1.6, "mm"),
                                     gp = gpar(col = "black", fill = it$fill, lwd = EDGE * .stroke / 2))
    if (it$type == "sq") grid.rect(unit(x, "in"), yy, unit(.095, "in"), unit(.095, "in"), just = "left", gp = gpar(fill = it$fill, col = NA))
    if (it$type == "ln") grid.lines(unit(c(x, x + .22), "in"), unit.c(yy, yy), gp = gpar(col = "black", lwd = it$lwd %||% 1, lty = it$lty %||% "solid", lineend = "butt"))
    if (it$type == "dash") grid.lines(unit(c(x + .005, x + .095), "in"), unit.c(yy, yy), gp = gpar(col = "black", lwd = it$lwd %||% 1, lineend = "butt"))
    if (it$type == "tick") grid.lines(unit(c(x + .05, x + .05), "in"), unit.c(yy - unit(.055, "in"), yy + unit(.055, "in")), gp = gpar(col = "black", lwd = (it$lwd %||% .6) * .pt, lineend = "butt"))
    off <- switch(it$type, ln = .30, dash = .17, txt = 0, .15)
    grid.text(if (is.call(it$label)) as.expression(it$label) else it$label, unit(x + off, "in"), yy, just = c("left", "centre"), gp = gpar(fontfamily = FONT, fontsize = 7))
    x <- x + ww[i] + gap }
}
gt_height <- function(g) convertHeight(sum(g$heights), "in", valueOnly = TRUE)
fix_panels <- function(g, h) { pr <- unique(g$layout$t[grepl("^panel", g$layout$name)]); g$heights[pr] <- unit(h, "in"); g }   # each panel row h in high
# a gtable with its top-left corner at (x, y) and width w; returns its height; drawn only when draw is TRUE
place <- function(g, x, y, w, draw = TRUE) { h <- gt_height(g)
  if (draw) { pushViewport(viewport(x = unit(x, "in"), y = unit(H - y, "in"), width = unit(w, "in"), height = unit(h, "in"), just = c("left", "top")))
    grid.draw(g); popViewport() }
  h }
P7 <- function(...) gpar(fontfamily = FONT, fontsize = 7, col = "black", ...)
X <- function(x) unit(x, "in"); Y <- function(y) unit(H - y, "in")
# column head: lines bottom-aligned at ybot (in from the page top), one shared baseline per line across heads
hdr <- function(lines, faces, x, ybot, just = "centre") { n <- length(lines)
  for (i in seq_len(n)) grid.text(lines[i], X(x), unit(H - ybot + (n - i) * .115, "in"), just = c(just, "bottom"), gp = P7(fontface = faces[i])) }

# ---- page --------------------------------------------------------------------------------------------------------------------
GAP_PANEL <- .20
XB_C <- 5.20; WC <- W - XB_C - .06                          # C to the right of B
# Lay out the page and draw the panels named in `only` ("A" to "D"); returns the page positions.
render_s7 <- function(only) {
  POS <- list(); on <- function(k) k %in% only
  # A: heads, the dot columns, the count column, the x titles and two key rows
  bot <- max(TOPS + vapply(grobs, gh, 0))                # foot of the axis numbers
  yS <- bot + .03 + .115 + .14
  k1 <- yS + .14 + .11
  if (on("A")) {
    heading("A", LET_X, LET_Y)
    X_HELD <- XP[["adult"]]
    grid.text("Not used for selection", X((X_HELD + RIGHT) / 2), Y(SPAN_Y), just = c("centre", "centre"), gp = P7(fontface = "bold"))
    grid.lines(X(c(X_HELD, RIGHT)), Y(rep(SPAN_Y + .08, 2)), gp = gpar(col = "black", lwd = .5))
    cx <- c(sc = XP[["sc"]] + PW[["sc"]] / 2, intestine = XP[["intestine"]] + PW[["intestine"]] / 2, adult = (XP[["adult"]] + XP[["stub"]] + PW[["stub"]]) / 2,
            hio = XP[["hio"]] + PW[["hio"]] / 2)
    hdr(c("SC-islets", ""), c("bold", "plain"), cx[["sc"]], HEAD_BOT)
    hdr(c("Intestine", ""), c("bold", "plain"), cx[["intestine"]], HEAD_BOT)
    hdr(c("Adult islets", sprintf("%d of %d same direction", SAME_ADULT, N_REG)), c("bold", "plain"), cx[["adult"]], HEAD_BOT)
    hdr(c("HIO graft EC", "McCauley 2023"), c("bold", "plain"), cx[["hio"]], HEAD_BOT)
    hdr(CNT_HEAD, rep("plain", 3), X_CNT + W_CNT / 2, HEAD_BOT)
    for (k in names(grobs)) { g <- grobs[[k]]
      pushViewport(viewport(x = X(XG[[k]]), y = Y(TOPS[[k]]), width = X(gw(g)), height = X(gh(g)), just = c("left", "top"))); grid.draw(g); popViewport() }
    # count column: bands as the dot columns, one "k of n" per row; total under the column
    for (r in M$row[M$row %% 2 == 0]) grid.rect(X(X_CNT), Y(row_y(r) - PITCH / 2), X(W_CNT), X(PITCH), just = c("left", "top"), gp = gpar(fill = BAND, col = NA))
    grid.text(CN$lab, X(X_CNT + W_CNT / 2), Y(row_y(CN$row)), just = c("centre", "centre"), gp = P7())
    yAxis <- PANEL_TOP + ROWS_H                            # the x axis line
    grid.text("//", X((XP[["adult"]] + PW[["adult"]] + XP[["stub"]]) / 2), Y(yAxis), just = c("centre", "centre"), gp = P7())
    grid.text(CT$lab, X(X_CNT + W_CNT / 2), Y(bot), just = c("centre", "bottom"), gp = P7(fontface = "bold"))
    xt <- list(sc = c("SC-SIC minus", "SC-beta"), intestine = c("EC minus other", "enteroendocrine"), adult = c("Other endocrine", "minus beta"),
               hio = c("EC minus other", "enteroendocrine"), cnt = c("Total", ""))
    cx2 <- c(cx, cnt = X_CNT + W_CNT / 2)
    for (k in names(xt)) for (i in 1:2) grid.text(xt[[k]][i], X(cx2[[k]]), Y(bot + .03 + (i - 1) * .115), just = c("centre", "top"), gp = P7())
    grid.text("Difference in predicted-target expression", X((XP[["sc"]] + XP[["hio"]] + PW[["hio"]]) / 2), Y(yS), just = c("centre", "top"), gp = P7(fontface = "bold"))
    KCX <- (XP[["sc"]] + RIGHT) / 2
    keyrow(list(list(type = "pt", label = "targets higher in SC-SICs", fill = DOTCOL[["pass_ec"]]),
                list(type = "pt", label = "targets lower in SC-SICs", fill = DOTCOL[["pass_beta"]]),
                list(type = "pt", label = "not reproducible", fill = DOTCOL[["fail"]])), KCX, k1, gap = .22, head = "Reproducible in SC-islets and intestine:")
    keyrow(list(list(type = "tick", label = "Regulator median", lwd = .5), list(type = "txt", label = "(+) positively correlated targets"),
                list(type = "txt", label = "(−) negatively correlated targets")), KCX, k1 + .15, gap = .30)
  }
  POS$A <- k1 + .15 + .08
  # B (left) and C (right), tops aligned
  yB <- POS$A + GAP_PANEL
  A_X0 <- LET_X + .02
  if (on("B")) { heading("B", LET_X, yB)
    grid.text("Targets higher in SC-SICs", unit(A_X0, "in"), unit(H - yB - .25, "in"), just = c("left", "centre"), gp = gpar(fontfamily = FONT, fontsize = 7, fontface = "bold")) }
  if (on("C")) heading("C", XB_C - .02, yB)
  gB <- ggplotGrob(pB + theme(plot.background = element_blank())); pr <- unique(gB$layout$t[gB$layout$name == "panel"]); gB$heights[pr] <- unit(nrow(B) * PITCH_B, "in")
  pc <- unique(gB$layout$l[gB$layout$name == "panel"]); gB$widths[pc] <- unit(B_PW, "in")
  wB <- convertWidth(sum(gB$widths), "in", valueOnly = TRUE)
  xB0 <- A_X0 + .10
  hB <- place(gB, xB0, yB + .36, wB, on("B"))
  ptop <- yB + .36 + convertHeight(sum(gB$heights[seq_len(pr - 1)]), "in", valueOnly = TRUE)   # top of the bar area of B
  xP <- xB0 + wB - convertWidth(sum(gB$widths[(pc + 1):ncol(gB)]), "in", valueOnly = TRUE)       # right end of the bars
  xT <- xP + c(B_TW[1], B_TW[1] + B_TW[2] + B_TW[3])
  kB <- yB + .36 + hB + .14
  if (on("B")) {
    for (k in 1:2) { grid.text(c("G2, G3 of total", "Lean, q")[k], unit(xT[k], "in"), unit(H - ptop + .07, "in"), just = c("left", "bottom"),
                               gp = gpar(fontfamily = FONT, fontsize = 7, fontface = "bold"))
      grid.text(B[[c("txt", "txt2")[k]]], unit(xT[k], "in"), unit(H - ptop - (nrow(B) - B$y + .5) * PITCH_B, "in"), just = c("left", "centre"),
                gp = gpar(fontfamily = FONT, fontsize = 7)) }
    keyrow(list(list(type = "sq", label = GL[2], fill = G2COL), list(type = "sq", label = GL[3], fill = G3COL)), (xB0 + xT[2] + .6) / 2, kB)
    keyrow(list(list(type = "ln", label = "G2 share of all G2 + G3 genes", lty = "22", lwd = .45 * .pt)), (xB0 + xT[2] + .6) / 2, kB + .15)
  }
  gC <- fix_panels(ggplotGrob(pC + theme(plot.background = element_blank())), 1.75); hC <- place(gC, XB_C, ptop - .05, WC, on("C"))
  kC <- ptop - .05 + hC + .06
  if (on("C")) keyrow(list(list(type = "pt", label = "Reanalysis", fill = "grey35", size = 1.4), list(type = "dash", label = "Published shares")), XB_C + WC / 2, kC, gap = .14)
  POS$B <- kB + .15 + .08; POS$C <- kC + .08
  # D: full width
  yD <- max(POS$B, POS$C) + GAP_PANEL
  if (on("D")) heading("D", LET_X, yD)
  gD <- fix_panels(ggplotGrob(pD + theme(plot.background = element_blank())), .42); hD <- place(gD, A_X0, yD + .02, 6.6, on("D"))
  kD <- yD + .02 + hD + .10
  if (on("D")) keyrow(list(list(type = "pt", label = quote(italic("CDX2") * "(+) regulon"), fill = SC_SIC, size = 2.1), list(type = "tick", label = "Median of the row"),
                           list(type = "pt", label = "Other reproducible regulon of the Fig. 5B regulators", fill = "grey72", size = 1.4)), A_X0 + 3.3, kD)
  POS$D <- kD + .08; POS$yB <- yB; POS$yD <- yD
  invisible(POS)
}
