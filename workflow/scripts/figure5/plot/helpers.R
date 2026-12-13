# Drawing helpers of Figure 5: text size, colors, theme, keys, the five panels' plots and their places on the page.
# Sourced by workflow/scripts/common/draw_panel.R, which opens the page device (7.5 x 10 in, 600 dpi, cairo) and defines
# read_table() and result_path(). Every position is in inches from the top-left of the page corner. Each plot script calls
# render_figure5() with the letter of its panel: the page is laid out as a whole and only that panel is drawn.
#   A  regulator RNA by cell type (heat map) and SC-SIC minus SC-beta per SC-islet study (strip below it)
#   B  regulator medians as a heat map: SC-islets, intestine and adult islets
#   C  the intestine and adult-islet medians against the SC-islet medians (two scatters)
#   D  the CDX2 knockout within each cell type, pseudobulk (log2)
#   E  the CDX2 knockout within each cell type, per-cell detection, with the shared x title and key of D and E

if (.Platform$OS.type == "windows") stopifnot(nzchar(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

W <- 7.5; H <- 10                                   # page size (in)
pt <- 7.5                                           # page text size (pt)

# cell-type colors shared with Figures 2 and 4
POP_COL <- c("SC-SIC" = "#AA3377", "SC-beta" = "#4477AA", "SC-alpha" = "#117733")

# ggplot theme for panel A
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
zero_h <- geom_hline(yintercept = 0, color = "#777777", linewidth = .3)

# ---- text -------------------------------------------------------------------------------------------------------------
text_at <- function(s, x, y, size = pt, bold = FALSE, col = "black", just = c("left", "top"), vp_h = H)
  grid.text(s, x = unit(x, "in"), y = unit(vp_h - y, "in"), just = just, gp = gpar(fontfamily = "Arial", fontsize = size, fontface = if (bold) "bold" else "plain", col = col))
str_in <- function(s, size = pt) { pushViewport(viewport(gp = gpar(fontfamily = "Arial", fontsize = size))); v <- convertWidth(stringWidth(s), "in", valueOnly = TRUE); popViewport(); v }
# panel letter, 11 pt bold, top-left at (x, y)
heading <- function(letter, x, y, vp_h = H) text_at(letter, x, y, 11, TRUE, vp_h = vp_h)

# ---- placing plots and drawing keys -----------------------------------------------------------------------------------
draw_at <- function(p, x, y, w, h) { pushViewport(viewport(x = x / W, y = 1 - y / H, width = w / W, height = h / H, just = c("left", "top")))
  grid.draw(if (inherits(p, "gtable")) p else ggplotGrob(p)); popViewport() }
# one row of key items (type sq, pt, dash or ln, each with a label), left-aligned or centered in [left, left + width]
row_keys <- function(items, left, width, y, gap = .16, centre = TRUE) {
  ww <- vapply(items, function(it) str_in(it$label) + if (it$type == "ln") .26 else .14, 0); total <- sum(ww) + gap * (length(ww) - 1)
  x <- if (centre) left + (width - total) / 2 else left
  for (i in seq_along(items)) { it <- items[[i]]; yy <- H - y - .045
    if (it$type == "sq") grid.rect(unit(x, "in"), unit(yy, "in"), width = unit(.095, "in"), height = unit(.095, "in"), just = "left", gp = gpar(fill = it$col, col = NA))
    if (it$type == "ln") grid.lines(unit(c(x, x + .2), "in"), unit(rep(yy, 2), "in"), gp = gpar(col = it$col, lwd = it$lwd %||% 1.3, lineend = "butt"))
    if (it$type == "pt") grid.points(unit(x + .05, "in"), unit(yy, "in"), pch = it$pch %||% 16, size = unit(it$size %||% 1.5, "mm"), gp = gpar(col = it$col, fill = it$fill %||% it$col, lwd = it$plwd %||% .8))
    if (it$type == "dash") grid.lines(unit(c(x + .005, x + .095), "in"), unit(rep(yy, 2), "in"), gp = gpar(col = it$col, lwd = it$lwd %||% 1.3, lineend = "butt"))
    text_at(it$label, x + if (it$type == "ln") .26 else .14, y - .005)
    x <- x + ww[i] + gap }
  invisible(total)
}
# color ramp of 5A: magma, the same ends and the same stretch toward the low end as the RNA-level heatmaps, 100 steps
A_PAL <- scales::gradient_n_pal(viridisLite::magma(256, begin = .08, end = .96), seq(0, 1, length.out = 256)^1.5, "Lab")(seq(0, 1, length.out = 100))
# horizontal color bar in the ramp of 5A with ticks and a title above it, drawn as an interpolated raster
colourbar <- function(x, y, w, lims, title) {
  grid.raster(matrix(A_PAL, nrow = 1), x = unit(x, "in"), y = unit(H - y, "in"), width = unit(w, "in"), height = unit(.075, "in"), just = c("left", "top"), interpolate = TRUE)
  br <- pretty(lims, 4); br <- br[br >= lims[1] & br <= lims[2]]
  for (b in br) { xx <- x + (b - lims[1]) / diff(lims) * w
    grid.lines(unit(rep(xx, 2), "in"), unit(H - y - c(.075, .105), "in"), gp = gpar(col = "black", lwd = .5))
    text_at(format(b), xx, y + .115, just = c("centre", "top")) }
  text_at(title, x, y - .03, just = c("left", "bottom"))
}

# ---- A: regulator RNA by cell type (heatmap) and SC-SIC minus SC-beta per SC-islet study (strip below it) ----------------
plot_A <- function() {
  # the 34 regulators in their display groups (the column blocks of the heatmap), in drawing order
  GRP <- read.delim(file.path(REPO, "workflow", "scripts", "figure5", "plot", "regulator_groups.tsv"), comment.char = "#",
                    check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  SETS <- split(GRP$tf, factor(GRP$group, unique(GRP$group))); TFS <- unlist(SETS, use.names = FALSE)
  a <- read_table("regulator_rna/f5_5a_regulator_rna.tsv")
  lev <- a[a$kind == "level", ]; cnt <- a[a$kind == "sc_sic_above_sc_beta_studies", ]
  NSC <- unique(lev$studies[lev$column == "SC-SIC"]); NAD <- unique(lev$studies[lev$column == "adult islet beta"])
  lev <- rbind(lev, read_table("regulator_rna/f5_5a_regulator_rna__hio_mccauley_rows.tsv")[, names(lev)])   # HIO graft EC row
  LIMS <- range(lev$value)                          # color limits over every row of the table, before the two Elmentaite rows merge
  # Elmentaite 2020 + 2021 is one study row: the mean of its two parts
  ELM <- c("Elmentaite 2020 gut EC", "Elmentaite 2021 gut EC")
  e20 <- lev[lev$column == ELM[1], ]; e21 <- lev[lev$column == ELM[2], ]; e21 <- e21[match(e20$tf, e21$tf), ]
  stopifnot(nrow(e20) == length(TFS), !anyNA(e21$tf), all(is.finite(c(e20$value, e21$value))))
  elm <- e20; elm$column <- "Elmentaite 2020 + 2021 gut EC"; elm$value <- (e20$value + e21$value) / 2
  lev <- rbind(lev[!lev$column %in% ELM, ], elm)
  ROWA <- data.frame(column = c("Elmentaite 2020 + 2021 gut EC", "Egozi 2021 gut EC", "Hickey 2023 gut EC", "McCauley 2023 HIO graft EC",
                                "SC-SIC", "SC-beta", "SC-alpha", "adult islet beta", "adult islet alpha"),
                     label = c("Elmentaite 2020 + 2021", "Egozi 2021", "Hickey 2023 (nuclei)", "McCauley 2023",
                               "SC-SIC", "SC-beta", "SC-alpha", "Beta", "Alpha"),
                     rg = c(rep("gut", 3), "hio", rep("sc", 3), rep("ad", 2)))
  stopifnot(all(lev$column %in% ROWA$column))
  RGL <- c(gut = "Primary\nintestinal EC", hio = "HIO graft EC", sc = sprintf("SC-islet\n(%d studies)", NSC), ad = sprintf("Adult islet\n(%d studies)", NAD))
  SETL <- c(`EC / SC-SIC association` = "EC / SC-SIC\nassociation", `Endocrine association` = "Endocrine\nassociation",
            `Islet association` = "Islet\nassociation", `Intestinal association` = "Intestinal\nassociation")
  AL <- data.frame(tf = lev$tf, row = ROWA$label[match(lev$column, ROWA$column)], rg = ROWA$rg[match(lev$column, ROWA$column)], value = lev$value)
  AL$x <- factor(AL$tf, TFS); AL$set <- factor(SETL[rep(names(SETS), lengths(SETS))[match(AL$tf, TFS)]], SETL)
  AL$rg <- factor(RGL[AL$rg], RGL); AL$y <- factor(AL$row, rev(ROWA$label))
  # tiles in the published drawing order (neighboring tiles' white borders overlap; regulator_rna_draw_order.tsv)
  ORD <- read.delim(file.path(REPO, "workflow", "scripts", "figure5", "plot", "regulator_rna_draw_order.tsv"), comment.char = "#",
                    check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  o <- match(paste(ORD$row, ORD$tf), paste(AL$row, AL$tf)); stopifnot(nrow(ORD) == nrow(AL), !anyNA(o), !anyDuplicated(o))
  AL <- AL[o, ]
  pAh <- ggplot(AL, aes(x, y)) +
    geom_tile(aes(fill = value), color = "white", linewidth = .3) +
    scale_fill_gradientn(colours = A_PAL, limits = LIMS) +
    facet_grid(rg ~ set, scales = "free", space = "free", switch = "y") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + th(FALSE) + NOXL +
    theme(axis.text.x = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = .5, face = "bold", size = 7, lineheight = .9, margin = margin(0, 4, 0, 0)),
          strip.text.x = element_text(size = 7, face = "bold", lineheight = .9, vjust = 0, margin = margin(0, 0, 2, 0)), strip.clip = "off",
          panel.spacing.x = unit(3, "pt"), panel.spacing.y = unit(2.5, "pt"), axis.text.y = element_text(size = 7, margin = margin(0, 1, 0, 0)),
          plot.margin = margin(2, 4, 0, 2), plot.background = element_blank())
  # strip: SC-SIC minus SC-beta in each SC-islet study (dots; samples with at least 20 cells averaged within a study) and
  # their mean (bar), which is the SC-SIC row minus the SC-beta row of the heatmap
  sx <- read_table("regulator_rna/tf_expression_by_sample.tsv"); sx <- sx[sx$cohort == "sc" & as.logical(sx$min20) & sx$tf %in% TFS, ]
  sm <- aggregate(mean_log2cpm ~ family + population + tf, sx, mean)
  AS <- merge(sm[sm$population == "SC_SIC", c("family", "tf", "mean_log2cpm")], sm[sm$population == "SC_BETA", c("family", "tf", "mean_log2cpm")],
              by = c("family", "tf"), suffixes = c("_sic", "_beta")); AS$d <- AS$mean_log2cpm_sic - AS$mean_log2cpm_beta
  AS$x <- factor(AS$tf, TFS); AS$set <- factor(SETL[rep(names(SETS), lengths(SETS))[match(AS$tf, TFS)]], SETL)
  AM <- aggregate(d ~ tf + x + set, AS, mean)
  # the per-study differences give back the study counts of the table (SC-SIC above SC-beta) and the rows of the heatmap
  chk_n <- aggregate(d ~ tf, AS, function(v) c(n = length(v), up = sum(v > 0)))
  stopifnot(chk_n$d[, "n"] == NSC, chk_n$d[match(cnt$tf, chk_n$tf), "up"] == cnt$value)
  lv <- function(col) lev$value[lev$column == col][match(AM$tf, lev$tf[lev$column == col])]
  stopifnot(max(abs(AM$d - (lv("SC-SIC") - lv("SC-beta")))) <= 1e-9)
  AS$lab <- AM$lab <- " "                           # empty row-group strip: keeps the axis beside the strip; its label is drawn on the page
  # dot color: which cell type has more RNA in that study; an exact 0 is a study where neither has any
  AS$side <- ifelse(AS$d > 0, "sic", ifelse(AS$d < 0, "beta", "none"))
  stopifnot(!any(AS$side == "none" & AS$mean_log2cpm_sic != 0))
  pAs <- ggplot(AS, aes(x, d)) +
    geom_rect(data = data.frame(set = AS$set[match(TFS[c(TRUE, FALSE)], AS$tf)], k = ave(seq_along(TFS), rep(seq_along(SETS), lengths(SETS)), FUN = seq_along)[c(TRUE, FALSE)]),
              aes(xmin = k - .5, xmax = k + .5, ymin = -Inf, ymax = Inf), fill = "grey96", inherit.aes = FALSE) +   # alternating gene bands
    zero_h +
    geom_crossbar(data = AM, aes(ymin = d, ymax = d), width = .62, linewidth = .2, colour = "black") +       # mean bar, behind the dots
    ggbeeswarm::geom_quasirandom(aes(colour = side), width = .22, size = .7, stroke = 0) +
    scale_colour_manual(values = c(sic = POP_COL[["SC-SIC"]], beta = POP_COL[["SC-beta"]], none = "grey60")) +
    facet_grid(lab ~ set, scales = "free_x", space = "free_x", switch = "y") +
    scale_x_discrete(expand = expansion(add = .5)) + scale_y_continuous(breaks = c(-3, 0, 3)) +
    labs(x = NULL, y = NULL) + th(FALSE, TRUE) + NOXL +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, face = "italic", size = 7), strip.text.x = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = .5, face = "bold", size = 7, lineheight = .9, margin = margin(0, 4, 0, 0)),
          axis.text.y = element_text(size = 7, hjust = 1, margin = margin(0, 1, 0, 0)),
          panel.spacing.x = unit(3, "pt"), plot.margin = margin(3, 4, 2, 2), plot.background = element_blank())
  p <- (pAh / pAs + plot_layout(heights = unit(c(1, A_STRIP_H), c("null", "in")))) & theme(plot.background = element_blank())
  list(plot = p + plot_annotation(theme = theme(plot.background = element_blank())), lims = LIMS)
}

# ---- B: regulator medians as a heat map; C: the two scatters (values from regulator_medians.R) ----------------------------------
# One value per regulator (the median over its target sets), regulators as rows, three comparisons as columns: SC-islets
# (SC-SIC minus SC-beta), intestine (EC minus other enteroendocrine) and adult islets (other endocrine minus beta), so beta is
# the subtracted cell type in the SC-islet and adult columns. Rows by direction group, then SC-islet median high to low; the
# four regulators with published perturbations in bold.
HBM <- read_table("regulons/regulator_medians.tsv")
HBM$gut <- HBM$intestine; HBM$bold <- HBM$bold %in% c("TRUE", "True", "true", TRUE)
HB_GROUPS <- c("Targets higher in SC-SICs", "Targets lower in SC-SICs")
HBM$half <- factor(HBM$group, HB_GROUPS); stopifnot(!anyNA(HBM$half), all(HBM$row == seq_len(nrow(HBM))))
HBM$tf <- sub("\\(.*$", "", HBM$factor); HBM$sym <- ifelse(grepl("\\(\\+\\)$", HBM$factor), "+", "−")
HBM$expr <- ifelse(HBM$bold, sprintf('bolditalic("%s")~bold("(%s)")', HBM$tf, HBM$sym), sprintf('italic("%s")~"(%s)"', HBM$tf, HBM$sym))
HB_N <- nrow(HBM); HB_NHI <- sum(HBM$sc > 0)
stopifnot(all((HBM$sc > 0) == (as.integer(HBM$half) == 1L)))
HB_SUM <- read_table("regulons/regulator_summary.tsv")
HB_KEYS <- c(gut = "intestine", ad = "adult islets (other endocrine minus beta)")
stopifnot(all(HB_KEYS %in% HB_SUM$comparison), all(HB_SUM$regulators == HB_N))
HB_SAME <- setNames(HB_SUM$same_direction[match(HB_KEYS, HB_SUM$comparison)], names(HB_KEYS))
HB_RHO <- setNames(HB_SUM$spearman[match(HB_KEYS, HB_SUM$comparison)], names(HB_KEYS))
HB_COUNT <- sprintf("%d of %d\nsame direction", HB_SAME, HB_N); names(HB_COUNT) <- names(HB_SAME)

# colour: one scale for the three columns; white at exactly 0; t = sign(v) * (abs(v) / HB_M)^(1/3)
HB_HI <- unname(POP_COL["SC-SIC"]); HB_LO <- unname(POP_COL["SC-beta"]); HB_M <- .22
stopifnot(max(abs(c(HBM$sc, HBM$gut, HBM$adult_other_minus_beta))) <= HB_M)
hb_tr <- function(v) sign(v) * (pmin(abs(v), HB_M) / HB_M)^(1 / 3)
hb_mix <- function(col, a) { c0 <- grDevices::col2rgb(col)[, 1]; m <- 255 - a %o% (255 - c0); grDevices::rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255) }
hb_col <- function(v) { a <- abs(hb_tr(v)); ifelse(v > 0, hb_mix(HB_HI, a), ifelse(v < 0, hb_mix(HB_LO, a), "#FFFFFF")) }
HB_BAR_AT <- c(-.2, -.05, -.01, 0, .01, .05, .2)
hb_num <- function(v) sub("-", "−", format(v, drop0trailing = TRUE, scientific = FALSE))

HB_HEAD <- list(sc = c("SC-islets", "SC-SIC minus", "SC-beta"), gut = c("Intestine", "EC minus other", "enteroendocrine"),
                ad = c("Adult islets", "other endocrine", "minus beta"))
HB_GROUP <- c("Targets higher\nin SC-SICs", "Targets lower\nin SC-SICs")
HB_BAR_TITLE <- "Difference in predicted-target expression, regulator median"
hb_w <- function(s, face = "plain", size = 7) { pushViewport(viewport(gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face)))
  v <- max(vapply(s, function(x) convertWidth(stringWidth(x), "in", valueOnly = TRUE), 0)); popViewport(); v }
hb_expr_w <- function(e) max(vapply(e, function(x) convertWidth(grobWidth(textGrob(parse(text = x), gp = gpar(fontfamily = "Arial", fontsize = 7))), "in", valueOnly = TRUE), 0))

HB_RH <- .100; HB_GAP <- .07                        # row height; gap between the two direction blocks
HB_PITCH <- .80; HB_CELL <- .76                     # column pitch and cell width
HB_HEAD_H <- .36                                    # three header lines
HB_GL_PAD <- .10; HB_GL_GAP <- .06                  # rotated group labels: spare length at each end for one line; gap to the names
HB_ROWS_H <- HB_N * HB_RH + HB_GAP
hb_row_top <- function(k) (k - 1) * HB_RH + ifelse(k > HB_NHI, HB_GAP, 0)

# the heat map with its left edge at x0 and its header top at y0; drawn when draw is TRUE; returns its right edge
hb_draw <- function(x0, y0, draw = TRUE) {
  P7 <- function(...) gpar(fontfamily = "Arial", fontsize = 7, col = "black", ...)
  X <- function(x) unit(x, "in"); Y <- function(y) unit(H - y, "in")
  # group labels rotated 90 degrees, centred on their row block, on one line when the block is long enough, else on two
  blk <- c(HB_NHI, HB_N - HB_NHI) * HB_RH; one <- gsub("\n", " ", HB_GROUP)
  lab <- ifelse(vapply(one, hb_w, 0, face = "bold") <= blk - 2 * HB_GL_PAD, one, HB_GROUP)
  gp_gl <- P7(fontface = "bold", lineheight = .95)
  gl_w <- max(vapply(lab, function(s) convertWidth(grobWidth(textGrob(s, rot = 90, gp = gp_gl)), "in", valueOnly = TRUE), 0))
  nm_w <- hb_expr_w(HBM$expr)
  nx <- x0 + gl_w + HB_GL_GAP + nm_w                # right edge of the regulator names
  cx <- nx + .05 + (seq_along(HB_HEAD) - 1) * HB_PITCH + HB_CELL / 2   # column centres
  if (!draw) return(cx[3] + HB_CELL / 2)
  yr <- y0 + HB_HEAD_H                              # top of the first row
  for (j in seq_along(HB_HEAD)) { h <- HB_HEAD[[j]]
    grid.text(h[1], X(cx[j]), Y(y0), just = c("centre", "top"), gp = P7(fontface = "bold"))
    grid.text(h[2:3], X(cx[j]), Y(y0 + c(.115, .215)), just = c("centre", "top"), gp = P7()) }
  vals <- list(HBM$sc, HBM$gut, HBM$adult_other_minus_beta)
  for (j in seq_along(vals)) grid.rect(X(cx[j]), Y(yr + hb_row_top(seq_len(HB_N))), width = X(HB_CELL), height = X(HB_RH), just = c("centre", "top"),
                                       gp = gpar(fill = hb_col(vals[[j]]), col = "white", lwd = .4))
  grid.text(parse(text = HBM$expr), X(nx), Y(yr + hb_row_top(seq_len(HB_N)) + HB_RH / 2), just = c("right", "centre"), gp = P7())
  for (g in 1:2) { k <- if (g == 1) seq_len(HB_NHI) else (HB_NHI + 1):HB_N
    grid.text(lab[g], X(x0 + gl_w / 2), Y(yr + mean(range(hb_row_top(k))) + HB_RH / 2), rot = 90, just = c("centre", "centre"), gp = gp_gl) }
  yc <- yr + HB_ROWS_H + .05                        # the count under the adult column
  grid.text(HB_COUNT[["ad"]], X(cx[3]), Y(yc), just = c("centre", "top"), gp = P7(fontface = "bold", lineheight = .95))
  # colour bar: linear in the transformed value, ticks in the original units
  yb <- yc + .36; bw <- 3 * HB_PITCH - (HB_PITCH - HB_CELL); bx0 <- cx[1] - HB_CELL / 2; bh <- .08; n <- 300
  tt <- seq(-1, 1, length.out = n); cols <- ifelse(tt > 0, hb_mix(HB_HI, abs(tt)), ifelse(tt < 0, hb_mix(HB_LO, abs(tt)), "#FFFFFF"))
  grid.raster(matrix(cols, nrow = 1), x = X(bx0), y = Y(yb), width = X(bw), height = X(bh), just = c("left", "top"), interpolate = TRUE)
  grid.rect(X(bx0), Y(yb), width = X(bw), height = X(bh), just = c("left", "top"), gp = gpar(fill = NA, col = "grey50", lwd = .4))
  tx <- bx0 + bw / 2 + hb_tr(HB_BAR_AT) * bw / 2
  grid.segments(X(tx), Y(yb + bh), X(tx), Y(yb + bh + .03), gp = gpar(col = "black", lwd = .5))
  grid.text(hb_num(HB_BAR_AT), X(tx), Y(yb + bh + .045), just = c("centre", "top"), gp = P7())
  tw <- hb_w(HB_BAR_TITLE)
  grid.text(HB_BAR_TITLE, X(max(x0 + tw / 2, min(bx0 + bw / 2, cx[3] + HB_CELL / 2 - tw / 2))), Y(yb + bh + .17), just = c("centre", "top"), gp = P7())
  invisible(cx[3] + HB_CELL / 2)
}

# the two scatters: one point per regulator, no labels; the same-direction quadrants shaded
HB_XL <- c(-1, 1) * max(abs(HBM$sc)) * 1.18
HB_SHADE <- "#EFEFEF"
hb_th <- function() theme_minimal(base_family = "Arial", base_size = 7) + theme(
  text = element_text(color = "black", size = 7), axis.text = element_text(color = "black", size = 7),
  axis.title = element_text(color = "black", size = 7, lineheight = .95),
  plot.title = element_text(color = "black", size = 7, face = "bold", margin = margin(0, 0, 1, 0)),
  plot.subtitle = element_text(color = "black", size = 7, margin = margin(0, 0, 3, 0), lineheight = .95),
  panel.grid = element_blank(), axis.line = element_line(color = "black", linewidth = .35), axis.ticks = element_line(color = "black", linewidth = .3),
  axis.ticks.length = unit(1.3, "pt"), legend.position = "none", plot.margin = margin(2, 5, 2, 2), plot.title.position = "panel",
  plot.background = element_blank())
# subtitles: the intestine scatter keeps an empty second line so both plot areas have the same size
HB_SUB <- c(gut = sprintf("Spearman %.2f\n ", HB_RHO[["gut"]]),
            ad = sprintf("%d of %d same direction\nSpearman %.2f", HB_SAME[["ad"]], HB_N, HB_RHO[["ad"]]))
hb_scatter <- function(key, ytitle, title, xtitle) {
  d <- data.frame(x = HBM$sc, y = if (key == "gut") HBM$gut else HBM$adult_other_minus_beta, fill = ifelse(HBM$sc > 0, HB_HI, HB_LO))
  yl <- c(-1, 1) * max(abs(d$y)) * 1.22
  q <- data.frame(xmin = c(0, HB_XL[1]), xmax = c(HB_XL[2], 0), ymin = c(0, yl[1]), ymax = c(yl[2], 0))
  ggplot(d, aes(x, y)) + geom_rect(data = q, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = HB_SHADE) +
    geom_hline(yintercept = 0, color = "#777777", linewidth = .3) + geom_vline(xintercept = 0, color = "#777777", linewidth = .3) +
    geom_point(shape = 21, fill = d$fill, color = "black", stroke = .25, size = 1.3) +
    scale_x_continuous(limits = HB_XL, expand = c(0, 0), labels = hb_num, breaks = c(-.2, 0, .2)) +
    scale_y_continuous(limits = yl, expand = c(0, 0), labels = hb_num, breaks = scales::breaks_extended(4)) +
    labs(x = xtitle, y = ytitle, title = title, subtitle = HB_SUB[[key]]) + hb_th() }
HB_SKEY <- list(list(type = "pt", pch = 21, label = "Targets higher in SC-SICs", col = "black", fill = HB_HI, size = 1.7, plwd = .5),
                list(type = "pt", pch = 21, label = "Targets lower in SC-SICs", col = "black", fill = HB_LO, size = 1.7, plwd = .5),
                list(type = "sq", label = "Same direction as SC-islets", col = HB_SHADE))

# ---- D and E: the CDX2 knockout within each cell type -----------------------------------------------------------------------
# knockout minus wild type within each cell type (no SC-beta subtraction), the nuclei of the GEO deposit of the study; grey bars:
# middle 95% of 500 expression-matched random gene sets. D the pseudobulk readout, E per-cell detection, each gene set a small
# panel with its name above it; E carries the shared x title and key.
C_PT <- 7; C_BAR <- "grey82"; C_REF <- "#777777"
theme_c <- function() theme_minimal(base_family = "Arial", base_size = C_PT) +
  theme(text = element_text(color = "black", size = C_PT), axis.text = element_text(color = "black", size = C_PT),
        axis.title = element_text(color = "black", size = C_PT), strip.text = element_text(color = "black", size = 8, face = "bold", hjust = 0),
        plot.title = element_text(color = "black", size = 8, face = "bold"), plot.subtitle = element_text(color = "black", size = C_PT),
        legend.text = element_text(color = "black", size = C_PT), legend.title = element_text(color = "black", size = C_PT),
        legend.position = "none", legend.key.size = unit(.12, "in"), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(color = "#E4E4E4", linewidth = .2), panel.grid.major.y = element_blank(),
        axis.line.x = element_line(color = "black", linewidth = .35), axis.ticks.x = element_line(color = "black", linewidth = .3),
        axis.ticks.length = unit(1.3, "pt"), panel.spacing = unit(.16, "in"), plot.margin = margin(2, 6, 2, 2),
        plot.background = element_blank())
knockout_table <- function() {
  E <- read_table("cdx2_knockout/group_test/group_effects.tsv")
  SETD <- c("G2 serotonin core" = "Four EC\nmarkers", "G2 other" = "Other shared\nEC genes (G2)", "G3" = "SC-SIC-specific\nprogram (G3)")
  E <- E[E$variant == "all transferred" & E$set %in% names(SETD) & E$population %in% c("SC_EC", "SC_beta", "SC_alpha"), ]
  stopifnot(nrow(E) == 18)
  k <- ifelse(grepl("per-cell", E$readout), 100, 1)                     # per-cell detection as percentage points
  E$v <- E$ko_minus_wt * k; E$lo <- E$random_q025 * k; E$hi <- E$random_q975 * k
  PCD <- "Per-cell detection\n(points of group genes)"
  E$rd <- factor(ifelse(grepl("per-cell", E$readout), PCD, "Pseudobulk\n(log2)"), c("Pseudobulk\n(log2)", PCD))
  E$pop <- c(SC_EC = "SC-SIC", SC_beta = "SC-beta", SC_alpha = "SC-alpha")[E$population]
  E$grp <- factor(SETD[E$set], SETD)
  E$y <- c("SC-SIC" = 1, "SC-beta" = 2, "SC-alpha" = 3)[E$pop]
  # dots in the color of each cell type, filled outside the random range, a ring inside it
  E$out <- factor(ifelse(E$v < E$lo | E$v > E$hi, "Outside random range", "Inside"), c("Outside random range", "Inside"))
  E
}
c_one <- function(d, lims, last) ggplot(d) +
  geom_vline(xintercept = 0, colour = C_REF, linewidth = .25) +
  geom_linerange(aes(y = y, xmin = lo, xmax = hi), colour = C_BAR, linewidth = 1.6) +
  (if (any(d$out == "Inside")) geom_point(data = d[d$out == "Inside", ], aes(y = y, x = v), shape = 21, fill = "white", colour = unname(POP_COL[d$pop[d$out == "Inside"]]), size = 1.44, stroke = .8) else list()) +
  (if (any(d$out != "Inside")) geom_point(data = d[d$out != "Inside", ], aes(y = y, x = v), shape = 21, fill = unname(POP_COL[d$pop[d$out != "Inside"]]), colour = unname(POP_COL[d$pop[d$out != "Inside"]]), size = 2.1, stroke = .3) else list()) +
  scale_y_reverse(breaks = 1:3, labels = c("SC-SIC", "SC-beta", "SC-alpha"), limits = c(3.5, .5), expand = c(0, 0)) +
  scale_x_continuous(limits = lims, expand = expansion(mult = .09)) +
  labs(x = NULL, y = NULL, title = gsub("\n", " ", as.character(d$grp[1]))) +
  theme_c() +
  theme(plot.title = element_text(size = C_PT, face = "bold", hjust = 0, margin = margin(0, 0, 1.5, 0)), plot.title.position = "plot",
        panel.border = element_rect(fill = NA, colour = "grey80", linewidth = .3),
        axis.text.y = element_text(colour = POP_COL, face = "bold"), axis.title.x = element_text(lineheight = .95),
        panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), plot.margin = margin(1.5, 9, 1.5, 0),
        plot.background = element_blank()) +
  (if (last) theme() else theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank()))
# one readout: the three gene sets stacked on one x range, the name of the readout above them
c_block <- function(E, i) { lv <- levels(E$rd)[i]; d <- E[E$rd == lv, ]; lims <- range(c(d$v, d$lo, d$hi)); g <- levels(E$grp)
  stopifnot(nrow(d) == 9L, all(table(d$grp) == 3L))
  wrap_plots(lapply(seq_along(g), function(j) c_one(d[d$grp == g[j], ], lims, j == length(g))), ncol = 1) +
    plot_annotation(title = if (nchar(lv) < 22) gsub("\n", " ", lv) else lv, theme = theme(plot.title = element_text(family = "Arial", size = C_PT, face = "bold", hjust = .5,
      lineheight = .95, margin = margin(0, 0, 2, 0)), plot.background = element_blank(), plot.margin = margin(0, 0, 0, 0))) }

# ---- page layout (inches from the top-left of the page) ----------------------------------------------------------------------
# Positions are the exact values of the published page; where a short decimal is not exactly that value, the sum that gives it
# is written instead.
A_DOWN <- .29; A_KEY_UP <- .19; A_HM_GROW <- .30; A_STRIP_GROW <- .26
A_STRIP_H <- .45 + A_DOWN + A_STRIP_GROW           # height of the per-study strip of 5A (in)
A_LAB <- "SC-SIC minus SC-beta\n(log2), per study"
FREED <- c(A = .16); A_EXTRA <- .24; A_DROP <- 79 / 600
LAY <- list(y1 = .46, h1 = 2.16)
GROW <- c(A = 147) / 600
Y1 <- LAY$y1 - FREED[["A"]] - GROW[["A"]]           # top of A
H1 <- LAY$h1 + GROW[["A"]] + A_EXTRA + A_DOWN - A_DROP + A_HM_GROW + A_STRIP_GROW
Y_ROW <- Y1 + H1                                    # top of the row under A (B to E)
Y_E <- Y_ROW + .03                                  # the letter line of B, C and D
B_X0 <- .10; B_Y0 <- Y_ROW + .06                    # heat map: left edge of the group labels; top of the column headers
S_GAP <- .10; S_W <- 1.80; S_H <- c(1.68, 1.88)     # the scatters: gap after the heat map, width, heights (the lower one carries the x title)
S_KEY_DY <- .135                                    # key row pitch
C_GAP <- .12; C_H <- c(1.64, 1.75); C_TOP <- .06    # D and E: gap after the scatters; block heights; top of D below the row top
DE_GAP <- .06                                       # gap between D and E

# Draw one panel ("A" to "E") at its place on the page.
render_figure5 <- function(only) {
  if (only == "A") {
    A <- plot_A()
    heading("A", .10, .10)
    draw_at(patchworkGrob(A$plot), .04, Y1, 7.40, H1)
    grid.text(A_LAB, x = unit(1.50, "in"), y = unit(H - (Y1 + H1 - 1.01 - A_STRIP_GROW / 2), "in"), just = c("right", "centre"),
              gp = gpar(fontfamily = "Arial", fontsize = 7, fontface = "bold", lineheight = .95))
    colourbar(.30, Y1 + H1 - A_KEY_UP - .18, .9, A$lims, "Mean log2(1 + CPM)")
    row_keys(list(list(type = "pt", label = "SC-SIC higher", col = POP_COL[["SC-SIC"]]), list(type = "dash", label = "Mean", col = "black", lwd = .2 * ggplot2::.pt * 2.5)),
             .10, 1.7, Y1 + H1 - A_KEY_UP - .66, centre = FALSE, gap = .12)
    row_keys(list(list(type = "pt", label = "SC-beta higher", col = POP_COL[["SC-beta"]])), .10, 1.7, Y1 + H1 - A_KEY_UP - .54, centre = FALSE, gap = .12)
    row_keys(list(list(type = "pt", label = "No RNA at this depth", col = "grey60")), .10, 1.7, Y1 + H1 - A_KEY_UP - .42, centre = FALSE, gap = .12)
    return(invisible())
  }
  sx <- hb_draw(B_X0, B_Y0, draw = FALSE) + S_GAP    # left edge of the scatters
  cx <- sx + S_W + C_GAP; cw <- W - .04 - cx         # D and E column
  e_top <- Y_ROW + C_TOP + C_H[1] + DE_GAP
  if (only == "B") {
    heading("B", .10, Y_E)
    hb_draw(B_X0, B_Y0)
  }
  if (only == "C") {
    heading("C", sx, Y_E)
    pBs1 <- hb_scatter("gut", "EC minus other\nenteroendocrine (intestine)", "Intestine", NULL)
    pBs2 <- hb_scatter("ad", "Other endocrine minus\nbeta (adult islets)", "Adult islets", "SC-SIC minus SC-beta\n(SC-islets)")
    draw_at(ggplotGrob(pBs1), sx, Y_ROW + .04, S_W, S_H[1]); draw_at(ggplotGrob(pBs2), sx, Y_ROW + .04 + S_H[1] + .04, S_W, S_H[2])
    sky <- Y_ROW + .04 + sum(S_H) + .04 + .08
    for (i in seq_along(HB_SKEY)) row_keys(HB_SKEY[i], sx + .12, S_W, sky + (i - 1) * S_KEY_DY, centre = FALSE)
  }
  if (only == "D") {
    heading("D", cx - .02, Y_E)
    draw_at(patchworkGrob(c_block(knockout_table(), 1)), cx, Y_ROW + C_TOP, cw, C_H[1])
  }
  if (only == "E") {
    heading("E", cx - .02, e_top - (C_TOP - .03))
    draw_at(patchworkGrob(c_block(knockout_table(), 2)), cx, e_top, cw, C_H[2])
    cty <- e_top + C_H[2] + .02
    grid.text(expression(italic("CDX2")~"knockout minus wild type,"), unit(cx + cw / 2, "in"), unit(H - cty, "in"), just = c("centre", "top"), gp = gpar(fontfamily = "Arial", fontsize = 7))
    grid.text("within each cell type", unit(cx + cw / 2, "in"), unit(H - cty - .115, "in"), just = c("centre", "top"), gp = gpar(fontfamily = "Arial", fontsize = 7))
    K1 <- .3 * ggplot2::.stroke / 2; cky <- cty + .115 + .11 + .10
    CK <- list(list(type = "pt", pch = 21, label = "Outside random range", col = "grey35", fill = "grey35", size = 1.9, plwd = K1),
               list(type = "pt", pch = 21, label = "Inside", col = "grey35", fill = "white", size = 1.57, plwd = .8 * ggplot2::.stroke / 2),
               list(type = "ln", label = "Middle 95% of 500 random sets", col = C_BAR, lwd = 1.6 * ggplot2::.pt))
    row_keys(CK[1:2], cx + .02, cw, cky, gap = .10, centre = FALSE); row_keys(CK[3], cx + .02, cw, cky + S_KEY_DY, centre = FALSE)
  }
}
