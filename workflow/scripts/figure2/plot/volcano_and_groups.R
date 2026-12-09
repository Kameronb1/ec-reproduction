# Shared by 2C, 2C_key and 2D (sourced by each): the plots of Figure 2C (plot_C) and the two parts of 2D (plot_V above,
# plot_D below).
#
# 2C: SC-SIC against intestinal EC for every tested gene (donor-level limma-voom fit, study as a block): difference in
# log2 CPM against -log10 p. Genes with FDR >= 0.05 grey; open rings mark the four EC marker genes. Labels: ggrepel
# places eleven (seeded, with empty-label keep-out points along the FDR line, on the rings and where other labels sit);
# seven sit at fixed positions (positions_c_fixed_labels.tsv and positions_c_fixed_leaders.tsv, placed in data units for
# a 2.29 x 2.153 in plot and kept here at the same distance in inches from their genes). Every label has a thin leader.
# 2D: the three gene groups on the x axis of 2C. Above, the 2C volcano with the group genes in their group color; below, rows
# = in how many of the three intestinal studies the gene is 2-fold up in EC; G1 and G2 sit in the top row, G3 in the
# bottom row, the mixed genes in between. Fourteen genes are labeled in the lower part.

dv <- read_table("donor_fit.tsv.gz")
dv$difference <- dv$logFC; dv$nlp <- -log10(dv$p)
fdr_p <- max(dv$p[dv$FDR < 0.05])                                    # p at the FDR 0.05 line
d_labels <- read_placement("positions_c_labels.tsv")
lab <- d_labels[d_labels$gene != "", ]; m <- match(lab$gene, dv$gene)                 # the labeled genes sit at their marks
stopifnot(!anyNA(m), max(abs(lab$difference - dv$difference[m]), abs(lab$nlp - dv$nlp[m])) < 1e-9)
d_fixed <- read_placement("positions_c_fixed_labels.tsv")
d_leaders <- read_placement("positions_c_fixed_leaders.tsv")
stopifnot(setequal(d_fixed$gene, d_leaders$gene), !anyDuplicated(d_leaders$gene))   # one leader per fixed label
x_rng <- range(dv$difference); y_rng <- range(dv$nlp)
D_XLIM <- x_rng + c(-1, 1) * (diff(x_rng) * 0.05)                                     # data range plus 5% each side,
D_YLIM <- c(y_rng[1] - 0.05 * diff(y_rng) - 0.75, y_rng[2] + 0.05 * diff(y_rng))   # and 0.75 more below for the ring labels
CD_XTITLE <- "SC-SIC minus intestinal EC\n(log2 CPM)"                                # 2C and 2D share the x limits and title

plot_C <- ggplot(dv, aes(difference, nlp)) +
  geom_hline(yintercept = -log10(fdr_p), linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_point(data = dv[dv$call == "NO_CALL", ], colour = "grey78", size = 0.45, alpha = 0.6) +
  geom_point(data = dv[dv$call != "NO_CALL", ], aes(colour = call), size = 1.1, alpha = 0.85) +
  geom_point(data = dv[dv$label_gene, ], shape = 1, size = 2, colour = "grey10") +
  ggrepel::geom_text_repel(data = d_labels, aes(label = gene, fontface = face), size = MM, colour = "black", family = FONT,
                           segment.size = 0.2, segment.colour = "black", bg.colour = "white", bg.r = 0.12, seed = 20260925,
                           box.padding = unit(0.35, "lines"), min.segment.length = 0, force = 3, max.time = 5, max.iter = 1e5, max.overlaps = Inf) +
  annotate("text", x = max(dv$difference), y = -log10(fdr_p), label = "FDR 0.05", hjust = 1, vjust = -0.5, size = MM, colour = "black", family = FONT) +
  geom_segment(data = d_leaders, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = "black", linewidth = 0.2) +
  ggrepel::geom_text_repel(data = d_fixed, aes(x = x, y = y, label = gene, fontface = face), inherit.aes = FALSE, size = MM, family = FONT,
                           colour = "black", bg.colour = "white", bg.r = 0.12, force = 0, force_pull = 0, max.iter = 0,
                           min.segment.length = Inf, box.padding = 0, point.padding = 0, max.overlaps = Inf, seed = 1) +   # drawn where placed
  scale_colour_manual(values = c(SC_SIC_HIGHER = "#AA3377", NATIVE_EC_HIGHER = "#43A5B6"), guide = "none") +
  coord_cartesian(xlim = D_XLIM, ylim = D_YLIM, expand = FALSE) +
  labs(x = CD_XTITLE, y = expression("−log10" ~ italic(p))) +
  theme_fig2()

# The fixed labels keep their offset from the point of their own gene in inches: the offset in data units times the ratio
# of the panel size of the 2.29 x 2.153 in plot to that of this plot, per axis.
local({
  b <- at("C_plot"); p2 <- panel_box(plot_C, 2.29, 2.153); p3 <- panel_box(plot_C, b[["w"]], b[["h"]])
  kx <- (p2$r - p2$l) / (p3$r - p3$l); ky <- (p2$b - p2$t) / (p3$b - p3$t)
  stopifnot(identical(plot_C$layers[[8]]$data, d_leaders), identical(plot_C$layers[[9]]$data, d_fixed))
  gx <- dv$difference[match(d_fixed$gene, dv$gene)]; gy <- dv$nlp[match(d_fixed$gene, dv$gene)]
  plot_C$layers[[9]]$data <<- transform(d_fixed, x = gx + (x - gx) * kx, y = gy + (y - gy) * ky)
  lx <- dv$difference[match(d_leaders$gene, dv$gene)]; ly <- dv$nlp[match(d_leaders$gene, dv$gene)]
  plot_C$layers[[8]]$data <<- transform(d_leaders, x = lx + (x - lx) * kx, y = ly + (y - ly) * ky,
                                        xend = lx + (xend - lx) * kx, yend = ly + (yend - ly) * ky)
  # keep-out points where the fixed labels sit (center and both ends of each label), so ggrepel keeps its labels off them
  upi <- diff(p3$xr) / (p3$r - p3$l); f <- plot_C$layers[[9]]$data
  png(tempfile(fileext = ".png"), 7.5, 10, units = "in", res = DPI, type = "cairo")
  hw <- mapply(function(s, fc) str_w(s, face = fc), f$gene, f$face) / 2 * upi; invisible(dev.off())
  keep <- do.call(rbind, lapply(c(-1, 0, 1), function(s) data.frame(gene = "", difference = f$x + s * hw, nlp = f$y, face = "plain")))
  stopifnot(identical(names(keep), names(plot_C$layers[[6]]$data)))
  plot_C$layers[[6]]$data <<- rbind(plot_C$layers[[6]]$data, keep)
  # INS sits at the top edge of the panel: a fixed label left of its point (right end 0.05 in from it) with a leader; its
  # repelled label becomes an empty keep-out point at the same spot
  r <- which(plot_C$layers[[6]]$data$gene == "INS"); stopifnot(length(r) == 1)
  gx <- dv$difference[dv$gene == "INS"]; gy <- dv$nlp[dv$gene == "INS"]
  png(tempfile(fileext = ".png"), 7.5, 10, units = "in", res = DPI, type = "cairo"); w <- str_w("INS", face = "bold.italic") * upi; invisible(dev.off())
  cx <- gx - 0.05 * upi - w / 2
  plot_C$layers[[6]]$data$gene[r] <<- ""
  plot_C$layers[[9]]$data <<- rbind(plot_C$layers[[9]]$data, data.frame(gene = "INS", face = "bold.italic", x = cx, y = gy))
  plot_C$layers[[8]]$data <<- rbind(plot_C$layers[[8]]$data, data.frame(gene = "INS", x = cx + w / 2 + 0.01 * upi, y = gy, xend = gx - 0.012 * upi, yend = gy))
})

# ---- 2D ----
# 2D has two parts on one x axis (the limits of 2C). Upper part (plot_V): the 2C volcano with the genes of each group drawn in
# the group color over every other tested gene in grey. Lower part (plot_D): the groups by the number of intestinal
# studies in which each gene is 2-fold up in EC (rows); the mixed genes (2 of 3 studies) in the middle row.
GKEY <- c(G1_EC_GENES_SC_SIC_LACK = "G1", G2_EC_GENES_SC_SIC_HAVE = "G2", G3_SC_SIC_OWN_PROGRAM = "G3")   # table values
F_ROWS <- c("0 or 1 of 3", "2 of 3 (mixed)", "All 3 intestinal studies")              # bottom to top
gr <- read_table("gene_groups.tsv.gz"); mx <- read_table("mixed_genes.tsv")
fd <- rbind(data.frame(gene = gr$gene, g = unname(GKEY[gr$group]), row = ifelse(gr$gut_up_of_3 == 3, F_ROWS[3], F_ROWS[1])),
            data.frame(gene = mx$gene, g = "Mixed", row = F_ROWS[2]))
fd$x <- dv$logFC[match(fd$gene, dv$gene)]
fd$row <- factor(fd$row, F_ROWS); fd$g <- factor(fd$g, names(GROUP_COLS))
set.seed(20261004); fd$yj <- as.integer(fd$row) + runif(nrow(fd), -0.24, 0.24)          # spread within the row
n <- table(fd$g)
F_YLAB <- c(sprintf("0 or 1 of 3\nG3: %d", n[["G3"]]), sprintf("2 of 3\n(mixed)\n%d, no group", n[["Mixed"]]),
            sprintf("All 3\nG1: %d\nG2: %d", n[["G1"]], n[["G2"]]))
# the labeled genes: the four EC markers and the genes the text names
D_LABEL_GENES <- list(G1 = c("REG4", "FOLH1", "CEACAM20", "HOXA10", "OR51E1"),
                      G2 = c("TPH1", "SLC18A1", "FEV", "LMX1A", "DDC", "ASCL1"),
                      G3 = c("NEUROD4", "GLP1R", "STAC"))
stopifnot(all(unlist(lapply(names(D_LABEL_GENES), function(g) D_LABEL_GENES[[g]] %in% fd$gene[fd$g == g]))))
# Dots: filled circles with a thin black outline, outline / dot size 0.1 in both parts.
DOT_EDGE_RATIO <- 0.15 / 1.5
V_DOT_SIZE <- 1.5; E_DOT_SIZE <- 1.2; E_DOT_STROKE <- E_DOT_SIZE * DOT_EDGE_RATIO
# Gene labels of the lower part, placed by a fixed rule for its drawn size (pw x ph in):
#   1. The dot of each labeled gene is drawn at the edge of its row band that faces its label: band center +/- E_PULL (0.25;
#      the other dots are spread over +/- 0.24 with a fixed seed, so the height of a dot inside its band carries no value).
#      x (the value), the band and the color are those of the gene. Labeled dots are drawn on top of the others.
#   2. Label rows sit in the empty space between the bands: two rows above the top band and two below it (a near row next
#      to the band, a far row beyond it), and one row above the bottom band (G3). Within a row, labels are in the x order
#      of their dots, so their leaders cannot cross; each label is packed as close to the x of its own dot as the row allows.
#   3. A near-row label sits directly over (or under) its dot, joined by a short vertical tick. Far-row and G3 leaders are
#      straight lines from the dot rim to the nearest point of the facing edge of the label.
#   4. The 11 top-band labels are split over the four rows as in E_LABEL_ROWS: the cheapest split (shortest total sideways
#      leader run, near rows preferred) in which no leader crosses another leader, passes through a label, or passes over
#      any other dot. d_label_layout(..., rows = NULL) searches every split, cheapest first (about 5 minutes).
D_YTOP <- 3.70                                      # top of the y axis of the lower part
E_PULL <- 0.25                                      # band-edge display offset of a labeled dot (data units)
pack_1d <- function(want, w, gap, lo, hi) {           # centers closest to want with no overlap, inside [lo, hi]
  o <- order(want); want <- want[o]; w <- w[o]
  cl <- lapply(seq_along(want), function(i) i)
  repeat {
    pos <- unlist(lapply(cl, function(k) { tot <- sum(w[k]) + gap * (length(k) - 1); m <- mean(want[k])
      m <- min(max(m, lo + tot / 2), hi - tot / 2); m - tot / 2 + cumsum(w[k] + gap) - gap - w[k] / 2 }))
    j <- which(diff(pos) < (w[-1] + w[-length(w)]) / 2 + gap - 1e-9 & diff(rep(seq_along(cl), lengths(cl))) != 0)
    if (!length(j)) break
    a <- rep(seq_along(cl), lengths(cl))[j[1]]; cl[[a]] <- c(cl[[a]], cl[[a + 1]]); cl[[a + 1]] <- NULL
  }
  pos[order(o)]
}
# geometry helpers, all in inches
seg_cross <- function(a, b) {                          # do segments a and b (x, y, xend, yend) cross?
  o <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
  o(a[1], a[2], a[3], a[4], b[1], b[2]) * o(a[1], a[2], a[3], a[4], b[3], b[4]) < 0 &&
    o(b[1], b[2], b[3], b[4], a[1], a[2]) * o(b[1], b[2], b[3], b[4], a[3], a[4]) < 0 }
seg_pts <- function(s, n = 60) { t <- seq(0, 1, length.out = n); cbind(s[1] + t * (s[3] - s[1]), s[2] + t * (s[4] - s[2])) }
# leader faults of one layout (inches): leader pairs that cross, leaders that pass through a label other than their own
# (boxes grown by `pad`), other dots a leader passes over (center closer than the dot radius plus `pad`), and leaders
# hidden by the zero line at x = zx (more than a quarter of the leader within 0.012 in of it)
e_leader_metrics <- function(lab, led, dots, rd, zx, pad = 0.004) {
  n <- nrow(led); S <- as.matrix(led[c("x", "y", "xend", "yend")]); cross <- 0L
  on_zero <- sum(vapply(seq_len(n), function(i) mean(abs(seg_pts(S[i, ], 100)[, 1] - zx) < 0.012) > 0.25, TRUE))
  if (n > 1) for (i in 1:(n - 1)) for (j in (i + 1):n) if (seg_cross(S[i, ], S[j, ])) cross <- cross + 1L
  thru <- 0L; over <- 0L
  for (i in seq_len(n)) { s <- S[i, ]; bx <- range(s[c(1, 3)]); by <- range(s[c(2, 4)])
    k <- which(lab$gene != led$gene[i] & lab$x + lab$w / 2 + pad > bx[1] & lab$x - lab$w / 2 - pad < bx[2] &
               lab$y + lab$h / 2 + pad > by[1] & lab$y - lab$h / 2 - pad < by[2])
    if (length(k)) { P <- seg_pts(s, 200)
      thru <- thru + sum(vapply(k, function(m) any(abs(P[, 1] - lab$x[m]) < lab$w[m] / 2 + pad & abs(P[, 2] - lab$y[m]) < lab$h[m] / 2 + pad), TRUE)) }
    o <- which(dots$gene != led$gene[i] & dots$x > bx[1] - rd - pad & dots$x < bx[2] + rd + pad & dots$y > by[1] - rd - pad & dots$y < by[2] + rd + pad)
    if (length(o)) { vx <- s[3] - s[1]; vy <- s[4] - s[2]                   # exact distance from each dot center to the segment
      t <- pmin(1, pmax(0, ((dots$x[o] - s[1]) * vx + (dots$y[o] - s[2]) * vy) / (vx^2 + vy^2)))
      over <- over + sum((s[1] + t * vx - dots$x[o])^2 + (s[2] + t * vy - dots$y[o])^2 < (rd + pad)^2) } }
  c(crossings = cross, through_labels = thru, dots_crossed = over, on_zero_line = on_zero) }
e_dot_radius <- function() (E_DOT_SIZE * .pt + E_DOT_STROKE * .stroke / 2) / 72 / 2   # in, as ggplot draws shape 21

# the row of each top-band label (the result of the search in d_label_layout(..., rows = NULL)); the G3 labels always
# take the row above the bottom band
E_LABEL_ROWS <- c(REG4 = "above_near", HOXA10 = "above_near", CEACAM20 = "above_far", TPH1 = "above_far", DDC = "above_far",
                  ASCL1 = "above_far", OR51E1 = "below_near", FOLH1 = "below_far", SLC18A1 = "below_far", FEV = "below_far",
                  LMX1A = "below_far")
d_label_layout <- function(pw, ph, rows = E_LABEL_ROWS) {
  upx <- diff(D_XLIM) / pw; upy <- (D_YTOP - 0.55) / ph     # data units per inch
  X <- function(x) (x - D_XLIM[1]) / upx; Y <- function(y) (y - 0.55) / upy
  g <- fd[fd$gene %in% unlist(D_LABEL_GENES), c("gene", "g", "x", "yj")]; g <- g[order(g$x), ]
  png(tempfile(fileext = ".png"), 3, 3, units = "in", res = DPI, type = "cairo")
  g$w <- vapply(g$gene, function(s) str_w(s, face = "italic"), 0)                 # label width (in)
  g$h <- vapply(g$gene, function(s) { pushViewport(viewport(gp = gpar(fontfamily = FONT, fontsize = PT, fontface = "italic")))
    v <- convertHeight(stringHeight(s), "in", valueOnly = TRUE); popViewport(); v }, 0)   # label ink height (in)
  invisible(dev.off())
  rd <- e_dot_radius(); hm <- max(g$h)
  gap <- 0.05; pad <- 0.03; lend <- 0.010; tick <- 0.026      # in: between labels; dot inside label; leader to label; tick
  g$px <- X(g$x); x0 <- 0.01; x1 <- pw - 0.01                 # label room: the panel, 0.01 in in from each side
  oth <- fd[!fd$gene %in% g$gene, ]; dots_o <- data.frame(gene = oth$gene, x = X(oth$x), y = Y(oth$yj))
  yA_dot <- Y(3 + E_PULL); yB_dot <- Y(3 - E_PULL); yG_dot <- Y(1 + E_PULL)
  grey <- fd$yj[fd$row == F_ROWS[2]]
  RW <- data.frame(lane = c("above_near", "above_far", "below_near", "below_far"), side = c(1, 1, -1, -1), hug = c(TRUE, FALSE, TRUE, FALSE),
                   y = c(yA_dot + rd + tick + hm / 2, Y(D_YTOP) - 0.008 - hm / 2, yB_dot - rd - tick - hm / 2, Y(max(grey)) + rd + 0.010 + hm / 2),
                   ydot = c(yA_dot, yA_dot, yB_dot, yB_dot))
  rowG <- Y(min(grey)) - rd - 0.012 - hm / 2
  if (RW$y[2] - RW$y[1] < hm + 0.015 || RW$y[3] - RW$y[4] < hm + 0.015) stop("2D: no room for two label rows on each side of the top band")
  leader <- function(i, cx, row, ydot, side) {      # side +1: label above its dot, -1: below; dot edge to the facing edge of the label
    ax <- pmin(pmax(g$px[i], cx - g$w[i] / 2 + pad), cx + g$w[i] / 2 - pad); ay <- row - side * (g$h[i] / 2 + lend)
    dx <- ax - g$px[i]; dy <- ay - ydot; L <- sqrt(dx^2 + dy^2)
    data.frame(gene = g$gene[i], x = ax, y = ay, xend = g$px[i] + dx / L * rd, yend = ydot + dy / L * rd) }
  # every subset of the 11 top-band labels, once: packed centers in one row, whether it fits, whether every dot lies inside
  # its own label (a near row), and its cost (in) as a near row (label center off its dot, x 0.25) or a far row (sideways
  # leader run, plus 0.03 per label so a near row is preferred)
  top <- which(g$g %in% c("G1", "G2")); n <- length(top); M <- 2^n
  bits <- t(vapply(0:(M - 1), function(m) bitwAnd(m, 2^(0:(n - 1))) > 0, logical(n)))
  cen <- vector("list", M); fits <- hug_ok <- logical(M); hug_c <- far_c <- rep(Inf, M)
  for (m in seq_len(M)) { i <- top[bits[m, ]]
    if (!length(i)) { cen[[m]] <- numeric(); fits[m] <- hug_ok[m] <- TRUE; hug_c[m] <- far_c[m] <- 0; next }
    if (sum(g$w[i]) + gap * (length(i) - 1) > x1 - x0) next
    fits[m] <- TRUE; c0 <- pack_1d(g$px[i], g$w[i], gap, x0, x1); cen[[m]] <- c0
    ax <- pmin(pmax(g$px[i], c0 - g$w[i] / 2 + pad), c0 + g$w[i] / 2 - pad)
    far_c[m] <- sum(abs(ax - g$px[i])) + 0.03 * length(i)
    hug_ok[m] <- all(abs(g$px[i] - c0) <= g$w[i] / 2 - pad); if (hug_ok[m]) hug_c[m] <- 0.25 * sum(abs(c0 - g$px[i])) }
  full <- M - 1; HG <- which(hug_ok) - 1; mm <- 0:(M - 1)
  cand <- list()
  for (a in HG) for (b in HG) { if (bitwAnd(a, b)) next
    r <- full - a - b; s <- mm[bitwAnd(mm, r) == mm]; t2 <- r - s
    cost <- hug_c[a + 1] + hug_c[b + 1] + far_c[s + 1] + far_c[t2 + 1]; k <- is.finite(cost)
    if (any(k)) cand[[length(cand) + 1]] <- cbind(a, b, s[k], t2[k], cost[k]) }
  cand <- do.call(rbind, cand); cand <- cand[order(cand[, 5], cand[, 1], cand[, 2], cand[, 3]), , drop = FALSE]
  build <- function(cd) {                           # one assignment (near above, near below, far above, far below masks)
    ms <- cd[c(1, 3, 2, 4)]; lab <- NULL; lead <- NULL                   # RW order: above_near, above_far, below_near, below_far
    for (k in 1:4) { i <- top[bits[ms[k] + 1, ]]; if (!length(i)) next; c0 <- cen[[ms[k] + 1]]
      lab <- rbind(lab, data.frame(gene = g$gene[i], x = c0, y = RW$y[k], w = g$w[i], h = g$h[i], lane = RW$lane[k]))
      lead <- rbind(lead, if (RW$hug[k]) data.frame(gene = g$gene[i], x = g$px[i], y = RW$y[k] - RW$side[k] * (g$h[i] / 2 + lend),
                                                     xend = g$px[i], yend = RW$ydot[k] + RW$side[k] * rd)
                          else leader(i, c0, RW$y[k], RW$ydot[k], RW$side[k])) }
    dd <- rbind(dots_o, data.frame(gene = lab$gene, x = g$px[match(lab$gene, g$gene)], y = ifelse(grepl("^above", lab$lane), yA_dot, yB_dot)))
    list(lab = lab, lead = lead, faults = e_leader_metrics(lab, lead, dd, rd, X(0))) }
  best <- NULL
  if (is.null(rows)) {                              # the full search, cheapest first; the first split without a fault wins
    for (q in seq_len(nrow(cand))) { b <- build(cand[q, ]); if (sum(b$faults) == 0) { best <- b; break } }
    if (is.null(best)) stop("2D: no label layout without a crossing, a leader through a label, or a leader over a dot")
  } else {                                          # a given split (E_LABEL_ROWS)
    stopifnot(setequal(names(rows), g$gene[top]), all(rows %in% RW$lane))
    mk <- function(l) sum(2^(which(rows[g$gene[top]] == l) - 1))
    q <- which(cand[, 1] == mk("above_near") & cand[, 2] == mk("below_near") & cand[, 3] == mk("above_far") & cand[, 4] == mk("below_far"))
    if (length(q) != 1) stop("2D: E_LABEL_ROWS is not a valid split at this panel size")
    best <- build(cand[q, ])
  }
  # G3: one row above the bottom band (far-row leaders)
  i <- which(g$g == "G3"); cG <- pack_1d(g$px[i], g$w[i], gap, x0, x1)
  lab <- rbind(best$lab, data.frame(gene = g$gene[i], x = cG, y = rowG, w = g$w[i], h = g$h[i], lane = "g3_above"))
  lead <- rbind(best$lead, leader(i, cG, rowG, yG_dot, 1))
  dots <- data.frame(gene = lab$gene, x = fd$x[match(lab$gene, fd$gene)],
                     y = ifelse(lab$lane == "g3_above", 1 + E_PULL, ifelse(grepl("^above", lab$lane), 3 + E_PULL, 3 - E_PULL)))
  du <- function(d, xs, ys) { for (v in xs) d[[v]] <- D_XLIM[1] + d[[v]] * upx; for (v in ys) d[[v]] <- 0.55 + d[[v]] * upy; d }
  list(labels = transform(du(lab, "x", "y"), w = w * upx, h = h * upy), leaders = du(lead, c("x", "xend"), c("y", "yend")), dots = dots)
}
# The lower part with its labels. The labeled genes leave the base point layer and are drawn on top at their band-edge
# display height (same fill, size and outline). Layer order: the labels (thin white halo), the leaders (mid-grey, thinner
# than the dot outline, ending 0.01 in short of the label), then the labeled dots.
E_LEADER_LWD <- 0.20                                # lwd; the dot outline is E_DOT_STROKE * .stroke / 2 = 0.227
e_with_labels <- function(p, L) {
  lab_g <- L$dots$gene
  stopifnot(is.null(p$layers[[2]]$data) || inherits(p$layers[[2]]$data, "waiver"))
  p$layers[[2]]$data <- fd[!fd$gene %in% lab_g, ]
  ld <- fd[match(lab_g, fd$gene), ]; ld$yj <- L$dots$y
  p + ggrepel::geom_text_repel(data = L$labels, aes(x = x, y = y, label = gene), inherit.aes = FALSE, size = MM, family = FONT, fontface = "italic",
                               colour = "black", bg.colour = "white", bg.r = 0.12, force = 0, force_pull = 0, max.iter = 0,
                               min.segment.length = Inf, box.padding = 0, point.padding = 0, max.overlaps = Inf, seed = 1) +   # drawn where placed
    geom_segment(data = L$leaders, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = "grey40",
                 linewidth = E_LEADER_LWD / .pt, lineend = "butt") +
    geom_point(data = ld, aes(x, yj, fill = g), shape = 21, colour = "black", size = E_DOT_SIZE, stroke = E_DOT_STROKE)
}
# Row labels (the number of studies in bold): drawn twice over the axis text, which stays (transparent) so the layout
# does not move; the first line in bold, the lines under it plain, each with the other lines blank. The axis text ends
# 3.36 pt left of the panel; the y range is 0.55 to D_YTOP.
f_row_label <- function(i, first) {
  ln <- strsplit(F_YLAB[i], "\n", fixed = TRUE)[[1]]; ln[if (first) -1 else 1] <- " "
  annotation_custom(textGrob(paste(ln, collapse = "\n"), x = unit(0, "npc") - unit(3.36, "pt"), y = unit((i - .55) / (D_YTOP - .55), "npc"),
                             hjust = 1, gp = gpar(fontfamily = FONT, fontsize = PT, col = "black", lineheight = .85,
                                                  fontface = if (first) "bold" else "plain")))
}

plot_D <- ggplot(fd, aes(x, yj, fill = g)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.25) +
  geom_point(shape = 21, colour = "black", size = E_DOT_SIZE, stroke = E_DOT_STROKE) +
  scale_fill_manual(values = GROUP_COLS, guide = "none") +
  scale_y_continuous(breaks = 1:3, labels = F_YLAB, limits = c(0.55, D_YTOP), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(-10, -5, 0, 5, 10)) +
  lapply(1:3, f_row_label, first = TRUE) + lapply(1:3, f_row_label, first = FALSE) + coord_cartesian(xlim = D_XLIM, expand = FALSE, clip = "off") +
  labs(x = CD_XTITLE, y = NULL) +
  theme_fig2() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(lineheight = 0.85, colour = "transparent"))
D_PANEL <- panel_box(plot_D, at("D_plot")[["w"]], at("D_plot")[["h"]])
plot_D <- e_with_labels(plot_D, d_label_layout(D_PANEL$r - D_PANEL$l, D_PANEL$b - D_PANEL$t))

# The upper part: every tested gene in grey, the group genes in their group color on top (G2 first, then G1, then G3).
dv$g <- substr(gr$group, 1, 2)[match(dv$gene, gr$gene)]
stopifnot(identical(as.vector(table(dv$g)), c(28L, 34L, 84L)), all(dv$call[dv$g %in% "G1"] == "NATIVE_EC_HIGHER"),
          all(dv$call[dv$g %in% "G3"] == "SC_SIC_HIGHER"), !any(dv$call[dv$g %in% "G2"] == "NATIVE_EC_HIGHER"))
dvg <- dv[!is.na(dv$g), ]; dvg <- dvg[order(match(dvg$g, c("G2", "G1", "G3"))), ]
plot_V <- ggplot(dv, aes(difference, nlp)) +
  geom_hline(yintercept = -log10(fdr_p), linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_point(data = dv[is.na(dv$g), ], colour = "grey82", size = 0.45, alpha = 0.6) +
  geom_point(data = dvg, aes(fill = g), shape = 21, colour = "black", stroke = V_DOT_SIZE * DOT_EDGE_RATIO, size = V_DOT_SIZE) +
  annotate("text", x = max(dv$difference), y = -log10(fdr_p), label = "FDR 0.05", hjust = 1, vjust = 1.5, size = MM, colour = "black", family = FONT) +
  scale_fill_manual(values = GROUP_COLS, guide = "none") +
  coord_cartesian(xlim = D_XLIM, ylim = D_YLIM, expand = FALSE) +
  labs(x = NULL, y = expression("−log10" ~ italic(p))) + theme_fig2()
# the plot area of the upper part starts and ends where that of the lower part does (the row labels of the lower part set
# its left edge)
local({ vb <- panel_box(plot_V, at("V_plot")[["w"]], at("V_plot")[["h"]])
  plot_V <<- plot_V + theme(plot.margin = margin(1, 3 + (vb$r - D_PANEL$r) * 72.27, 1, 1 + (D_PANEL$l - vb$l) * 72.27))
  v2 <- panel_box(plot_V, at("V_plot")[["w"]], at("V_plot")[["h"]])
  if (abs(v2$l - D_PANEL$l) * DPI >= 1 || abs(v2$r - D_PANEL$r) * DPI >= 1 || !isTRUE(all.equal(v2$xr, D_PANEL$xr))) stop("2D: the two parts do not line up") })
