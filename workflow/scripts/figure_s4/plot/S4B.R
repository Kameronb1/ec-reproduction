# Figure S4B: G1, G2 and G3 levels in adult human brain populations (Siletti 2023), one point per donor (median over the
# genes of the group of log2(1 + CPM)), the median of donors (tick), and the SC-SIC and SC-beta medians of Figure 3A
# (dashed lines). Neurons first, then non-neuronal cells, each ordered by G3 (highest first). Page layout is in helpers.R.
BD <- as.data.table(read_table("brain_populations_by_donor.tsv")); BS <- as.data.table(read_table("brain_populations_summary.tsv"))
BREF <- as.data.table(read_table("brain_reference_medians.tsv"))
stopifnot(all(BD$level == "population"), all(BS$level == "population"), all(BD$nuclei >= 30L), all(BS$donors >= 2L))
BR_G <- c("G1", "G2", "G3")
BR_HDR <- c(G3 = "G3: SC-SIC-specific program (84)", G2 = "G2: shared EC genes (34)", G1 = "G1: EC genes low in SC-SICs (28)")
ordg <- function(neu) BS[g == "G3" & neuronal == neu][order(-median_over_donors, population)]$population
BR_ROWS <- list(neu = ordg(TRUE), non = ordg(FALSE))
BR_GHDR <- c(neu = "Neurons", non = "Non-neuronal cells, midbrain")
BR_STUDY <- "Siletti 2023, adult human brain"
BR_REF <- c("SC-SIC" = "SC-SIC", "SC-beta" = "SC-beta")
nd <- BS[g == "G3"]; BR_LAB <- setNames(sprintf("%s (%d)", nd$population, nd$donors), nd$population)
BR_LIM <- c(-.2, 8.4); BR_BRK <- seq(0, 8, 2)
if (min(BD$median_level, BREF$median_over_samples) < BR_LIM[1] || max(BD$median_level, BREF[pop != "Primary intestinal EC"]$median_over_samples) > BR_LIM[2]) stop("a brain value falls off the axis")
BR_W <- 7.3
BLB <- with_measure(list(lab = max(str_in(BR_LAB, PT_GENE)), hdr = str_in("Population (donors)", PT, "bold"),
                         sec = str_in(BR_STUDY, PT, "bold"), ghd = max(str_in(BR_GHDR, PT)), chd = str_in(BR_HDR, PT, "bold"),
                         ref = str_in(BR_REF, PT_GENE)))
BR_LAB_R <- .04 + max(BLB$lab, BLB$hdr) + .02
if (max(BLB$sec, BLB$ghd) > BR_LAB_R + .1) stop("a section header runs into the plots")
BR_X1 <- BR_LAB_R + .14; BR_GAP <- .18; BR_PW <- (BR_W - BR_X1 - 2 * BR_GAP - .06) / 3
if (max(BLB$chd) > BR_PW + BR_GAP - .04) stop("a column header runs into the next column")
BR_XL <- setNames(BR_X1 + (0:2) * (BR_PW + BR_GAP), BR_G)
bxmap <- function(v, g) BR_XL[[g]] + (v - BR_LIM[1]) / diff(BR_LIM) * BR_PW
BR_SEC_Y <- .31; BR_REFL_Y <- c(.31, .42)                       # study header; the two reference-line labels
BR_GH_Y <- c(neu = .55, non = NA); BR_ROW0 <- c(neu = .55 + .15, non = NA)
BR_GH_Y[["non"]] <- BR_ROW0[["neu"]] + length(BR_ROWS$neu) * RB + .07; BR_ROW0[["non"]] <- BR_GH_Y[["non"]] + .15
BR_AX_Y <- BR_ROW0[["non"]] + length(BR_ROWS$non) * RB + .03
BR_KEY_Y <- BR_AX_Y + .38; BR_H <- BR_KEY_Y + .14
BR_AXT <- expression("Median over the genes of the group, log"[2] * "(1 + CPM); one point per donor")
BR_REF_COL <- POP_COL[names(BR_REF)]
# positions of every drawn mark
set.seed(2)
BR_YC <- rbindlist(lapply(names(BR_ROWS), function(k) data.table(population = BR_ROWS[[k]], grp = k, yc = BR_ROW0[[k]] + (seq_along(BR_ROWS[[k]]) - .5) * RB)))
BPT <- merge(BD[, .(population, neuronal, donor, nuclei, g, value = median_level)], BR_YC, by = "population")
BPT[, y := yc + runif(.N, -.2, .2) * RB]
BPT[, color := fifelse(neuronal, GROUP_COL[g], OTHER_COL)]
BMD <- merge(BS[, .(population, neuronal, g, value = median_over_donors, donors)], BR_YC, by = "population")
draw_brain <- function() {
  .VH <<- BR_H
  for (g in BR_G) {
    grid.text(BR_HDR[[g]], XU(BR_XL[[g]]), YU(HDR_Y), just = c("left", "top"), gp = gp(PT, "bold"))
    grid.rect(XU(BR_XL[[g]]), YU(CHIP_Y), width = unit(BR_PW, "in"), height = unit(.07, "in"), just = c("left", "top"),
              gp = gpar(fill = GROUP_COL[[g]], col = NA))
  }
  grid.text("Population (donors)", XU(BR_LAB_R), YU(HDR_Y), just = c("right", "top"), gp = gp(PT, "bold"))
  grid.text(BR_STUDY, XU(.04), YU(BR_SEC_Y), just = c("left", "top"), gp = gp(PT, "bold"))
  ybot <- BR_AX_Y
  for (k in names(BR_ROWS)) {
    rows <- BR_ROWS[[k]]; y0 <- BR_ROW0[[k]]; yb <- y0 + length(rows) * RB; yc <- BR_YC[grp == k]$yc
    grid.text(BR_GHDR[[k]], XU(.04), YU(BR_GH_Y[[k]]), just = c("left", "top"), gp = gp(PT))
    grid.text(unname(BR_LAB[rows]), XU(BR_LAB_R), YU(yc), just = c("right", "centre"), gp = gp(PT_GENE))
    for (g in BR_G) for (b in BR_BRK) grid.segments(XU(bxmap(b, g)), YU(y0), XU(bxmap(b, g)), YU(yb), gp = gpar(col = GRID_COL, lwd = .5))
  }
  for (g in BR_G) {                                              # reference lines with direct labels, behind the points
    gc <- g                                                      # a name that is not a column, for the data.table filters
    for (i in seq_along(BR_REF)) {
      r <- names(BR_REF)[i]; v <- BREF[pop == r & g == gc]$median_over_samples; x <- bxmap(v, g)
      grid.segments(XU(x), YU(BR_REFL_Y[i] - .01), XU(x), YU(ybot), gp = gpar(col = BR_REF_COL[[r]], lwd = .8, lty = "22"))
      w <- BLB$ref[i]; right <- x + .03 + w > BR_XL[[g]] + BR_PW
      if (right && x - .03 - w < BR_XL[[g]]) stop("no room for the ", r, " label in ", g)
      lx <- if (right) x - .03 - w else x + .03                   # white box under the label, so a crossing dashed line is masked
      grid.rect(XU(lx - .01), YU(BR_REFL_Y[i] - .005), width = unit(w + .02, "in"), height = unit(.105, "in"), just = c("left", "top"), gp = gpar(fill = "white", col = NA))
      grid.text(BR_REF[[i]], XU(if (right) x - .03 else x + .03), YU(BR_REFL_Y[i]), just = c(if (right) "right" else "left", "top"),
                gp = gpar(fontfamily = FONT, fontsize = PT_GENE, col = BR_REF_COL[[r]]))
    }
    pp <- BPT[g == gc]
    grid.points(XU(bxmap(pp$value, g)), YU(pp$y), pch = 21, size = unit(.052, "in"), gp = gpar(fill = pp$color, col = "black", lwd = EDGE_LWD))
    mm <- BMD[g == gc]
    grid.segments(XU(bxmap(mm$value, g)), YU(mm$yc - .32 * RB), XU(bxmap(mm$value, g)), YU(mm$yc + .32 * RB),
                  gp = gpar(col = "grey15", lwd = 1.6, lineend = "butt"))
    grid.segments(XU(BR_XL[[g]]), YU(BR_AX_Y), XU(BR_XL[[g]] + BR_PW), YU(BR_AX_Y), gp = gpar(col = "black", lwd = .7))
    bx <- bxmap(BR_BRK, g)
    grid.segments(XU(bx), YU(BR_AX_Y), XU(bx), YU(BR_AX_Y + .018), gp = gpar(col = "black", lwd = .6))
    grid.text(format(BR_BRK), XU(bx), YU(BR_AX_Y + .035), just = c("centre", "top"), gp = gp())
  }
  grid.text(BR_AXT, XU((BR_XL[[BR_G[1]]] + BR_XL[[BR_G[3]]] + BR_PW) / 2), YU(BR_AX_Y + .17), just = c("centre", "top"), gp = gp())
  three <- key_item("Neurons, one donor", .34, function(x, y) {
    grid.points(XU(x + .0425 + c(0, .1, .2)), YU(rep(y + .0425, 3)), pch = 21, size = unit(.065, "in"),
                gp = gpar(fill = GROUP_COL[BR_G], col = "black", lwd = EDGE_LWD)) })
  grey1 <- key_item("Non-neuronal cells, one donor", .14, function(x, y)
    grid.points(XU(x + .0425), YU(y + .0425), pch = 21, size = unit(.065, "in"), gp = gpar(fill = OTHER_COL, col = "black", lwd = EDGE_LWD)))
  key_row(list(three, grey1, tick_item("Median of donors")), BR_XL[[BR_G[1]]] - .3, BR_XL[[BR_G[3]]] + BR_PW - BR_XL[[BR_G[1]]] + .3, BR_KEY_Y)
}
# the letter, then the panel at its page place
draw_panel <- function() {
  reset_metric_cache()
  letter_at("B", LET_X, LET_B)
  pushViewport(viewport(x = unit(X0, "in"), y = unit(H - TOP_B - BR_H, "in"), width = unit(BR_W, "in"), height = unit(BR_H, "in"), just = c("left", "bottom")))
  draw_brain(); popViewport()
}
