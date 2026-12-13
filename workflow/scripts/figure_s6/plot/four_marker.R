# Supplementary Figure S6D, sourced by page.R: the four-marker score in grafts and extended culture. Per row, the share of
# SC-SICs and SC-beta cells with a four-marker score at or above the cutoff, start (open circle) to graft or extended
# culture (arrowhead), each sample weighted equally (four_marker_row_shares.tsv of the Figure 4 unit); beside it the four
# EC markers' expression change (log2, C_bars.tsv). The label table names the study, "Line: start → end" and the samples
# at each row end (row_samples.tsv). fm_build() returns an environment whose draw() draws the panel in page inches
# (top-left origin) between the left edge X0 and the right edge RIGHT, its header TOP in below the page top.
fm_build <- function(TOP, X0, RIGHT) {
  e <- new.env(parent = globalenv())
  e$TOP <- TOP; e$X0 <- X0; e$RIGHT <- RIGHT
  evalq({
    RU <- .115; B_HEAD_DY <- .22; B_KEY_DY <- .04; SEC_PT <- 7.5
    SECTION <- c(graft = "Grafts (in mice)", cult = "Extended culture (in vitro)")
    B_TEXT <- c(n1 = "Samples", n2 = "start → end")
    TAB_HEAD <- c(study = "Study", line = "Line: start → end")
    C_HEAD <- c(C1 = "Four-marker score at or above the cutoff", C2 = "Four EC markers")
    C_AXIS <- c(C1 = "Cells at or above the cutoff (%)", C2 = "Expression change (log2)")
    MARKERS_NOTE <- c(lead = "Four EC markers: ", genes = "TPH1, SLC18A1, FEV, LMX1A")
    ROWS <- data.frame(
      id = c("A-HUES8", "A-WS4", "B-0-M1", "B-0-M3", "B-3-M6-CTRL", "B-3-M6-STZ", "H-10w", "P-TXP", "B-w0-w6", "P-w2-m6", "P-w2-m12"),
      study = c("Augsornworawat 2020", "Augsornworawat 2020", rep("Balboa 2022", 4), "Du 2022", "Augsornworawat 2023",
                "Balboa 2022", "Augsornworawat 2023", "Augsornworawat 2023"),
      short = c("HUES8: stage 6 → 6-mo graft", "WS4corr: stage 6 → 6-mo graft", "H1: stage 7 wk 0 → 1-mo graft", "H1: stage 7 wk 0 → 3-mo grafts (pooled)",
                "H1: stage 7 wk 3 → 6-mo graft (control host)", "H1: stage 7 wk 3 → 6-mo graft (STZ host)", "hCiPSC: stage 6 day 2 → 10-wk graft",
                "HUES8 (nuclei): day 33 → 6-mo graft pools", "H1: stage 7 wk 0 → wk 6", "HUES8 (nuclei): day 33 → mo 6", "HUES8 (nuclei): day 33 → mo 12"),
      y = c(1:8, 10.25, 11.25, 12.25), stringsAsFactors = FALSE)
    CULT <- ROWS$id[9:11]
    Y_SEC <- c(graft = 0, cult = 9.125)
    YR <- c(max(ROWS$y) + .6, -.6); BAND_ROWS <- ROWS$y[seq(1, nrow(ROWS), by = 2)]
    rowy <- function(id, yy = ROWS$y) yy[match(id, ROWS$id)]
    sep <- function(at = 9.55) geom_hline(yintercept = at, color = "#9A9A9A", linetype = "dotted", linewidth = .3)
    yrows <- function(yr = YR) scale_y_reverse(limits = yr, breaks = NULL, expand = c(0, 0))
    YA <- list(y = ROWS$y, yr = YR, sep = 9.55); YC <- YA
    RS <- read_table("row_samples.tsv", "figure4")
    REF <- setNames(strsplit(RS$ref_samples, ";"), RS$id); TEST <- setNames(strsplit(RS$test_samples, ";"), RS$id)
    nsamp <- function(L) vapply(L, function(s) length(unlist(strsplit(s, "+", fixed = TRUE))), 0L)   # a pooled end ("a+b+c") counts its samples
    NCOUNT <- setNames(sprintf("%d → %d", nsamp(REF[ROWS$id]), nsamp(TEST[ROWS$id])), ROWS$id)
    # ---- data ----
    CPCT <- read_table("four_marker_row_shares.tsv", "figure4")       # per row end, samples weighted equally (ec_calls.R)
    PC <- do.call(rbind, lapply(split(CPCT, paste(CPCT$id, CPCT$population)), function(x)
      data.frame(id = x$id[1], population = x$population[1], from = x$pct[x$end == "from"], to = x$pct[x$end == "to"], stringsAsFactors = FALSE)))
    PC <- PC[order(match(PC$id, ROWS$id), match(PC$population, c("SC_SIC", "SC_BETA"))), ]; rownames(PC) <- NULL
    stopifnot(nrow(PC) == 2L * nrow(ROWS))
    C_OFF <- c(SC_SIC = -.18, SC_BETA = .18)
    PC$y <- rowy(PC$id, YC$y) + C_OFF[PC$population]
    XL1 <- c(-3, 103)                                                  # 0 to 100 %, with room for a circle or head at 0 or 100
    CB <- read_table("C_bars.tsv", "figure4"); CB <- CB[CB$id %in% ROWS$id & CB$population %in% c("SC_SIC", "SC_BETA"), ]
    CB$y <- rowy(CB$id, YC$y) + c(SC_SIC = -.18, SC_BETA = .18)[CB$population]; CB$col <- POP_COL[CB$population]
    BV <- CB$four_marker
    XL2 <- c(min(-3.9, floor(min(BV) * 2) / 2 - .2), max(1.2, ceiling(max(BV) * 2) / 2 + .2))
    # ---- plots and measured layout ----
    colplot <- function(xlim, brk, lab, xline = NULL, minor = waiver()) ggplot() + sep(YC$sep) +
      (if (!is.null(xline)) geom_vline(xintercept = xline, color = "#777777", linewidth = .3)) +
      scale_x_continuous(limits = xlim, breaks = brk, labels = lab, minor_breaks = minor, expand = c(0, 0)) + yrows(YC$yr) + labs(x = NULL, y = NULL, title = NULL) + th()
    MEASURE_PNG <- tempfile(fileext = ".png"); open_png(MEASURE_PNG)
    B_N_W <- max(str_in(B_TEXT[["n1"]], 7), str_in("start  → end", 7), vapply(NCOUNT, str_in, 0, size = 7))
    TB_X_STUDY <- X0 + .08
    STUDY_W <- max(vapply(unique(ROWS$study), str_in, 0, size = 7, face = "bold"), str_in(TAB_HEAD[["study"]], 7))
    TB_X_LINE <- TB_X_STUDY + STUDY_W + .12
    LINE_W <- max(vapply(ROWS$short, str_in, 0, size = 7), str_in(TAB_HEAD[["line"]], 7))
    TB_N_RIGHT <- TB_X_LINE + LINE_W + .14 + B_N_W
    FM_PANEL_LEFT <- TB_N_RIGHT + .10
    FM_LABEL_PT <- (FM_PANEL_LEFT - X0) * 72.27
    f1 <- colplot(XL1, c(0, 25, 50, 75, 100), c("0", "25", "50", "75", "100")) + theme(plot.margin = margin(2, 9, 0, FM_LABEL_PT))
    f2 <- colplot(XL2, seq(ceiling(XL2[1] / 2) * 2, floor(XL2[2] / 2) * 2, 2), function(x) ifelse(x == 0, "0", sprintf("%+g", x)), xline = 0,
                  minor = seq(ceiling(XL2[1]), floor(XL2[2]), 1)) + theme(plot.margin = margin(2, 4, 0, 6), panel.grid.minor.x = element_line(color = "#E4E4E4", linewidth = .2))
    NP <- vapply(list(f1, f2), function(p) nonpanel_w(ggplotGrob(p)), 0)
    PW <- (RIGHT - X0 - sum(NP)) * c(.6, .4)
    C_W <- NP + PW; C_X <- X0 + c(0, C_W[1])
    C_PANEL_TOP <- TOP + B_HEAD_DY + 7.5 / 72; C_SUB_BASE <- C_PANEL_TOP - .069
    T2G <- align_h(list(f1, f2)); pr2 <- T2G[[1]]$layout$t[T2G[[1]]$layout$name == "panel"]
    C_PLOT_Y <- C_PANEL_TOP - sum(convertHeight(T2G[[1]]$heights[seq_len(pr2 - 1L)], "in", valueOnly = TRUE))
    C_H <- nonpanel_h(T2G[[1]]) + (YR[1] - YR[2]) * RU
    stopifnot(abs(panels_in(T2G[[1]], C_X[1], C_PLOT_Y, C_W[1], C_H)[[1]]$left_in - FM_PANEL_LEFT) < .002)
    C_AX_H <- .17
    C_KEY_TOP <- C_PLOT_Y + C_H + C_AX_H + B_KEY_DY
    K_START_X <- X0 + .04 + CIRCLE_R
    ipu_C1 <- PW[1] / diff(XL1)
    BOTTOM <- C_KEY_TOP + .135
    invisible(dev.off()); unlink(MEASURE_PNG)
    PC$thr <- HEAD_MIN_IN / ipu_C1; PC$stub <- STUB_IN / ipu_C1
    pC1 <- f1 + lapply(c("SC_SIC", "SC_BETA"), function(k) arrows_ef(PC[PC$population == k, ], POP_COL[[k]]))
    pC2 <- f2 + geom_segment(data = CB, aes(x = 0, xend = four_marker, y = y, yend = y, color = I(col)), linewidth = .9)
    # ---- page pieces ----
    yv_of <- function(b1, Y = YA) function(v) b1$top_in + (v - Y$yr[2]) / (Y$yr[1] - Y$yr[2]) * b1$height_in
    band_full <- function(b1, x0 = X0, x1 = RIGHT, Y = YA) {
      yv <- yv_of(b1, Y)
      for (r in BAND_ROWS) grid.rect(x = unit(x0, "in"), y = unit(H - yv(r - .5), "in"), width = unit(x1 - x0, "in"), height = unit(yv(r + .5) - yv(r - .5), "in"),
                                     just = c("left", "top"), gp = gpar(fill = "black", alpha = BAND_ALPHA, col = NA)) }
    row_base <- function(yc) yc + asc_in("H", 7) / 2
    section_heads <- function(b1, Y = YA) {
      yv <- yv_of(b1, Y)
      base <- c(graft = yv(Y_SEC[["graft"]]) + asc_in("H", SEC_PT, "bold") / 2, cult = yv(Y_SEC[["cult"]]) + asc_in("H", SEC_PT, "bold") / 2)
      for (k in names(base)) text_bl(SECTION[[k]], X0, base[[k]], size = SEC_PT, face = "bold") }
    draw <- function() {
      t2 <- align_h(lapply(list(pC1, pC2), nobg))
      bx <- lapply(1:2, function(i) panels_in(t2[[i]], C_X[i], C_PLOT_Y, C_W[i], C_H)[[1]]); names(bx) <- c("C1", "C2")
      band_full(bx$C1)
      for (i in 1:2) draw_at(t2[[i]], C_X[i], C_PLOT_Y, C_W[i], C_H)
      yv <- yv_of(bx$C1)
      first <- c(TRUE, ROWS$study[-1] != ROWS$study[-nrow(ROWS)]) | ROWS$id == CULT[1]
      for (i in seq_len(nrow(ROWS))) { b <- row_base(yv(ROWS$y[i]))
        if (first[i]) text_bl(ROWS$study[i], TB_X_STUDY, b, face = "bold")
        text_arrow(ROWS$short[i], TB_X_LINE, b); text_arrow(NCOUNT[[ROWS$id[i]]], TB_N_RIGHT, b, just = "right") }
      section_heads(bx$C1)
      text_bl(TAB_HEAD[["study"]], TB_X_STUDY, C_SUB_BASE); text_arrow(TAB_HEAD[["line"]], TB_X_LINE, C_SUB_BASE)
      text_bl(B_TEXT[["n1"]], TB_N_RIGHT, C_SUB_BASE - 7.5 / 72, just = "right"); text_arrow(B_TEXT[["n2"]], TB_N_RIGHT, C_SUB_BASE, just = "right")
      y_ax <- C_PLOT_Y + C_H + convertHeight(calc_element("axis.title.x.bottom", th())$margin[1], "in", valueOnly = TRUE)
      for (p in names(bx)) { b <- bx[[p]]
        grid.text(C_AXIS[[p]], x = unit(b$left_in + b$width_in / 2, "in"), y = unit(H - y_ax, "in"), just = c("centre", "top"), gp = gpar(fontfamily = "Arial", fontsize = 7, col = "black"))
        text_bl(C_HEAD[[p]], b$left_in + b$width_in / 2, C_SUB_BASE, size = 7, just = "centre") }
      yk <- C_KEY_TOP; x <- start_graft_key(K_START_X, yk) + .30
      x <- population_key(x, yk, c("SC_SIC", "SC_BETA")) + .40
      text_at(MARKERS_NOTE[["lead"]], x, yk - .005); text_at(MARKERS_NOTE[["genes"]], x + str_in(MARKERS_NOTE[["lead"]]), yk - .005, face = "italic")
      key_end <- x + str_in(MARKERS_NOTE[["lead"]]) + str_in(MARKERS_NOTE[["genes"]], face = "italic")
      if (key_end > RIGHT) stop(sprintf("four-marker key ends at %.3f in, past %.3f", key_end, RIGHT)) }
  }, e)
  e
}
