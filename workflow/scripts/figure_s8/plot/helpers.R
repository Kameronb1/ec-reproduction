# Drawing helpers shared by the Supplementary Figure S8 panels: text sizes, colors, the panel theme, the place of each
# panel on the page (inches from the top-left corner of the 7.5 x 10 in page), text metrics and drawing in page inches.
# Sourced by workflow/scripts/common/draw_panel.R, which defines the page size W x H (inches) and opens the page device.

FONT <- "Arial"; TX <- 7; HD <- 7.5; GRID_COL <- "#E4E4E4"      # 7 pt text, 7.5 pt column headers
BAND_FILL <- "#E8E8E8"                                           # row bands
COL <- c(beta = "#4477AA", alpha = "#117733", delta = "#AE8C44")   # cell-type colors of Figure 1D

theme_panel <- function() theme_minimal(base_family = FONT, base_size = TX) +
  theme(text = element_text(color = "black", size = TX), axis.text = element_text(color = "black", size = TX),
        axis.title = element_text(color = "black", size = TX), strip.text = element_text(color = "black", size = HD, face = "bold"),
        legend.text = element_text(color = "black", size = TX), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(color = GRID_COL, linewidth = .2), panel.grid.major.y = element_blank(),
        axis.line.x = element_line(color = "black", linewidth = .35), axis.ticks.x = element_line(color = "black", linewidth = .3),
        axis.ticks.length = unit(1.3, "pt"), plot.margin = margin(2, 6, 2, 2), plot.background = element_blank())

# ---- page geometry (inches from the top-left of the page) -------------------------------------------------------------
LET_X <- .10; RIGHT <- 7.44                                      # panel letters; right edge of both plots
A_X <- .16; A_W <- RIGHT - A_X; A_TOP <- .10; A_H <- 4.05
GAP_AB <- .16
B_X <- .16; B_W <- RIGHT - B_X; B_H <- 4.05
B_TOP <- A_TOP + A_H + GAP_AB

# ---- text metrics on the open device (inches) and drawing in page inches ---------------------------------------------
str_in <- function(s, size = TX, face = "plain") {
  pushViewport(viewport(gp = gpar(fontfamily = FONT, fontsize = size, fontface = face)))
  v <- convertWidth(stringWidth(s), "in", valueOnly = TRUE); popViewport(); v }
text_at <- function(s, x, y, size = TX, face = "plain")         # text with its top at y
  grid.text(s, x = unit(x, "in"), y = unit(H - y, "in"), just = c("left", "top"), gp = gpar(fontfamily = FONT, fontsize = size, fontface = face, col = "black"))
draw_at <- function(g, x, y, w, h) { pushViewport(viewport(x = x / W, y = 1 - y / H, width = w / W, height = h / H, just = c("left", "top")))
  grid.draw(g); popViewport() }
draw_letter <- function(letter, top) text_at(letter, LET_X, top, 11, "bold")

# width of one facet (inches) when gtable g is drawn w inches wide
nonpanel_w <- function(g) { w <- g$widths; sum(convertWidth(w[unitType(w) != "null"], "in", valueOnly = TRUE)) }
facet_w_in <- function(g, w) (w - nonpanel_w(g)) / sum(as.numeric(g$widths[unitType(g$widths) == "null"]))
