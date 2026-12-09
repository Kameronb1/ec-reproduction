# Supplementary Figure S8B: HTR1F, SLC6A4 (SERT), MAOA and MAOB in SC-beta and SC-alpha cells before and after each of
# the eight graft comparisons and three extended-culture (in vitro only) comparisons of Figure 4.
#
# Measure: a cell counts as detected when its ambient-RNA-corrected (SoupX) count of the gene is at least 0.5. All
# samples share one correction script and one set of settings. For each sample the share of detected cells is computed;
# each side of a comparison (before = in vitro start, after = graft or later culture) is the unweighted mean of the
# per-sample shares, as in Figure 4. The three 3-month grafts of Balboa 2022 are one sample, as in Figure 4 (cells keyed
# by their accessions joined with "+"). The pooled share over all cells of a side and the mean counts per cell of that
# side are kept beside it. Each comparison is drawn as an arrow from the before mean to the after mean.
#
# Inputs: cells    per-cell corrected counts of the panel genes, with the group, raw library size and sample key of
#                  each cell
#         samples  per-sample table of the eleven comparisons; only its design columns are used (row, kind, side, arm,
#                  sample): which samples form each side of each comparison
# Outputs: values=<arrows drawn in panel S8B>  samples_out=<per-sample shares the arrows average>
#
#   Rscript neighbors_after_grafting.R cells=... samples=... values=... samples_out=...
args <- commandArgs(trailingOnly = TRUE)
A <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
rtsv <- function(p) read.delim(if (grepl("\\.gz$", p)) gzfile(p) else p, stringsAsFactors = FALSE, check.names = FALSE)

MIN_CELLS <- 30L
ROWS_G <- c("A-HUES8", "A-WS4", "B-0-M1", "B-0-M3", "B-3-M6-CTRL", "B-3-M6-STZ", "H-10w", "P-TXP")   # graft rows of Figure 4, in its order
ROWS_C <- c("B-w0-w6", "P-w2-m6", "P-w2-m12")                                             # culture-only rows of Figure 4
ROWS_B <- c(ROWS_G, ROWS_C)
GENES_B <- c("HTR1F", "SLC6A4", "MAOA", "MAOB"); GRP_B <- c(SC_BETA = "SC-beta", SC_ALPHA = "SC-alpha")

CELLS <- rtsv(A[["cells"]]); SAMP <- rtsv(A[["samples"]])
stopifnot(setequal(unique(SAMP$row), ROWS_B))
caps <- unique(SAMP[, c("row", "kind", "side", "arm", "sample")])
stopifnot(all(caps$sample %in% CELLS$sample))

# one share per sample and group
SB <- do.call(rbind, lapply(seq_len(nrow(caps)), function(i) do.call(rbind, lapply(names(GRP_B), function(g) {
  e <- CELLS[CELLS$sample == caps$sample[i] & CELLS$group == g, ]
  do.call(rbind, lapply(GENES_B, function(ge) data.frame(row = caps$row[i], kind = caps$kind[i], side = caps$side[i], arm = caps$arm[i], sample = caps$sample[i],
                                                         group = g, gene = ge, cells = nrow(e), detected = sum(e[[paste0(ge, "_soupx")]] >= .5),
                                                         library_sum = sum(as.numeric(e$library))))) }))))
SB$share <- SB$detected / SB$cells
stopifnot(all(SB$cells >= MIN_CELLS))

# each side: unweighted mean over its samples (drawn), pooled share and mean counts per cell (kept beside it)
B <- do.call(rbind, lapply(split(SB, list(SB$row, SB$side, SB$group, SB$gene), drop = TRUE), function(e)
  data.frame(row = e$row[1], kind = e$kind[1], side = e$side[1], arm = e$arm[1], group = e$group[1], gene = e$gene[1], samples = nrow(e), cells = sum(e$cells),
             share = mean(e$share), share_pooled = sum(e$detected) / sum(e$cells), mean_library = sum(e$library_sum) / sum(e$cells))))
BW <- merge(B[B$side == "before", ], B[B$side == "after", ], by = c("row", "kind", "group", "gene"), suffixes = c("_before", "_after"))
stopifnot(nrow(BW) == 8 * length(ROWS_B))

write.table(BW[order(match(BW$row, ROWS_B), BW$group, BW$gene),
               c("row", "kind", "group", "gene", "samples_before", "cells_before", "share_before", "share_pooled_before", "mean_library_before",
                 "samples_after", "cells_after", "share_after", "share_pooled_after", "mean_library_after")],
            A[["values"]], sep = "\t", quote = FALSE, row.names = FALSE)
write.table(SB[order(match(SB$row, ROWS_B), SB$side != "before", SB$sample, SB$group, SB$gene),
               c("row", "kind", "side", "sample", "group", "gene", "cells", "detected", "share")],
            A[["samples_out"]], sep = "\t", quote = FALSE, row.names = FALSE)
