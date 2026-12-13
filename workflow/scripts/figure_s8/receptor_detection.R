# Supplementary Figure S8A: every serotonin receptor gene (HTR1A to HTR7, 17 genes) and SLC6A4 (SERT) in SC-islet and
# adult islet beta, alpha and delta cells, per study.
#
# For each study and cell group, the share of cells with each gene detected after ambient-RNA correction (SoupX), as in
# Figure 1D and Supplementary Figure S8B: detection is >= 0.5 corrected count (unrounded), with the same SoupX run and
# settings as the TPH1, DDC and SLC18A1 counts of Figure 1D. Cells are those of Figure 1D: the six main SC-islet studies
# (SC-beta, SC-alpha, SC-delta from published labels) and two adult islet studies (Fasolino 2022 without donor HPAP034,
# aged 13; Bandesh 2026 with its proliferating alpha cells counted as alpha). A cell without corrected counts is left
# out; these are the cells of the one adult islet capture SoupX could not correct (Fasolino 2022 GSM4453624). Shares
# before correction ("_uncorrected") use the raw counts of the same correction run. Groups under 30 cells are not drawn
# (as in Figure 1D).
#
# Inputs: cells  display cells of Figure 1D (study, context, published label, class)
#         sc     SoupX raw and corrected counts of the panel genes, SC-islet cells
#         adult  SoupX raw and corrected counts of the panel genes, adult islet endocrine cells
# Outputs: out=<table drawn in panel S8A>
#          headers=<studies and cells per cell type and source, printed in the S8A column headers>
#
#   Rscript receptor_detection.R cells=... sc=... adult=... out=... headers=...
args <- commandArgs(trailingOnly = TRUE)
A <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
stopifnot(all(c("cells", "sc", "adult", "out", "headers") %in% names(A)))
rtsv <- function(p) read.delim(if (grepl("\\.gz$", p)) gzfile(p) else p, stringsAsFactors = FALSE, check.names = FALSE)

RECEPTORS <- c("HTR1A", "HTR1B", "HTR1D", "HTR1E", "HTR1F", "HTR2A", "HTR2B", "HTR2C", "HTR3A", "HTR3B", "HTR3C", "HTR3D",
               "HTR3E", "HTR4", "HTR5A", "HTR6", "HTR7")
GENES <- c(RECEPTORS, "SLC6A4")
STUDY <- c(GSE151117 = "Augsornworawat 2020", GSE167880 = "Balboa 2022", GSE185036 = "Du 2022", GSE202497 = "Zhu 2023",
           GSE226346 = "Siehler 2024", GSE199636 = "Augsornworawat 2023", GSE148073 = "Fasolino 2022", GSE221156 = "Bandesh 2026")
NUCLEI <- "GSE199636"                                            # single-nucleus study
MIN_CELLS <- 30L                                                 # as Figure 1D
MIN_COUNT <- 0.5                                                 # as Figure 1D and S8B
UNCORRECTED_CAPTURE <- "GSE148073|GSM4453624|"                   # adult islet capture SoupX could not correct
GRP <- c(`SC-beta` = "SC-beta", `SC-alpha` = "SC-alpha", `SC-delta` = "SC-delta",
         Beta = "Adult beta", Alpha = "Adult alpha", Delta = "Adult delta")

cl <- rtsv(A[["cells"]])
cl <- cl[cl$context %in% c("SC-islet", "Adult islet") & cl$class %in% names(GRP), ]
cl$grp <- unname(GRP[cl$class])
cl$study_id <- names(STUDY)[match(cl$study, STUDY)]
stopifnot(!anyNA(cl$study_id), !any(grepl("HPAP034", cl$sample)))

cols <- c(paste0(GENES, "_raw"), paste0(GENES, "_soupx"))
sx <- rtsv(A[["sc"]]); ad <- rtsv(A[["adult"]])
CORR <- rbind(sx[, c("cell", cols)], ad[, c("cell", cols)])
stopifnot(!anyDuplicated(CORR$cell))
m <- match(cl$cell_id, CORR$cell)
stopifnot(all(!is.na(m[cl$context == "SC-islet"])),
          all(startsWith(cl$cell_id[cl$context == "Adult islet" & is.na(m)], UNCORRECTED_CAPTURE)))
cl <- cl[!is.na(m), ]; m <- m[!is.na(m)]

ALL <- do.call(rbind, lapply(split(seq_len(nrow(cl)), list(cl$study_id, cl$grp), drop = TRUE), function(i) {
  st <- cl$study_id[i[1]]; g <- cl$grp[i[1]]
  do.call(rbind, lapply(GENES, function(ge) {
    det <- sum(CORR[[paste0(ge, "_soupx")]][m[i]] >= MIN_COUNT); raw <- sum(CORR[[paste0(ge, "_raw")]][m[i]] >= MIN_COUNT)
    data.frame(study = st, study_name = STUDY[[st]], grp = g, source = if (grepl("^Adult", g)) "adult islet" else "SC-islet",
               gene = ge, cells = length(i), cells_detected = det, share = det / length(i), nucleus = st == NUCLEI,
               cells_detected_uncorrected = raw, share_uncorrected = raw / length(i)) }))
}))
stopifnot(all(ALL$cells_detected <= ALL$cells_detected_uncorrected))
D <- ALL[ALL$cells >= MIN_CELLS, ]                               # only Augsornworawat 2020 SC-delta (15 cells) falls out
stopifnot(nrow(unique(D[, c("study", "grp")])) == 23)

write.table(D[order(D$gene, D$grp, D$study), c("study", "study_name", "grp", "source", "gene", "cells", "cells_detected", "share",
                                               "nucleus", "cells_detected_uncorrected", "share_uncorrected")],
            A[["out"]], sep = "\t", quote = FALSE, row.names = FALSE)

# column header counts: number of studies and their cells, per cell type and source (the groups drawn)
U <- unique(D[, c("study", "grp", "source", "cells")])
U$cell <- sub("^(SC-|Adult )", "", U$grp)
HC <- do.call(rbind, lapply(c("beta", "alpha", "delta"), function(ct) do.call(rbind, lapply(c("SC-islet", "adult islet"), function(src) {
  u <- U[U$cell == ct & U$source == src, ]
  data.frame(cell = ct, source = src, studies = nrow(u), cells = sum(u$cells)) }))))
write.table(HC, A[["headers"]], sep = "\t", quote = FALSE, row.names = FALSE)
