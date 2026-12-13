# Figure 3A, brain rows: four adult human brain populations (Siletti 2023, single nuclei; serotonin neurons, dopamine
# neurons, thalamic GABA neurons and oligodendrocytes), one profile per donor and population.
#
# Level of a gene in a profile = log2(1 + CPM) of the summed raw counts of the profile, CPM over the full library of the profile
# (the lib column of the profile table), as in levels.R. Per profile and gene group: the median level over the genes of the group.
#
# Inputs:  groups (gene groups), sums (per-donor raw-count sums, gene x profile), units (profile table)
# Outputs: medians (one row per profile and gene group)
a <- commandArgs(TRUE); A <- setNames(sub("^[^=]*=", "", a), sub("=.*", "", a))
suppressPackageStartupMessages(library(data.table))

GG <- as.data.table(read.delim(gzfile(A[["groups"]]), check.names = FALSE, stringsAsFactors = FALSE))
GRPS <- c(G1 = "G1_EC_GENES_SC_SIC_LACK", G2 = "G2_EC_GENES_SC_SIC_HAVE", G3 = "G3_SC_SIC_OWN_PROGRAM")
GG[, g := names(GRPS)[match(group, GRPS)]]
stopifnot(!anyNA(GG$g), identical(as.vector(table(GG$g)[names(GRPS)]), c(28L, 34L, 84L)), !anyDuplicated(GG$gene))

U <- fread(A[["units"]], colClasses = list(character = c("unit", "sel")))
S <- as.data.table(read.delim(gzfile(A[["sums"]]), check.names = FALSE, stringsAsFactors = FALSE))
stopifnot(identical(names(S)[-1], U$group), !anyDuplicated(S$gene), all(U$n_cells >= 30L))
miss <- setdiff(GG$gene, S$gene); if (length(miss)) stop("group genes missing from the brain sums: ", paste(miss, collapse = ", "))
if (any(abs(colSums(as.matrix(S[, -1])) - U$lib) > 0)) stop("lib is not the column sum")

med <- rbindlist(lapply(seq_len(nrow(U)), function(i) {
  lv <- log2(1 + S[[U$group[i]]][match(GG$gene, S$gene)] / U$lib[i] * 1e6)
  data.table(g = GG$g, level = lv)[, .(sample_id = paste("Siletti2023", U$unit[i], U$pop[i], sep = "|"), pop = U$pop[i],
    study = "Siletti2023", unit = U$unit[i], n_cells = U$n_cells[i], nuclei = TRUE, used_to_define = FALSE, genes = .N,
    median_level = median(level)), by = g] }))
setcolorder(med, c("sample_id", "pop", "study", "unit", "n_cells", "nuclei", "used_to_define", "g", "genes", "median_level"))
fwrite(med, A[["medians"]], sep = "\t")
