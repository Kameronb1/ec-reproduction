# Figure S4B: G1, G2 and G3 levels in adult human brain populations (Siletti 2023, single nuclei), one value per donor
# and population, and the SC-SIC and SC-beta reference medians of Figure 3A.
#
# Populations. Neurons: the atlas clusters of the Splatter supercluster (every dissection) pooled by the transmitter named
# in the atlas "Neurotransmitter auto-annotation": a cluster naming SER, DA, HDC or CHOL goes to serotonin, dopamine,
# histamine or acetylcholine neurons (in that order); otherwise GLY to glycine neurons; otherwise GABA together with a
# VGLUT to GABA and glutamate neurons; otherwise GABA to GABA neurons; otherwise VGLUT1, 2 or 3 to glutamate neurons.
# Other cells: the atlas superclusters (other than Splatter) of the dissection of the periaqueductal grey and dorsal raphe
# (its Splatter nuclei are already in the Splatter file). A population is neuronal when the atlas "Class auto-annotation"
# of its clusters contains NEUR; Splatter cluster 352 has no class annotation and counts as neuronal (every nucleus of the
# Splatter file carries a neuron cell type).
# Unit rule (as Figure 3A). One unit per donor with at least 30 nuclei of the population, counts pooled over those nuclei;
# a population is kept with at least 2 such donor units. Level of a gene = log2(1 + CPM) of the pooled counts, CPM over
# the full library of the pooled nuclei; per unit and gene group, the median level over the genes of the group.
# Population value = median over its donor units. Guard: the serotonin, dopamine and oligodendrocyte donor values equal the
# Figure 3A brain rows.
# Reference medians: median over samples of the Figure 3A per-sample group medians for SC-SIC, SC-beta and primary
# intestinal EC.
#
# Inputs:  groups (gene groups), sums (raw-count sums of the group genes per atlas cluster or supercluster and donor),
#          units (unit table: file, atlas id, donor, nuclei, library size), annotation (atlas cluster annotation),
#          fig3_brain (Figure 3A brain rows), fig3_medians (Figure 3A per-sample group medians)
# Outputs: by_donor (one row per population, donor and gene group), summary (one row per population and gene group),
#          reference (one row per reference population and gene group)
a <- commandArgs(TRUE); A <- setNames(sub("^[^=]*=", "", a), sub("=.*", "", a))
suppressPackageStartupMessages(library(data.table))
MINN <- 30L; MIND <- 2L; TOL <- 1e-12

GG <- as.data.table(read.delim(gzfile(A[["groups"]]), check.names = FALSE, stringsAsFactors = FALSE))
GG[, g := substr(group, 1, 2)]; stopifnot(identical(as.vector(table(GG$g)), c(28L, 34L, 84L)), !anyDuplicated(GG$gene))
U <- fread(A[["units"]], colClasses = list(character = c("id", "donor")))
S <- as.data.table(read.delim(gzfile(A[["sums"]]), check.names = FALSE, stringsAsFactors = FALSE))
stopifnot(setequal(S$gene, GG$gene), !anyDuplicated(S$gene), identical(names(S)[-1], U$unit))
SM <- as.matrix(S[, -1]); rownames(SM) <- S$gene; SM <- SM[GG$gene, , drop = FALSE]
AN <- as.data.table(readxl::read_excel(A[["annotation"]]))
AN[, `:=`(cid = as.character(`Cluster ID`), nt = `Neurotransmitter auto-annotation`, cls = `Class auto-annotation`)]

# transmitter class of each Splatter cluster
SPL <- U[file == "splatter"]; stopifnot(all(SPL$id %in% AN$cid))
sc_tag <- function(nt) {
  has <- function(p) grepl(paste0("(^| )", p, "( |$)"), nt)
  fifelse(has("SER"), "serotonin", fifelse(has("DA"), "dopamine", fifelse(has("HDC"), "histamine", fifelse(has("CHOL"), "acetylcholine",
  fifelse(has("GLY"), "glycine", fifelse(has("GABA") & grepl("VGLUT", nt), "gaba_glut", fifelse(has("GABA"), "gaba",
  fifelse(grepl("VGLUT", nt), "glutamate", NA_character_))))))))
}
CL <- unique(SPL[, .(id)])[AN, on = .(id = cid), nomatch = 0L][, .(id, cls, nt)]
CL[, tclass := sc_tag(fifelse(is.na(nt), "", nt))]
if (anyNA(CL$tclass)) stop("Splatter clusters without a transmitter class: ", paste(CL[is.na(tclass)]$id, collapse = ", "))
CL[, neuronal := grepl("NEUR", fifelse(is.na(cls), "", cls))]
CL[is.na(cls), neuronal := TRUE]
# superclusters of the midbrain dissection: neuronal when every annotated atlas cluster of the supercluster is NEUR
PAG_SC <- setdiff(unique(U[file == "pag_dr"]$id), "Splatter")
SCN <- AN[Supercluster %in% PAG_SC & !is.na(cls), .(neuronal = all(grepl("NEUR", cls)), mixed = uniqueN(grepl("NEUR", cls)) > 1,
                                      cids = paste(sort(as.integer(cid)), collapse = " ")), by = .(id = Supercluster)]
stopifnot(setequal(SCN$id, PAG_SC))
TCLASS <- data.table(tclass = c("serotonin", "dopamine", "histamine", "acetylcholine", "glycine", "gaba", "glutamate", "gaba_glut"),
                     pop = c("Serotonin neurons", "Dopamine neurons", "Histamine neurons", "Acetylcholine neurons", "Glycine neurons",
                             "GABA neurons", "Glutamate neurons", "GABA and glutamate neurons"))
SCNAME <- c("Midbrain-derived inhibitory" = "Midbrain-derived inhibitory neurons", "Oligodendrocyte" = "Oligodendrocytes",
            "Oligodendrocyte precursor" = "Oligodendrocyte precursors", "Astrocyte" = "Astrocytes", "Ependymal" = "Ependymal cells",
            "Microglia" = "Microglia")

# population membership of every unit, then per population and donor: pooled nuclei, library and group medians
memb <- rbind(
  merge(SPL, CL[, .(id, tclass)], by = "id")[, .(level = "population", pop_id = paste0("splatter_class_", tclass), unit, donor, file)],
  U[file == "pag_dr" & id != "Splatter", .(level = "population", pop_id = paste0("pagdr_supercluster_", id), unit, donor, file)])
pd <- memb[U, on = "unit", nomatch = 0L][, .(nuclei = sum(nuclei), lib = sum(lib), units = list(unit)), by = .(level, pop_id, donor, file)]
pd <- pd[nuclei >= MINN]
pd[, n_donor_units := .N, by = .(level, pop_id)]
pd <- pd[n_donor_units >= MIND]
kept_sc <- sub("^pagdr_supercluster_", "", unique(pd[grepl("^pagdr_", pop_id)]$pop_id))
if (any(SCN[id %in% kept_sc]$mixed)) stop("a kept supercluster mixes neuronal and non-neuronal atlas clusters: ", paste(SCN[id %in% kept_sc & mixed]$id, collapse = ", "))
med <- rbindlist(lapply(seq_len(nrow(pd)), function(i) {
  s <- rowSums(SM[, pd$units[[i]], drop = FALSE])
  lv <- log2(1 + s / pd$lib[i] * 1e6)
  data.table(g = GG$g, level = lv)[, .(genes = .N, median_level = median(level)), by = g] }))
med[, row := rep(seq_len(nrow(pd)), each = 3L)]
BD <- cbind(pd[med$row, .(level, pop_id, donor, nuclei, lib)], med[, .(g, genes, median_level)])

lab <- function(pop_id) {
  out <- character(length(pop_id))
  k <- grepl("^splatter_class_", pop_id); out[k] <- TCLASS$pop[match(sub("^splatter_class_", "", pop_id[k]), TCLASS$tclass)]
  k <- grepl("^pagdr_supercluster_", pop_id); out[k] <- SCNAME[sub("^pagdr_supercluster_", "", pop_id[k])]
  if (anyNA(out) || any(out == "")) stop("unnamed population"); out }
ids <- function(pop_id) vapply(pop_id, function(p) {
  if (grepl("^splatter_class_", p)) return(paste("clusters", paste(sort(as.integer(CL[tclass == sub("^splatter_class_", "", p)]$id)), collapse = " ")))
  paste("supercluster", sub("^pagdr_supercluster_", "", p), "(clusters", SCN[id == sub("^pagdr_supercluster_", "", p)]$cids, ")") }, "")
neur <- function(pop_id) vapply(pop_id, function(p) {
  if (grepl("^splatter_", p)) { cs <- CL[tclass == sub("^splatter_class_", "", p)]
    if (uniqueN(cs$neuronal) != 1L) stop("mixed neuronal class in ", p); return(cs$neuronal[1]) }
  SCN[id == sub("^pagdr_supercluster_", "", p)]$neuronal }, TRUE)
src <- function(pop_id) ifelse(grepl("^splatter_", pop_id), "Splatter supercluster, all dissections", "PAG-DR dissection")
BD[, `:=`(population = lab(pop_id), neuronal = neur(pop_id), source = src(pop_id))]
setcolorder(BD, c("level", "pop_id", "population", "neuronal", "source", "donor", "nuclei", "lib", "g", "genes", "median_level"))
SU <- BD[, .(neuronal = neuronal[1], source = source[1], donors = uniqueN(donor), nuclei = sum(nuclei), smallest_unit = min(nuclei),
             median_over_donors = median(median_level), min = min(median_level), max = max(median_level)), by = .(level, pop_id, population, g)]
SU[, `:=`(atlas_ids = ids(pop_id), atlas_name = NA_character_, atlas_transmitters = NA_character_)]

# guard: the serotonin, dopamine and oligodendrocyte donor values equal the Figure 3A brain rows
F3 <- fread(A[["fig3_brain"]], colClasses = list(character = "unit"))
MAP <- c("Brain serotonin neurons" = "splatter_class_serotonin", "Brain dopamine neurons" = "splatter_class_dopamine",
         "Brain oligodendrocytes" = "pagdr_supercluster_Oligodendrocyte")
r <- merge(F3[pop %in% names(MAP), .(pop_id = MAP[pop], donor = unit, g, n_cells, f3 = median_level)],
           BD[, .(pop_id, donor, g, nuclei, v = median_level)], by = c("pop_id", "donor", "g"), all.x = TRUE)
if (nrow(r) != 24L || anyNA(r$v) || max(abs(r$v - r$f3)) > TOL || any(r$nuclei != r$n_cells) || BD[pop_id %in% MAP, .N] != nrow(r))
  stop("the serotonin, dopamine or oligodendrocyte rows differ from Figure 3A")

# reference medians (median over samples of the Figure 3A per-sample group medians)
M <- fread(A[["fig3_medians"]])
REF <- M[pop %in% c("SC-SIC", "SC-beta", "Primary intestinal EC"), .(samples = .N, median_over_samples = median(median_level)), by = .(pop, g)]
stopifnot(nrow(REF) == 9L)

fwrite(BD, A[["by_donor"]], sep = "\t")
fwrite(SU, A[["summary"]], sep = "\t")
fwrite(REF, A[["reference"]], sep = "\t")
cat(sprintf("%d populations (%d neuronal, %d non-neuronal), %d donor units\n", uniqueN(SU$pop_id), uniqueN(SU[neuronal == TRUE]$pop_id),
            uniqueN(SU[neuronal == FALSE]$pop_id), nrow(pd)))
