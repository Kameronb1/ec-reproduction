# Per-donor raw-count sums of four adult human brain populations (Siletti 2023, single nuclei), the deposited inputs
# figure3/siletti2023_brain_sums.tsv.gz and figure3/siletti2023_brain_groups.tsv behind the brain rows of Figure 3A.
#
#   Rscript make_brain_sums.R splatter=<c4a41c58-06df-47a6-96cf-24c930d7de47.h5ad> pag_dr=<5b5716d6-8900-478c-824d-3cc7bf2c99ce.h5ad> \
#           sums=<siletti2023_brain_sums.tsv.gz> units=<siletti2023_brain_groups.tsv> [check=<siletti2023_neurons_sums.tsv.gz>]
#
# Inputs: two CELLxGENE h5ad files of the Siletti 2023 adult human brain atlas
#   splatter  dataset c4a41c58-06df-47a6-96cf-24c930d7de47 (Supercluster Splatter): clusters 397 (serotonin neurons),
#             395 (dopamine neurons) and 393 (thalamic GABA neurons), by /obs/cluster_id
#   pag_dr    dataset 5b5716d6-8900-478c-824d-3cc7bf2c99ce (dissection PAG-DR): supercluster "Oligodendrocyte", by
#             /obs/supercluster_term
# One profile per donor (/obs/donor_id) and population. Raw counts (/X, CSR) are summed over the nuclei of the profile;
# feature names (/var/feature_name) that occur more than once are summed per symbol; lib = the summed counts of the profile
# over all features. Profiles with fewer than 30 nuclei are not kept. Only the chosen nuclei are read, in runs of
# consecutive rows, so memory stays small; one core.
# check (optional): the deposited serotonin and dopamine sums of Figure 2B; the matching columns must be equal.
# Outputs: sums (gene x profile, gzip), units (profile, population, tag, cluster, donor, nuclei, study, nuclei flag,
#          library size, source file)
a <- commandArgs(TRUE); A <- setNames(sub("^[^=]*=", "", a), sub("=.*", "", a))
suppressPackageStartupMessages({ library(rhdf5); library(data.table); library(digest) })

SHA <- c(splatter = "37d97ae58bb007a8baabe5e57be7c4e0917679f90f21fcc257e0aad35ca02fc0",
         pag_dr = "4460667030694cd4f42fa89d686c44c1e248b829c26a5350ee95f08f5dcfd00e")
FILES <- list(
  list(key = "splatter", by = "/obs/cluster_id",
       spec = data.table(sel = c("397", "395", "393"), tag = c("SER", "DA", "GABA_THAL"),
                         pop = c("Brain serotonin neurons", "Brain dopamine neurons", "Brain GABA neurons, thalamus"))),
  list(key = "pag_dr", by = "/obs/supercluster_term",
       spec = data.table(sel = "Oligodendrocyte", tag = "OLIGO", pop = "Brain oligodendrocytes")))
MINN <- 30L

one <- function(F) {
  H5 <- A[[F$key]]
  got <- digest(H5, algo = "sha256", file = TRUE)
  if (!identical(got, SHA[[F$key]])) stop("sha256 mismatch for ", F$key, ": ", got)
  catv <- function(g) { c <- h5read(H5, paste0(g, "/categories")); c[as.integer(h5read(H5, paste0(g, "/codes"))) + 1L] }
  key <- as.character(catv(F$by)); donor <- as.character(catv("/obs/donor_id")); genes_h5 <- catv("/var/feature_name")
  ip <- as.numeric(h5read(H5, "/X/indptr")); stopifnot(length(ip) == length(key) + 1L)
  cells <- data.table(i = which(key %in% F$spec$sel)); cells[, `:=`(sel = key[i], donor = donor[i])]
  cells <- merge(cells, F$spec, by = "sel"); cells[, n := .N, by = .(tag, donor)]
  cells <- cells[n >= MINN]; cells[, unit := paste("Siletti2023", donor, tag, sep = "|")]
  setorder(cells, i); units <- unique(cells$unit)
  SB <- matrix(0, length(genes_h5), length(units), dimnames = list(NULL, units))
  for (u in units) { ii <- cells[unit == u]$i; run <- cumsum(c(1, diff(ii) != 1)); acc <- numeric(length(genes_h5))
    for (r in unique(run)) { k <- ii[run == r]; a0 <- ip[k[1]]; b0 <- ip[k[length(k)] + 1]; if (b0 <= a0) next
      idx <- list((a0 + 1):b0); x <- as.numeric(h5read(H5, "/X/data", index = idx)); j <- h5read(H5, "/X/indices", index = idx) + 1L
      stopifnot(all(x == round(x)))                                   # raw counts
      s <- rowsum(x, j); acc[as.integer(rownames(s))] <- acc[as.integer(rownames(s))] + s[, 1] }
    SB[, u] <- acc; cat(u, "nuclei", length(ii), "counts", sum(acc), "\n") }
  H5close()
  SB <- rowsum(SB, genes_h5)
  g <- unique(cells[, .(group = unit, pop, tag, sel, unit = donor, n_cells = n)])[match(units, group)]
  g[, `:=`(study = "Siletti 2023", nuclei = TRUE, lib = colSums(SB)[group], source_file = basename(H5))]
  list(SB = SB, g = g)
}
R <- lapply(FILES, one)
genes <- sort(unique(unlist(lapply(R, function(r) rownames(r$SB)))))
stopifnot(all(vapply(R, function(r) identical(rownames(r$SB), genes), TRUE)))     # both files carry the same symbols
SB <- do.call(cbind, lapply(R, function(r) r$SB)); G <- rbindlist(lapply(R, function(r) r$g))
stopifnot(identical(colnames(SB), G$group), all(SB == round(SB)))
if ("check" %in% names(A)) {
  dep <- as.data.table(read.delim(gzfile(A[["check"]]), check.names = FALSE, stringsAsFactors = FALSE))
  cols <- G[tag %in% c("SER", "DA")]$group
  stopifnot(setequal(cols, names(dep)[-1]), identical(dep$gene, genes), all(as.matrix(dep[, cols, with = FALSE]) == SB[, cols]))
  cat("serotonin and dopamine sums equal the check table:", length(cols), "profiles x", nrow(dep), "genes\n")
}
con <- gzfile(A[["sums"]], "wb")
write.table(data.table(gene = genes, SB), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
fwrite(G, A[["units"]], sep = "\t")
print(G)
