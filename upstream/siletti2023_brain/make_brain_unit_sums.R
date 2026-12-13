# Per-donor raw-count sums of every atlas cluster of the Splatter supercluster and every atlas supercluster of the
# dissection of the periaqueductal grey and dorsal raphe (Siletti 2023, adult human brain, single nuclei): the deposited
# inputs figure_s4/siletti2023_brain_unit_sums.tsv.gz and figure_s4/siletti2023_brain_units.tsv behind Figure S4B.
#
#   Rscript make_brain_unit_sums.R splatter=<c4a41c58-06df-47a6-96cf-24c930d7de47.h5ad> pag_dr=<5b5716d6-8900-478c-824d-3cc7bf2c99ce.h5ad> \
#           groups=<gene_groups.tsv.gz> sums=<siletti2023_brain_unit_sums.tsv.gz> units=<siletti2023_brain_units.tsv> \
#           [check_sums=<figure3/siletti2023_brain_sums.tsv.gz> check_units=<figure3/siletti2023_brain_groups.tsv>]
#
# Inputs: two CELLxGENE h5ad files of the Siletti 2023 adult human brain atlas
#   splatter  dataset c4a41c58-06df-47a6-96cf-24c930d7de47 (Supercluster Splatter, every dissection): one unit per atlas
#             cluster (/obs/cluster_id) and donor (/obs/donor_id)
#   pag_dr    dataset 5b5716d6-8900-478c-824d-3cc7bf2c99ce (dissection PAG-DR): one unit per atlas supercluster
#             (/obs/supercluster_term) and donor
#   groups    the gene groups (Figure 2); the sums are written for the group genes only
# Every nucleus is read, in blocks of 5,000 rows, on one core (about 5 minutes and 1 GB of memory for both files). Raw
# counts (/X, CSR) are summed per unit; feature names (/var/feature_name) that occur more than once are summed per symbol;
# lib = the summed counts of the unit over all features. No nuclei filter: the 30-nuclei rule is applied by
# workflow/scripts/figure_s4/brain_levels.R, after units are pooled into populations (sums add up).
# Guards: the files match their sha256; the PAG-DR nuclei of the Splatter supercluster are all in the Splatter file (by
# /obs/observation_joinid) and no other PAG-DR nucleus is, so no nucleus is counted twice downstream.
# check_sums, check_units (optional): the Figure 3A brain sums; every Figure 3A donor unit must equal the unit of the same
# cluster (or supercluster) and donor here, over every gene, with equal nuclei and library size.
# Outputs: sums (group gene x unit, gzip), units (unit, file, level, atlas id, donor, nuclei, library size)
a <- commandArgs(TRUE); A <- setNames(sub("^[^=]*=", "", a), sub("=.*", "", a))
suppressPackageStartupMessages({ library(rhdf5); library(data.table); library(Matrix); library(digest) })

SHA <- c(splatter = "37d97ae58bb007a8baabe5e57be7c4e0917679f90f21fcc257e0aad35ca02fc0",
         pag_dr = "4460667030694cd4f42fa89d686c44c1e248b829c26a5350ee95f08f5dcfd00e")
FILES <- list(splatter = list(by = "cluster_id", level = "cluster"), pag_dr = list(by = "supercluster_term", level = "supercluster"))
GG <- as.data.table(read.delim(gzfile(A[["groups"]]), check.names = FALSE, stringsAsFactors = FALSE))
stopifnot(nrow(GG) == 146L, !anyDuplicated(GG$gene))
B <- 5000L

one <- function(nm) {
  F <- FILES[[nm]]; H5 <- A[[nm]]
  got <- digest(H5, algo = "sha256", file = TRUE)
  if (!identical(got, SHA[[nm]])) stop("sha256 mismatch for ", nm, ": ", got)
  catv <- function(g) { c <- h5read(H5, paste0(g, "/categories")); as.character(c[as.integer(h5read(H5, paste0(g, "/codes"))) + 1L]) }
  key <- catv(paste0("/obs/", F$by)); donor <- catv("/obs/donor_id"); genes_h5 <- as.character(catv("/var/feature_name"))
  joinid <- as.character(h5read(H5, "/obs/observation_joinid"))
  ip <- as.numeric(h5read(H5, "/X/indptr")); n <- length(key); stopifnot(length(ip) == n + 1L, ip[1] == 0)
  uid <- paste(key, donor, sep = "|"); units <- sort(unique(uid)); ui <- match(uid, units); ng <- length(genes_h5)
  acc <- matrix(0, ng, length(units))
  for (s in seq(1L, n, by = B)) {
    e <- min(n, s + B - 1L); a0 <- ip[s]; b0 <- ip[e + 1L]; nb <- e - s + 1L
    if (b0 > a0) {
      x <- as.numeric(h5read(H5, "/X/data", start = a0 + 1, count = b0 - a0))
      j <- as.integer(h5read(H5, "/X/indices", start = a0 + 1, count = b0 - a0)) + 1L
      if (any(x != round(x))) stop("non-integer counts in ", nm)
      cell <- rep.int(seq_len(nb), diff(ip[s:(e + 1L)]))
      M <- sparseMatrix(i = j, j = cell, x = x, dims = c(ng, nb))
      G <- sparseMatrix(i = seq_len(nb), j = ui[s:e], x = 1, dims = c(nb, length(units)))
      acc <- acc + as.matrix(M %*% G)
    }
  }
  H5close()
  colnames(acc) <- units
  SB <- rowsum(acc, genes_h5)                                     # duplicated feature names summed per symbol
  stopifnot(all(SB == round(SB)), max(SB) < 2^52)
  u <- data.table(unit = paste(nm, units, sep = "|"), file = nm, level = F$level,
                  id = sub("\\|[^|]*$", "", units), donor = sub("^.*\\|", "", units))
  u[, nuclei := as.integer(table(factor(uid, levels = units)))[match(paste(id, donor, sep = "|"), units)]]
  u[, lib := colSums(SB)[match(paste(id, donor, sep = "|"), units)]]
  colnames(SB) <- u$unit
  cat(nm, ":", n, "nuclei,", length(units), "units,", nrow(SB), "symbols\n")
  list(SB = SB, u = u, obs = data.table(joinid = joinid, pkey = key))
}
R <- lapply(names(FILES), one); names(R) <- names(FILES)
stopifnot(identical(rownames(R$splatter$SB), rownames(R$pag_dr$SB)))  # both files carry the same symbols
miss <- setdiff(GG$gene, rownames(R$splatter$SB)); if (length(miss)) stop("group genes missing: ", paste(miss, collapse = ", "))

# the PAG-DR Splatter nuclei are inside the Splatter file; no other PAG-DR nucleus is
po <- R$pag_dr$obs; inspl <- po$joinid %in% R$splatter$obs$joinid
if (!all(inspl[po$pkey == "Splatter"]) || any(inspl[po$pkey != "Splatter"])) stop("PAG-DR and Splatter nuclei overlap other than by the Splatter supercluster")

if ("check_sums" %in% names(A)) {
  F3 <- as.data.table(read.delim(gzfile(A[["check_sums"]]), check.names = FALSE, stringsAsFactors = FALSE))
  F3G <- fread(A[["check_units"]], colClasses = list(character = c("unit", "sel")))
  stopifnot(identical(F3$gene, rownames(R$splatter$SB)), identical(names(F3)[-1], F3G$group))
  for (i in seq_len(nrow(F3G))) {
    nm <- if (F3G$source_file[i] == "c4a41c58-06df-47a6-96cf-24c930d7de47.h5ad") "splatter" else "pag_dr"
    col <- paste(nm, F3G$sel[i], F3G$unit[i], sep = "|"); uu <- R[[nm]]$u[unit == col]
    if (nrow(uu) != 1L || !all(R[[nm]]$SB[, col] == F3[[F3G$group[i]]]) || uu$nuclei != F3G$n_cells[i] || uu$lib != F3G$lib[i])
      stop("unit differs from the Figure 3A brain sums: ", F3G$group[i])
  }
  cat("the", nrow(F3G), "Figure 3A donor units are equal over", nrow(F3), "genes, with equal nuclei and library size\n")
}

U <- rbind(R$splatter$u, R$pag_dr$u)
SG <- cbind(R$splatter$SB[GG$gene, , drop = FALSE], R$pag_dr$SB[GG$gene, , drop = FALSE])
stopifnot(identical(colnames(SG), U$unit))
fwrite(U, A[["units"]], sep = "\t")
con <- gzfile(A[["sums"]], "wb")
write.table(data.table(gene = GG$gene, SG), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
cat("units:", nrow(U), "(splatter", nrow(R$splatter$u), ", pag_dr", nrow(R$pag_dr$u), ")\n")
