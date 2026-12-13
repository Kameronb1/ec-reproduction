# Figures 5B, 5C and S7A: one value per target set and per regulator in four comparisons, the counts printed on the
# panels and the Spearman correlations of Figure 5C.
#
# What it computes, from the selection and per-regulon values (regulon_selection.py) and the HIO graft EC check
# (regulon_mccauley_check.py), for the 122 target sets (one regulator in one network) of the 26 selected regulators:
#   sc            SC-SIC minus SC-beta, median over SC-islet studies (sc_signed_median)
#   intestine     EC minus other enteroendocrine, median of the intestinal study means (Elmentaite 2020 + 2021 the mean of
#                 its parts)
#   adult_other_minus_beta  adult islets, other endocrine minus beta (minus adult_mean, which is beta minus other endocrine),
#                 so beta is the subtracted cell type here as in the SC-islet comparison
#   hio_graft_ec  McCauley 2023 HIO graft EC, EC minus other enteroendocrine on the published labels
#   col           pass_ec, pass_beta: reproducible, by direction; fail: not reproducible
# and, per regulator, the median of each comparison over its target sets. Rows: the two direction groups, each sorted by
# the SC-islet regulator median, high to low. The four regulators with published perturbations (CDX2, ISL1, PAX6, PDX1, all
# activators) are flagged bold.
# Counts: regulators whose intestine or adult-islet median has the sign of the SC-islet median, with the Spearman
# correlation of those medians with the SC-islet medians (Figure 5C); and, per regulator, the reproducible target sets
# whose HIO graft EC difference has the intestinal direction (the direction of the regulator group), with their total.
# Inputs (name=path): factors, values, hio
# Outputs: sets, medians, summary, hio_counts, hio_total
#   Rscript regulator_medians.R factors=... values=... hio=... sets=... medians=... summary=... hio_counts=... hio_total=...
args <- commandArgs(trailingOnly = TRUE); a <- setNames(sub("^[^=]*=", "", args), sub("=.*", "", args))
if (.Platform$OS.type == "windows") stopifnot(nzchar(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
rd <- function(k) read.delim(a[[k]], check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
wt <- function(d, k) { con <- file(a[[k]], open = "wb"); write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n"); close(con) }
tb <- function(x) !is.na(x) & as.character(x) %in% c("TRUE", "True", "true")

FA <- rd("factors"); FA <- FA[tb(FA$selected), ]
PV <- rd("values"); PV$pass <- tb(PV$program_pass)
HI <- rd("hio")
# the selection uses SC-islets and intestine only; the adult islet and HIO values are checks
stopifnot(all(PV$pass == (tb(PV$sc_consistent) & tb(PV$gut_anchored) & tb(PV$sc_beyond_random_all))))
STUDY <- c("ELMENTAITE", "HICKEY_2023", "EGOZI_2021")
stopifnot(!anyDuplicated(HI$program), all(PV$program %in% HI$program))
S <- data.frame(factor = PV$factor, network = PV$network, program = PV$program, sc = PV$sc_signed_median,
                intestine = apply(as.matrix(PV[, paste0("gut_mean__", STUDY)]), 1, function(v) median(v[is.finite(v)])),
                adult = -PV$adult_mean,
                hio = HI$gse214852_effect[match(PV$program, HI$program)],
                col = ifelse(!PV$pass, "fail", ifelse(PV$direction == "SC-SIC higher", "pass_ec", "pass_beta")), stringsAsFactors = FALSE)
stopifnot(nrow(FA) == 26, nrow(S) == 122, sum(PV$pass) == 79, all(S$factor %in% FA$factor), !anyNA(S[, c("sc", "intestine", "adult", "hio")]))

# regulators: median over target sets; rows by direction group, then SC-islet median high to low
HALF <- c("Targets higher in SC-SICs", "Targets lower in SC-SICs")
FA$half <- factor(ifelse(FA$direction == "SC-SIC higher", HALF[1], HALF[2]), HALF)
M <- aggregate(cbind(sc, intestine, adult, hio) ~ factor, S, median); M$target_sets <- as.integer(table(S$factor)[M$factor])
M$half <- FA$half[match(M$factor, FA$factor)]
M <- M[order(M$half, -M$sc), ]; rownames(M) <- NULL
stopifnot(all((M$sc > 0) == (as.integer(M$half) == 1L)))
KO_ROWS <- c("CDX2(+)", "ISL1(+)", "PAX6(+)", "PDX1(+)")
stopifnot(all(KO_ROWS %in% M$factor))
M$bold <- M$factor %in% KO_ROWS
M$row <- seq_len(nrow(M)); M$d <- ifelse(M$half == HALF[1], 1, -1)
S <- S[order(match(S$factor, M$factor), S$network), ]; S$row <- M$row[match(S$factor, M$factor)]

# Figure 5C: same direction as the SC-islet median, and Spearman correlation with it
SAME <- c(intestine = sum(sign(M$intestine) == sign(M$sc)), adult = sum(sign(M$adult) == sign(M$sc)))
RHO <- c(intestine = cor(M$sc, M$intestine, method = "spearman"), adult = cor(M$sc, M$adult, method = "spearman"))

# HIO graft EC: reproducible target sets whose difference has the intestinal (= the group) direction
pp <- S[S$col != "fail", ]; pp$d <- M$d[match(pp$factor, M$factor)]
CN <- aggregate(cbind(n = 1, k = as.integer(sign(pp$hio) == pp$d)) ~ factor, pp, sum)
CN <- CN[match(M$factor, CN$factor), ]; stopifnot(!anyNA(CN$factor))
CN$lab <- sprintf("%d of %d", CN$k, CN$n); CN$row <- M$row

sets <- S[, c("row", "factor", "network", "program", "sc", "intestine", "adult", "hio", "col")]
names(sets)[7:8] <- c("adult_other_minus_beta", "hio_graft_ec")
wt(sets, "sets")
wt(data.frame(row = M$row, factor = M$factor, group = M$half, target_sets = M$target_sets, sc = M$sc, intestine = M$intestine,
              adult_other_minus_beta = M$adult, hio_graft_ec = M$hio, bold = M$bold), "medians")
wt(data.frame(comparison = c("intestine", "adult islets (other endocrine minus beta)"), regulators = nrow(M),
              same_direction = unname(SAME), spearman = unname(RHO)), "summary")
wt(CN[, c("row", "factor", "k", "n", "lab")], "hio_counts")
wt(data.frame(k = sum(CN$k), n = sum(CN$n), lab = sprintf("%d of %d", sum(CN$k), sum(CN$n))), "hio_total")
