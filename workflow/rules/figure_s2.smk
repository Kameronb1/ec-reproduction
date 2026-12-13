# Supplementary Figure S2: tables behind panels S2A and S2B. Scripts are in workflow/scripts/figure_s2/.
# The gene groups are a result of Figure 2; the panels use the color scale of Figure 3B (Figure 3 table g1_pooled_levels.tsv).

FS2_OK = str(RESULTS / "figure_s2_inputs_verified.txt")
FS2_S = script("figure_s2", "").rstrip("/\\")
FS2_PB = "shared/ec_identity_pseudobulk/"


rule figure_s2_pooled_levels:
    input:
        ok=FS2_OK,
        groups=result("figure2", "gene_groups.tsv.gz"),
        gut_sums=data(FS2_PB + "gut_primary_sums.tsv.gz"),
        gut_groups=data(FS2_PB + "gut_primary_groups.tsv"),
        hio_sums=data(FS2_PB + "hio_mccauley_endocrine1_sums.tsv.gz"),
        hio_groups=data(FS2_PB + "hio_mccauley_endocrine1_groups.tsv"),
        sc_sums=data(FS2_PB + "sc_sums.tsv.gz"),
        sc_groups=data(FS2_PB + "sc_groups.tsv"),
        gut_roster=data("shared/gut_reference_roster/gut_reference_roster.json"),
    output:
        levels=result("figure_s2", "g2_g3_pooled_levels.tsv"),
        counts=result("figure_s2", "column_counts.tsv"),
        order=result("figure_s2", "gene_order.tsv"),
    shell:
        '"{RSCRIPT}" "{FS2_S}/pooled_levels.R" groups="{input.groups}" gut_sums="{input.gut_sums}" '
        'gut_groups="{input.gut_groups}" hio_sums="{input.hio_sums}" hio_groups="{input.hio_groups}" sc_sums="{input.sc_sums}" '
        'sc_groups="{input.sc_groups}" gut_roster="{input.gut_roster}" levels="{output.levels}" counts="{output.counts}" '
        'order="{output.order}"'
