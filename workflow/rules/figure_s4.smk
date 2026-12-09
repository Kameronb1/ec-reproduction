# Supplementary Figure S4: tables behind panel A (human fetal pancreas) and panel B (adult human brain). Scripts are in
# workflow/scripts/figure_s4/. The gene groups are a result of Figure 2; the S4B reference lines and its guard read the
# Figure 3A tables.

FS4_OK = str(RESULTS / "figure_s4_inputs_verified.txt")
FS4_S = script("figure_s4", "").rstrip("/\\")


rule figure_s4_scores:
    input:
        ok=FS4_OK,
        groups=result("figure2", "gene_groups.tsv.gz"),
        ol_counts=data("figure_s6/olaniru2023_pseudobulk_counts.tsv.gz"),
        ol_profiles=data("figure_s6/olaniru2023_profiles.tsv"),
        yu_counts=data("figure_s6/yu2021b_pseudobulk_counts.tsv.gz"),
        yu_profiles=data("figure_s6/yu2021b_profiles.tsv"),
    output:
        points=result("figure_s4", "points.tsv"),
        rows=result("figure_s4", "rows.tsv"),
    shell:
        '"{RSCRIPT}" "{FS4_S}/fetal_pancreas_scores.R" groups="{input.groups}" '
        'ol_counts="{input.ol_counts}" ol_profiles="{input.ol_profiles}" yu_counts="{input.yu_counts}" '
        'yu_profiles="{input.yu_profiles}" points="{output.points}" rows="{output.rows}"'


rule figure_s4_brain_levels:
    input:
        ok=FS4_OK,
        groups=result("figure2", "gene_groups.tsv.gz"),
        sums=data("figure_s4/siletti2023_brain_unit_sums.tsv.gz"),
        units=data("figure_s4/siletti2023_brain_units.tsv"),
        annotation=data("figure_s4/siletti2023_cluster_annotation.xlsx"),
        fig3_brain=result("figure3", "brain_group_medians.tsv"),
        fig3_medians=result("figure3", "group_medians.tsv"),
    output:
        by_donor=result("figure_s4", "brain_populations_by_donor.tsv"),
        summary=result("figure_s4", "brain_populations_summary.tsv"),
        reference=result("figure_s4", "brain_reference_medians.tsv"),
    shell:
        '"{RSCRIPT}" "{FS4_S}/brain_levels.R" groups="{input.groups}" sums="{input.sums}" units="{input.units}" '
        'annotation="{input.annotation}" fig3_brain="{input.fig3_brain}" fig3_medians="{input.fig3_medians}" '
        'by_donor="{output.by_donor}" summary="{output.summary}" reference="{output.reference}"'
