# Supplementary Figure S8: serotonin receptor genes and SLC6A4 (SERT) in SC-islet and adult islet beta, alpha and delta
# cells (S8A), and HTR1F, SLC6A4, MAOA and MAOB in SC-beta and SC-alpha before and after the eight graft and three
# extended-culture comparisons of Figure 4 (S8B).

FIGS8_OK = str(RESULTS / "figure_s8_inputs_verified.txt")


rule figure_s8_receptor_detection:
    """Figure S8A: share of cells with each receptor gene and SLC6A4 detected after ambient-RNA correction, per study
    and cell group, and the studies and cells counted in the column headers."""
    input:
        ok=FIGS8_OK,
        cells=data("figure1/endocrine_display_cells.tsv.gz"),
        sc=data("supp_serotonin/sc_islet_soupx_receptor_genes.tsv.gz"),
        adult=data("supp_serotonin/adult_islet_soupx_receptor_genes.tsv.gz"),
    output:
        out=result("figure_s8", "panel_a_values.tsv"),
        headers=result("figure_s8", "panel_a_header_counts.tsv"),
    params:
        script=script("figure_s8", "receptor_detection.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" cells="{input.cells}" sc="{input.sc}" adult="{input.adult}" '
        'out="{output.out}" headers="{output.headers}"'


rule figure_s8_neighbors_after_grafting:
    """Figure S8B: per-sample shares of SC-beta and SC-alpha with HTR1F, SLC6A4, MAOA and MAOB detected, and the mean of
    each side of every comparison."""
    input:
        ok=FIGS8_OK,
        cells=data("supp_serotonin/graft_culture_cells_soupx_panel.tsv.gz"),
        samples=data("supp_serotonin/graft_culture_samples.tsv.gz"),
    output:
        values=result("figure_s8", "panel_b_values.tsv"),
        samples_out=result("figure_s8", "panel_b_samples.tsv"),
    params:
        script=script("figure_s8", "neighbors_after_grafting.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" cells="{input.cells}" samples="{input.samples}" '
        'values="{output.values}" samples_out="{output.samples_out}"'
