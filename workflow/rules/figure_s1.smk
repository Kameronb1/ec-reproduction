# Supplementary Figure S1: the label-free four-marker EC classifier. Its fit on the 1,164 fitting cells (the seven
# pediatric Crohn's disease donors of Elmentaite 2020 left out; S1A), the cells it classifies as EC within the published
# labels of the four test studies (S1B), the marker-free map and clusters of the fitting cells (S1C-D), and SC-SICs and
# other SC endocrine cells classified as EC (S1E).
# Three results are read by other figures: fitted_constants.json (the constants of the classifier),
# sc_islet_scores_by_cell.tsv.gz and sc_islet_cutoff.tsv (the four-marker score of every SC-islet cell, and the cutoff).
# Rules marked resources heavy_r=1 hold the fitting-cell matrix or the full count matrix of a test study in memory; with
# --resources heavy_r=1 they run one at a time.

FS1_OK = str(RESULTS / "figure_s1_inputs_verified.txt")
FS1_MATRIX = dict(
    matrix=data("shared/fitting_matrix/fitting_matrix.f64le"),
    features=data("shared/fitting_matrix/features.tsv"),
    cells=data("shared/fitting_matrix/cells.tsv"),
    meta=data("shared/fitting_matrix/cell_metadata.tsv.gz"),
    roster=data("shared/gut_reference_roster/gut_reference_roster.json"),
)
FS1_MATRIX_ARGS = ('matrix="{input.matrix}" features="{input.features}" cells="{input.cells}" meta="{input.meta}" '
                    'roster="{input.roster}" ')
FS1_H5AD = [data(f"figure_s1/test_studies/{s}.h5ad") for s in ("gut_cell_atlas", "hickey", "egozi")]
FS1_HIO_CELLS = data("shared/gse214852_hio/cells.tsv")


def fs1(name):
    return result("figure_s1", name)


rule figure_s1_marker_fit:
    input:
        ok=FS1_OK,
        **FS1_MATRIX,
    output:
        fit=fs1("fitted_constants.json"),
        cells_out=fs1("fitting_cell_classes.tsv.gz"),
        counts=fs1("fitting_class_counts.tsv"),
        hio=fs1("intermediate/hpsc_cell_classes.tsv.gz"),
    resources:
        heavy_r=1,
    params:
        script=script("figure_s1", "marker_fit.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" ' + FS1_MATRIX_ARGS +
        'fit_out="{output.fit}" cells_out="{output.cells_out}" counts_out="{output.counts}" hio_cells_out="{output.hio}"'


rule figure_s1_four_marker_fit:
    input:
        ok=FS1_OK,
        constants=fs1("fitted_constants.json"),
        **FS1_MATRIX,
    output:
        hist=fs1("A_histogram.tsv"),
        curves=fs1("A_mixture_curves.tsv"),
        hio=fs1("intermediate/hio_four_marker_calls.tsv"),
    resources:
        heavy_r=1,
    params:
        script=script("figure_s1", "four_marker_fit.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" ' + FS1_MATRIX_ARGS +
        'constants="{input.constants}" hist="{output.hist}" curves="{output.curves}" hio="{output.hio}"'



rule figure_s1_umap:
    input:
        ok=FS1_OK,
        classes=fs1("fitting_cell_classes.tsv.gz"),
        **FS1_MATRIX,
    output:
        coords=fs1("umap_coordinates.tsv.gz"),
        embeddings=fs1("harmony_embeddings.tsv.gz"),
    resources:
        heavy_r=1,
    params:
        script=script("figure_s1", "umap.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" ' + FS1_MATRIX_ARGS +
        'classes="{input.classes}" coords="{output.coords}" embeddings="{output.embeddings}"'


rule figure_s1_clusters:
    input:
        ok=FS1_OK,
        classes=fs1("fitting_cell_classes.tsv.gz"),
        embeddings=fs1("harmony_embeddings.tsv.gz"),
        **FS1_MATRIX,
    output:
        summary=fs1("cluster_summary.tsv"),
        assign=fs1("cell_clusters.tsv.gz"),
    resources:
        heavy_r=1,
    params:
        script=script("figure_s1", "clusters.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" ' + FS1_MATRIX_ARGS +
        'classes="{input.classes}" embeddings="{input.embeddings}" summary="{output.summary}" assign="{output.assign}"'


rule figure_s1_heldout_marker_calls:
    input:
        ok=FS1_OK,
        fit=fs1("fitted_constants.json"),
        h5ad=FS1_H5AD,
    output:
        labels=fs1("C_primary_labels.tsv"),
        cells=fs1("intermediate/heldout_cells.tsv"),
    resources:
        heavy_r=1,
    params:
        script=script("figure_s1", "heldout_marker_calls.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" fit="{input.fit}" h5ad_gut_cell_atlas="{input.h5ad[0]}" '
        'h5ad_hickey="{input.h5ad[1]}" h5ad_egozi="{input.h5ad[2]}" labels="{output.labels}" cells="{output.cells}"'


rule figure_s1_hio_calls_by_label:
    input:
        ok=FS1_OK,
        cells=FS1_HIO_CELLS,
        hio=fs1("intermediate/hio_four_marker_calls.tsv"),
    output:
        fs1("hio_BC_classifier_calls_by_label.tsv"),
    params:
        script=script("figure_s1", "hio_calls_by_label.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" cells="{input.cells}" hio="{input.hio}" bc="{output}"'


rule figure_s1_marker_detection:
    input:
        ok=FS1_OK,
        cells=fs1("intermediate/heldout_cells.tsv"),
        h5ad=FS1_H5AD,
        counts=data("shared/gse214852_hio/counts.mtx"),
        genes=data("shared/gse214852_hio/genes.txt"),
        hio_cells=FS1_HIO_CELLS,
        hio=fs1("intermediate/hio_four_marker_calls.tsv"),
        labels=fs1("C_primary_labels.tsv"),
        bc=fs1("hio_BC_classifier_calls_by_label.tsv"),
    output:
        fs1("C_marker_detection.tsv"),
    params:
        script=script("figure_s1", "c_marker_detection.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" cells="{input.cells}" h5ad_gut_cell_atlas="{input.h5ad[0]}" '
        'h5ad_hickey="{input.h5ad[1]}" h5ad_egozi="{input.h5ad[2]}" counts="{input.counts}" genes="{input.genes}" '
        'hio_cells="{input.hio_cells}" hio="{input.hio}" labels="{input.labels}" bc="{input.bc}" out="{output}"'






rule figure_s1_sc_islet_scores:
    input:
        ok=FS1_OK,
        constants=fs1("fitted_constants.json"),
        metadata=data("shared/sc_endocrine_counts/metadata.tsv"),
        graphs=data("figure_s1/sc_islets/sc_graphs.rds"),
        counts=data("figure_s1/sc_islets/sc_panel_gene_counts.tsv.gz"),
        cells=data("figure3/f3_03_scores_mature_endocrine.tsv.gz"),
    output:
        scores=fs1("sc_islet_scores_by_cell.tsv.gz"),
        cutoff=fs1("sc_islet_cutoff.tsv"),
        classified=fs1("classified_by_study.tsv"),
    params:
        script=script("figure_s1", "score_sc_islet.R"),
    shell:
        '"{RSCRIPT}" "{params.script}" constants="{input.constants}" metadata="{input.metadata}" graphs="{input.graphs}" '
        'counts="{input.counts}" cells="{input.cells}" scores="{output.scores}" cutoff="{output.cutoff}" '
        'classified="{output.classified}"'
