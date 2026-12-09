# Checks reported in the Methods (no figure panel). The marker check: the fold changes of each population against the
# intestinal EC signature, gene by gene (Spearman rho, and the share of signature genes also up 2-fold). The
# ambient-RNA and cell-removal check: the Figure 2C differences between SC-SICs and intestinal EC after ambient-RNA
# correction (SoupX) and after removing cells with reads of other cell types.
# The rule marked resources heavy_r=1 loads the intestinal cell matrix; with --resources heavy_r=1 such rules run one
# at a time.

MC_OK = str(RESULTS / "methods_checks_inputs_verified.txt")
MC_PB = "shared/ec_identity_pseudobulk/"
_MC_INPUTS = [r["file"] for r in read_tsv(REPO / "inputs" / "methods_checks.tsv")]
MC_SC_SAMPLES = [f for f in _MC_INPUTS if f.startswith("shared/sc_sic_sample_pseudobulk/")]
MC_GSE199636 = [f for f in _MC_INPUTS if f.startswith("shared/gse199636_sic_pseudobulk/")]
MC_SOUPX_CAPTURES = [f for f in _MC_INPUTS if f.startswith("figure3_supp/s3/gut_soupx_captures/")]



rule methods_checks_signature_scatter:
    input:
        ok=MC_OK,
        script=script("methods_checks", "signature_scatter.py"),
        lib=script("methods_checks", "signature_lib.py"),
        pb=[data(MC_PB + "hio_mccauley_endocrine1" + s) for s in ("_sums.tsv.gz", "_detected.tsv.gz", "_groups.tsv")],
        gut=data("shared/ec_identity/gut_source_fold_changes.tsv.gz"),
        signatures=data("shared/ec_identity/q1_gene_signatures.tsv.gz"),
    output:
        genes=result("methods_checks", "gene_signatures.tsv.gz"),
        concordance=result("methods_checks", "concordance.tsv"),
    params:
        pb=data("shared/ec_identity_pseudobulk"),
    shell:
        '"{PYTHON}" "{input.script}" lib="{input.lib}" pb="{params.pb}" gut="{input.gut}" signatures="{input.signatures}" '
        'out_genes="{output.genes}" out_concordance="{output.concordance}"'


rule methods_checks_share_two_fold:
    input:
        ok=MC_OK,
        script=script("methods_checks", "share_two_fold.py"),
        genes=result("methods_checks", "gene_signatures.tsv.gz"),
    output:
        result("methods_checks", "share_two_fold.tsv"),
    shell:
        '"{PYTHON}" "{input.script}" genes="{input.genes}" out="{output}"'


rule methods_checks_artifact_checks:
    input:
        ok=MC_OK,
        script=script("methods_checks", "artifact_checks.R"),
        analysis=data("shared/gut_reference_analysis.rds"),
        sc_files=[data(f) for f in MC_SC_SAMPLES],
        g6_files=[data(f) for f in MC_GSE199636],
        donor_fit=data("shared/sc_sic_vs_gut_donor_block/contrast_donor_block_levels.tsv.gz"),
        captures=[data(f) for f in MC_SOUPX_CAPTURES],
        sc_soupx=data("figure3_supp/s3/sic_counts_raw_and_soupx.rds"),
        gut_doublets=data("figure3_supp/s3/cells.tsv.gz"),
        sc_doublets=data("figure3_supp/s3/sc_sic_cells.tsv.gz"),
    output:
        result("methods_checks", "genes_before_after.tsv.gz"),
    params:
        sc_groups=data("shared/sc_sic_sample_pseudobulk/groups.tsv.gz"),
        sc_pb=data("shared/sc_sic_sample_pseudobulk"),
        g6_groups=data("shared/gse199636_sic_pseudobulk/groups.tsv"),
        g6_pb=data("shared/gse199636_sic_pseudobulk"),
        captures=data("figure3_supp/s3/gut_soupx_captures"),
    resources:
        heavy_r=1,
    shell:
        '"{RSCRIPT}" "{input.script}" analysis="{input.analysis}" sc_groups="{params.sc_groups}" sc_pb="{params.sc_pb}" '
        'gse199636_groups="{params.g6_groups}" gse199636_pb="{params.g6_pb}" donor_fit="{input.donor_fit}" '
        'gut_soupx="{params.captures}" sc_soupx="{input.sc_soupx}" gut_doublets="{input.gut_doublets}" '
        'sc_doublets="{input.sc_doublets}" out="{output}"'
