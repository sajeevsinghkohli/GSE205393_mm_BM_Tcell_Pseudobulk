#!/usr/bin/env python3
"""Fit the approved donor-level PyDESeq2 MM-versus-Healthy model.

Retain genes with >=10 raw counts in >=2 donor profiles, fit the unpaired
negative-binomial model `~ condition` with Healthy as the reference, and apply
Benjamini-Hochberg correction. Statistical significance is BH-adjusted
p < 0.05; report separate absolute-log2-fold-change flags at >=1 and >=2.
Sex, age, batch, treatment, and other covariates are not adjusted because
verified donor-level covariates/crosswalks are unavailable. The design and
cohort limits are documented in Docs/GSE205393_ANALYSIS_PLAN.md.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

#define project specific paths for saved pseudobulk inputs 
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "Results/Tables"
COUNTS_PATH = TABLES / "pseudobulk_counts.tsv"
METADATA_PATH = TABLES / "pseudobulk_counts_metadata.tsv"
GENE_ANNOTATION_PATH = TABLES / "pseudobulk_counts_gene_annotation.tsv"
PANEL = { #specify immune related genes for targeted reporting
    "Exhaustion associated": ["PDCD1", "TIGIT", "LAG3", "HAVCR2", "TOX"],
    "Cytotoxicity": ["GZMB", "GZMK", "PRF1", "NKG7", "GNLY"],
    "Memory associated": ["IL7R", "CCR7", "TCF7", "SELL"],
    "Interferon response": ["STAT1", "IRF1", "IFNGR1", "IFNGR2", "JAK1"],
}

#stop analysis if input or model validation fails 
def check(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(message)


def main() -> None:
    #allow output directory to be specified at runtime 
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=TABLES)
    args = parser.parse_args()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    
    for path in (COUNTS_PATH, METADATA_PATH, GENE_ANNOTATION_PATH): #confirm all upstream pseudobulk files exist 
        check(path.is_file(), f"Required saved pseudobulk input missing: {path}")
    #Load raw donor counts, sample metadata, and gene annotations 
    counts = pd.read_csv(COUNTS_PATH, sep="\t", index_col="sample_id")
    metadata = pd.read_csv(METADATA_PATH, sep="\t").set_index("sample_id")
    gene_annotation = pd.read_csv(GENE_ANNOTATION_PATH, sep="\t").set_index("ensembl_gene_id")
    #Validate sample identifiers and alignment across input tables 
    check(counts.index.is_unique, "Pseudobulk sample IDs are duplicated")
    check(metadata.index.is_unique, "Metadata sample IDs are duplicated")
    #Check gene identifiers match stable ID annotation 
    check(counts.index.equals(metadata.index), "Pseudobulk rows and metadata do not match in order")
    check(counts.columns.is_unique, "Pseudobulk gene identifiers are duplicated")
    check(set(counts.columns) == set(gene_annotation.index), "Count genes and stable-ID annotation do not match")
    #Ensure each profile represents a distinct biological donor 
    check("donor_id" in metadata and "condition" in metadata, "Donor/condition metadata fields are missing")
    check(metadata["donor_id"].is_unique, "Multiple pseudobulk profiles represent the same donor")
    check(not metadata[["donor_id", "condition"]].isna().any().any(), "Missing donor or condition metadata")
    #Align count columns with annotation table 
    counts = counts.loc[:, gene_annotation.index]
    #Verify model receives finite non negative integer counts
    values = counts.to_numpy()
    check(np.isfinite(values).all(), "Pseudobulk counts include non-finite values")
    check((values >= 0).all(), "Pseudobulk counts include negative values")
    check(np.equal(values, np.floor(values)).all(), "PyDESeq2 input counts must be raw integers")
    counts = counts.astype("int64")
    #confirm approved cohort of 9 MM and 3 healthy donors 
    group_sizes = metadata.groupby("condition", observed=True)["donor_id"].nunique().to_dict()
    check(group_sizes == {"Healthy": 3, "MM": 9}, f"Expected 9 MM and 3 healthy independent donors; observed {group_sizes}")
    check(metadata.groupby("donor_id")["condition"].nunique().max() == 1, "Donor appears under more than one condition")
    check(metadata["source_condition"].value_counts().to_dict() == {"MM": 9, "HD": 3}, "Source condition crosswalk changed")
    n_genes_before = counts.shape[1] #retain genes with at least 10 counts in at least 2 donors 
    expressed_in_profiles = (counts >= 10).sum(axis=0)
    keep = expressed_in_profiles >= 2
    tested_counts = counts.loc[:, keep]
    check(tested_counts.shape[1] > 0, "Low-expression filter removed every gene")
    check(bool(((tested_counts >= 10).sum(axis=0) >= 2).all()), "Low-expression filter failed its definition")

    # Explicit categorical ordering sets Healthy as the treatment baseline for
    # the approved formula `~ condition`; the design matrix is checked below.
    metadata["condition"] = pd.Categorical(metadata["condition"], categories=["Healthy", "MM"], ordered=True)
    dds = DeseqDataSet(
        counts=tested_counts,
        metadata=metadata,
        design="~ condition",
        size_factors_fit_type="ratio",
        fit_type="parametric",
        n_cpus=1,
        quiet=False,
        low_memory=True,
    )
    #Verify the model coefficient represents MM relative to healthy 
    design_matrix = dds.obsm["design_matrix"]
    design_columns = list(design_matrix.columns)
    check(design_columns == ["Intercept", "condition[T.MM]"], f"Unexpected design matrix/reference coding: {design_columns}")
    check(np.allclose(design_matrix["condition[T.MM]"].to_numpy(), (metadata["condition"] == "MM").astype(float)),
          "Model coefficient does not code MM relative to Healthy")
    #Fit size factors, dispersion and model coefficients 
    print(f"Fitting PyDESeq2 {__import__('pydeseq2').__version__} with {len(metadata)} independent donor profiles.", flush=True)
    dds.deseq2()
    stats = DeseqStats( #define MM versus healthy contrast and statistical settings 
        dds,
        contrast=["condition", "MM", "Healthy"],
        alpha=0.05,
        cooks_filter=True,
        independent_filter=False,
        n_cpus=1,
        quiet=False,
    )
    stats.run_wald_test() #Perform wald test and obtain multiple testing adjusted results 
    stats.summary()
    result = stats.results_df.copy()
    result.index.name = "ensembl_gene_id"
    result = result.rename( #standardize result column names 
        columns={
            "baseMean": "base_mean",
            "log2FoldChange": "log2_fold_change",
            "lfcSE": "standard_error",
            "stat": "wald_statistic",
            "pvalue": "p_value",
            "padj": "adjusted_p_value",
        }
    )
    result = result.join(gene_annotation[["feature_symbol"]], how="left") #attach gene columns to ensembl indexed results 
    result = result.rename(columns={"feature_symbol": "gene_symbol"})
    result["significant_fdr_0_05"] = result["adjusted_p_value"] < 0.05 #classify significant genes by direction of expression change 
    result["direction"] = np.select(
        [result["significant_fdr_0_05"] & (result["log2_fold_change"] > 0),
         result["significant_fdr_0_05"] & (result["log2_fold_change"] < 0)],
        ["up_in_MM", "down_in_MM"], default="not_significant"
    )
    result["large_effect_abs_log2FC_ge_1"] = result["log2_fold_change"].abs() >= 1 #record effect size threshold separately from significance
    result["requested_effect_abs_log2FC_ge_2"] = result["log2_fold_change"].abs() >= 2
    result = result.reset_index()
    columns = [
        "ensembl_gene_id", "gene_symbol", "base_mean", "log2_fold_change",
        "standard_error", "wald_statistic", "p_value", "adjusted_p_value",
        "significant_fdr_0_05", "direction", "large_effect_abs_log2FC_ge_1",
        "requested_effect_abs_log2FC_ge_2",
    ]
    result[columns].to_csv(outdir / "differential_expression_all_genes.tsv", sep="\t", index=False, na_rep="NA") #export all tested genes and rank them by adjusted and raw p values 
    ranked = result[columns].sort_values(
        ["adjusted_p_value", "p_value", "ensembl_gene_id"],
        ascending=True,
        na_position="last",
        kind="stable",
    )
    ranked.to_csv(outdir / "differential_expression_ranked.tsv", sep="\t", index=False, na_rep="NA")
    #extract top significant genes in each direction 
    significant = result.loc[result["significant_fdr_0_05"]].copy()
    up = significant.loc[significant["log2_fold_change"] > 0].sort_values(["adjusted_p_value", "p_value", "gene_symbol"])
    down = significant.loc[significant["log2_fold_change"] < 0].sort_values(["adjusted_p_value", "p_value", "gene_symbol"])
    top_columns = ["ensembl_gene_id", "gene_symbol", "base_mean", "log2_fold_change", "standard_error", "wald_statistic", "p_value", "adjusted_p_value"]
    up.head(10)[top_columns].to_csv(outdir / "top_10_significant_up_in_MM.tsv", sep="\t", index=False, na_rep="NA")
    down.head(10)[top_columns].to_csv(outdir / "top_10_significant_down_in_MM.tsv", sep="\t", index=False, na_rep="NA")
    #Prepare symbol based lookups for predefined immune gene panel 
    by_symbol = result.dropna(subset=["gene_symbol"]).drop_duplicates("gene_symbol").set_index("gene_symbol")
    id_by_symbol = gene_annotation.reset_index().drop_duplicates("feature_symbol").set_index("feature_symbol")["ensembl_gene_id"]
    panel_rows: list[dict[str, object]] = []
    for category, symbols in PANEL.items(): #report panel genes even when they were excluded from testing 
        for symbol in symbols:
            gene_id = id_by_symbol.get(symbol, pd.NA)
            if symbol in by_symbol.index:
                row = by_symbol.loc[symbol]
                entry = {key: row[key] for key in columns if key in row.index}
                entry["ensembl_gene_id"] = row["ensembl_gene_id"]
                entry["gene_symbol"] = symbol
                status = "tested"
            elif pd.notna(gene_id) and gene_id in gene_annotation.index:
                entry = {key: pd.NA for key in columns}
                entry["ensembl_gene_id"] = gene_id
                entry["gene_symbol"] = symbol
                status = "not_tested_low_expression_filter"
            else:
                entry = {key: pd.NA for key in columns}
                entry["gene_symbol"] = symbol
                status = "no_unique_Ensembl_mapping"
            entry["panel_category"] = category
            entry["panel_status"] = status
            panel_rows.append(entry)
    panel = pd.DataFrame(panel_rows)
    panel.to_csv(outdir / "predefined_immune_gene_panel.tsv", sep="\t", index=False, na_rep="NA")

    # Report size factors and design explicitly for review/provenance.
    size_factors = pd.Series(dds.obs["size_factors"].to_numpy(), index=metadata.index, name="size_factor")
    sample_report = metadata[["donor_id", "condition", "n_retained_T_cells", "source_condition"]].copy()
    sample_report["size_factor"] = size_factors
    sample_report.to_csv(outdir / "deseq2_sample_statistics.tsv", sep="\t", index_label="sample_id")
    #Record model settings, cohort composition, and differential expression totals
    summary = {
        "pydeseq2_version": __import__("pydeseq2").__version__,
        "design_formula": "~ condition",
        "reference_condition": "Healthy",
        "contrast": "MM versus Healthy",
        "paired_model_used": False,
        "paired_model_reason": "The approved cohort has independent 9 MM and 3 healthy donors with no donor represented in both conditions.",
        "independent_donors": int(metadata["donor_id"].nunique()),
        "donors_by_condition": {key: int(value) for key, value in group_sizes.items()},
        "n_genes_before_low_expression_filter": int(n_genes_before),
        "low_expression_filter": "raw count >= 10 in >= 2 donor profiles",
        "n_genes_tested": int(tested_counts.shape[1]),
        "n_genes_fdr_below_0_05": int(result["significant_fdr_0_05"].sum()),
        "n_significant_up_in_MM": int((result["significant_fdr_0_05"] & (result["log2_fold_change"] > 0)).sum()),
        "n_significant_down_in_MM": int((result["significant_fdr_0_05"] & (result["log2_fold_change"] < 0)).sum()),
        "n_significant_abs_log2FC_at_least_2": int((result["significant_fdr_0_05"] & result["requested_effect_abs_log2FC_ge_2"]).sum()),
        "n_significant_abs_log2FC_at_least_1": int((result["significant_fdr_0_05"] & result["large_effect_abs_log2FC_ge_1"]).sum()),
        "n_results_with_missing_padj_after_cooks_filter": int(result["adjusted_p_value"].isna().sum()),
        "independent_filtering": False,
        "multiple_testing": "Benjamini-Hochberg via PyDESeq2",
        "significance_threshold": "adjusted p-value < 0.05",
        "size_factor_method": "median ratio (ratio)",
        "design_matrix_columns": design_columns,
        "n_cpus": 1,
        "counts_path": str(COUNTS_PATH.relative_to(ROOT)),
        "metadata_path": str(METADATA_PATH.relative_to(ROOT)),
    }
    with (outdir / "differential_expression_summary.json").open("w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    with (outdir / "differential_expression_summary.txt").open("w") as handle:
        for key, value in summary.items():
            handle.write(f"{key}: {value}\n")

    print(json.dumps(summary, indent=2))
    print("\nTop significant up in MM:")
    print(up.head(10)[["gene_symbol", "log2_fold_change", "adjusted_p_value"]].to_string(index=False))
    print("\nTop significant down in MM:")
    print(down.head(10)[["gene_symbol", "log2_fold_change", "adjusted_p_value"]].to_string(index=False))
    print("\nPredefined immune gene panel:")
    print(panel[["panel_category", "gene_symbol", "panel_status", "log2_fold_change", "adjusted_p_value"]].to_string(index=False))


if __name__ == "__main__":
    main()
