#!/usr/bin/env python3
"""Create the approved four-panel donor-level analysis figure.

This script reads saved QC, pseudobulk, PyDESeq2, and immune-panel outputs only.
It does not refit differential expression or alter any inferential thresholds.

Run from the project root with:
    python scripts/5_make_composite_figure.py

Outputs:
    Results/Figures/Figure1_four_panel_composite.png
    Results/Figures/Figure1_four_panel_composite.pdf
    Results/Tables/figure_build_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg") #non-interactive plotting back end for script based figure generation 

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from sklearn.decomposition import PCA

#define project paths and create figure output directory 
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "Results" / "Tables"
FIGURES = ROOT / "Results" / "Figures"
FIGURES.mkdir(parents=True, exist_ok=True)

QC_PATH = TABLES / "cell_qc_summary_by_library.tsv"
COUNT_PATH = TABLES / "pseudobulk_counts.tsv"
METADATA_PATH = TABLES / "pseudobulk_counts_metadata.tsv"
SIZE_FACTORS_PATH = TABLES / "deseq2_sample_statistics.tsv"
DE_PATH = TABLES / "differential_expression_all_genes.tsv"
PANEL_PATH = TABLES / "predefined_immune_gene_panel.tsv"

#Keep condition colors and visualization thresholds consistent across panels 
HEALTHY = "Healthy"
MM = "MM"
CONDITION_COLORS = {HEALTHY: "#2878A5", MM: "#D66A32"}
UP_COLOR = "#B6403A"
DOWN_COLOR = "#356A9A"
NULL_COLOR = "#B7BDC3"
PANEL_CMAP = "RdBu_r"
FDR_THRESHOLD = 0.05
VOLCANO_EFFECT_THRESHOLD = 1.0
PCA_TOP_VARIABLE = 500

#Preserve the predefined immune gene categories and ordering
PANEL_CATEGORIES = [
    ("Exhaustion associated", ["PDCD1", "TIGIT", "LAG3", "HAVCR2", "TOX"]),
    ("Cytotoxicity", ["GZMB", "GZMK", "PRF1", "NKG7", "GNLY"]),
    ("Memory associated", ["IL7R", "CCR7", "TCF7", "SELL"]),
    ("Interferon response", ["STAT1", "IRF1", "IFNGR1", "IFNGR2", "JAK1"]),
]
CATEGORY_COLORS = {
    "Exhaustion associated": "#6B5B95",
    "Cytotoxicity": "#D17C30",
    "Memory associated": "#4C8C69",
    "Interferon response": "#4C78A8",
}


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Required saved analysis output is missing: {path}") #required upstream tsv file is missing 
    return pd.read_csv(path, sep="\t", na_values=["NA", "NaN", ""], keep_default_na=True)


def validate_donor_metadata(metadata: pd.DataFrame) -> pd.DataFrame: #validate saved metadata represent the approved cohort 
    required = {"sample_id", "donor_id", "condition", "n_retained_T_cells"}
    missing = required.difference(metadata.columns)
    if missing:
        raise ValueError(f"Pseudobulk metadata lacks required columns: {sorted(missing)}")
    metadata = metadata.copy()
    if metadata["sample_id"].duplicated().any() or metadata["donor_id"].duplicated().any():
        raise ValueError("Expected one independent pseudobulk profile per unique donor.")
    if set(metadata["condition"].dropna()) != {HEALTHY, MM}:
        raise ValueError("Expected exactly Healthy and MM in pseudobulk metadata.")
    counts = metadata["condition"].value_counts().to_dict()
    if counts != {MM: 9, HEALTHY: 3}:
        raise ValueError(f"Saved analysis design changed; expected 9 MM and 3 Healthy donors, found {counts}.")
    return metadata


def setup_panel(ax: plt.Axes, letter: str, title: str) -> None: #set up basic characteristics of panel for plotting including font, size
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=9)
    ax.text(-0.10, 1.04, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=16, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8)


def panel_a(ax: plt.Axes) -> dict:
    qc = read_tsv(QC_PATH)
    metadata = read_tsv(METADATA_PATH)
    required = {"donor_id", "n_cells_before_filtering", "n_QC_retained"}
    if not required.issubset(qc.columns):
        raise ValueError(f"QC summary lacks columns: {sorted(required.difference(qc.columns))}")

    # Combine A/B partitions within the same biological donor; no split library is
    # treated as an independent sample. Condition comes from pseudobulk metadata.
    qc_donor = (qc.groupby("donor_id", as_index=False)
                .agg(n_before=("n_cells_before_filtering", "sum"),
                     n_after=("n_QC_retained", "sum")))
    qc_donor = qc_donor.merge(metadata[["donor_id", "condition"]], on="donor_id", how="inner", validate="one_to_one")
    qc_donor = qc_donor.set_index("donor_id").loc[metadata["donor_id"]].reset_index()
    if len(qc_donor) != len(metadata):
        raise ValueError("QC donor set does not match the donor-level pseudobulk cohort.")

    x = np.arange(len(qc_donor)) #draw paired before QC and retained cell bars for each donor 
    width = 0.36
    before_bars, after_bars = [], []
    for i, row in qc_donor.iterrows():
        color = CONDITION_COLORS[row["condition"]]
        before_bars.append(ax.bar(x[i] - width / 2, row["n_before"], width,
                                  color=color, alpha=0.35, hatch="//", linewidth=0.5)[0])
        after_bars.append(ax.bar(x[i] + width / 2, row["n_after"], width,
                                 color=color, alpha=1.0, linewidth=0.5)[0])
    ax.set_xticks(x, qc_donor["donor_id"], rotation=45, ha="right")
    ax.set_ylabel("Cells")
    ax.set_xlabel("Independent donor")
    ax.grid(axis="y", color="#E5E8EB", linewidth=0.6)
    ax.set_axisbelow(True)
    handles = [
        Patch(facecolor=CONDITION_COLORS[HEALTHY], alpha=0.35, hatch="//", label="Healthy: before QC"),
        Patch(facecolor=CONDITION_COLORS[HEALTHY], label="Healthy: QC retained"),
        Patch(facecolor=CONDITION_COLORS[MM], alpha=0.35, hatch="//", label="MM: before QC"),
        Patch(facecolor=CONDITION_COLORS[MM], label="MM: QC retained"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=7, ncol=2, loc="upper right")
    return {"donors": int(len(qc_donor)),
            "pre_qc_cells": int(qc_donor["n_before"].sum()),
            "post_qc_cells": int(qc_donor["n_after"].sum())}


def panel_b(ax: plt.Axes, counts: pd.DataFrame, metadata: pd.DataFrame,
            size_factors: pd.DataFrame) -> dict: #validate saved DEseq2 size factors and align them with donor profiles 
    sf = size_factors[["sample_id", "size_factor"]].copy()
    sf["size_factor"] = pd.to_numeric(sf["size_factor"], errors="raise")
    if sf["sample_id"].duplicated().any() or (sf["size_factor"] <= 0).any():
        raise ValueError("Invalid or duplicated DESeq2 sample size factors.")
    if set(sf["sample_id"]) != set(metadata["sample_id"]):
        raise ValueError("DESeq2 size-factor samples do not match pseudobulk metadata.")
    sf = sf.set_index("sample_id").loc[metadata["sample_id"], "size_factor"]
    if set(counts.index) != set(metadata["sample_id"]):
        raise ValueError("Pseudobulk count rows do not match donor metadata.")
    counts = counts.loc[metadata["sample_id"]]
    norm = counts.div(sf.to_numpy(), axis=0) #normalize counts by size factor and log transform for PCA 
    lognorm = np.log2(norm + 1.0)
    variances = lognorm.var(axis=0, ddof=1) #select up to 500 genes with highest nonzero sample variance 
    variable = variances[variances > 0].sort_values(ascending=False, kind="mergesort")
    n_select = min(PCA_TOP_VARIABLE, len(variable))
    if n_select < 2:
        raise ValueError(f"PCA requires at least two variable genes; found {n_select}.")
    selected_genes = variable.index[:n_select]
    x = lognorm.loc[:, selected_genes].to_numpy(dtype=np.float64)
    pca = PCA(n_components=2, svd_solver="full")
    coords = pca.fit_transform(x)  # PCA centers features; no gene-wise scaling is applied.

    labels = []
    for condition in [HEALTHY, MM]:
        mask = metadata["condition"].to_numpy() == condition
        ax.scatter(coords[mask, 0], coords[mask, 1], s=48, c=CONDITION_COLORS[condition],
                   edgecolors="white", linewidths=0.7, label=condition, zorder=3)
    # Use small, deterministic offsets so labels remain within the panel and
    # cannot expand the saved canvas. Alternating offsets separate nearby donors.
    donor_offsets = {
        "HD2": (12, -9), "HD3": (10, 9), "HD4": (-15, 8),
        "T2": (-18, 5), "T4": (8, 5), "T5": (8, 5), "T7": (10, 9),
        "T8": (-14, 2), "T9": (10, -5), "T10": (8, -7),
        "T11": (-12, -10), "T12": (8, 6),
    }
    for i, donor in enumerate(metadata["donor_id"]):
        dx, dy = donor_offsets.get(donor, (6, 6))
        labels.append(ax.annotate(donor, (coords[i, 0], coords[i, 1]), xytext=(dx, dy),
                                  textcoords="offset points", ha="left" if dx >= 0 else "right",
                                  fontsize=7, color="#20252A",
                                  arrowprops={"arrowstyle": "-", "color": "#777777", "lw": 0.4}))
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}% variance)")
    ax.legend(frameon=False, fontsize=8, loc="best", title="Condition", title_fontsize=8)
    ax.grid(color="#EEF0F2", linewidth=0.6)
    ax.set_axisbelow(True)
    return {"variable_genes_available": int(len(variable)),
            "genes_used": int(n_select),
            "pc1_variance_percent": float(pca.explained_variance_ratio_[0] * 100),
            "pc2_variance_percent": float(pca.explained_variance_ratio_[1] * 100),
            "normalization": "DESeq2 median-ratio size-factor normalized counts; log2(count + 1); centered by PCA; no gene-wise scaling"}


def panel_c(ax: plt.Axes, de: pd.DataFrame) -> dict:
    required = {"gene_symbol", "log2_fold_change", "adjusted_p_value"}
    if not required.issubset(de.columns):
        raise ValueError(f"DE table lacks volcano fields: {sorted(required.difference(de.columns))}")
    de = de.copy()
    de["log2_fold_change"] = pd.to_numeric(de["log2_fold_change"], errors="coerce")
    de["adjusted_p_value"] = pd.to_numeric(de["adjusted_p_value"], errors="coerce")
    #Omit genes missing fold changes or adjusted p values from the volcano plot
    valid = de["log2_fold_change"].notna() & de["adjusted_p_value"].notna()
    plot = de.loc[valid].copy()
    missing = int((~valid).sum())
    zeros = int((plot["adjusted_p_value"] == 0).sum())
    positive = plot.loc[plot["adjusted_p_value"] > 0, "adjusted_p_value"]
    # Zero adjusted p-values are finite-precision underflow. Cap only their
    # plotted y-value; do not alter the saved statistical results.
    display_cap = float(-np.log10(positive.min()) + 1.0) if len(positive) else 50.0
    display_cap = max(display_cap, 1.0)
    padj_plot = plot["adjusted_p_value"].clip(lower=10.0 ** (-display_cap))
    plot["neglog10_padj_display"] = -np.log10(padj_plot)
    #Highlight genes meeting both the FDR and effect size thresholds
    combined = ((plot["adjusted_p_value"] < FDR_THRESHOLD) &
                (plot["log2_fold_change"].abs() >= VOLCANO_EFFECT_THRESHOLD))
    plot["category"] = "Other tested genes"
    plot.loc[combined & (plot["log2_fold_change"] > 0), "category"] = "Higher in MM"
    plot.loc[combined & (plot["log2_fold_change"] < 0), "category"] = "Lower in MM"
    for category, color in [("Other tested genes", NULL_COLOR), ("Lower in MM", DOWN_COLOR), ("Higher in MM", UP_COLOR)]:
        rows = plot[plot["category"] == category]
        ax.scatter(rows["log2_fold_change"], rows["neglog10_padj_display"], s=10,
                   c=color, alpha=0.68 if category == "Other tested genes" else 0.86,
                   linewidths=0, rasterized=True, label=f"{category} (n={len(rows):,})")
    ax.axhline(-np.log10(FDR_THRESHOLD), color="#4D555D", linestyle="--", linewidth=0.8)
    ax.axvline(-VOLCANO_EFFECT_THRESHOLD, color="#8A9096", linestyle=":", linewidth=0.7)
    ax.axvline(VOLCANO_EFFECT_THRESHOLD, color="#8A9096", linestyle=":", linewidth=0.7)

    # Label two strongest combined-threshold hits per direction by FDR.
    # Fixed short offsets keep labels local to the volcano axes.
    label_rows = []
    for direction in ["Higher in MM", "Lower in MM"]:
        subset = plot.loc[plot["category"] == direction].nsmallest(2, "adjusted_p_value")
        label_rows.extend(subset.to_dict("records"))
    annotations = []
    label_offsets = [(8, 10), (-22, -13), (8, 9), (-20, -12)]
    for i, row in enumerate(label_rows):
        symbol = str(row["gene_symbol"])
        if symbol == "nan" or not symbol:
            symbol = str(row.get("ensembl_gene_id", ""))
        dx, dy = label_offsets[i % len(label_offsets)]
        annotations.append(ax.annotate(symbol,
            (row["log2_fold_change"], row["neglog10_padj_display"]),
            xytext=(dx, dy), textcoords="offset points", fontsize=6.8,
            ha="left" if dx >= 0 else "right",
            arrowprops={"arrowstyle": "-", "color": "#777777", "lw": 0.4}))
    ax.set_xlabel("log2 fold change (MM vs Healthy)")
    ax.set_ylabel("-log10 adjusted p-value")
    ax.legend(frameon=False, fontsize=7, loc="upper right")
    ax.grid(axis="y", color="#EEF0F2", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.text(0.50, -0.27,
            f"Combined threshold (FDR < 0.05, |log2FC| ≥ 1): "
            f"higher in MM {int((plot['category'] == 'Higher in MM').sum())}; "
            f"lower in MM {int((plot['category'] == 'Lower in MM').sum())}",
            transform=ax.transAxes, va="top", ha="center", fontsize=7.0, clip_on=False)
    return {"genes_in_de_table": int(len(de)), "plotted_finite_padj": int(len(plot)),
            "missing_log2fc_or_padj_omitted": missing, "zero_padj_display_capped": zeros,
            "display_cap_neglog10": display_cap,
            "higher_in_MM_fdr_and_effect": int((plot["category"] == "Higher in MM").sum()),
            "lower_in_MM_fdr_and_effect": int((plot["category"] == "Lower in MM").sum()),
            "labeled_genes": [str(r.get("gene_symbol", "")) for r in label_rows]}


def panel_d(ax: plt.Axes, counts: pd.DataFrame, metadata: pd.DataFrame,
            size_factors: pd.DataFrame, panel: pd.DataFrame) -> dict:
    panel = panel.copy()
    panel["gene_symbol"] = panel["gene_symbol"].astype(str)
    panel["ensembl_gene_id"] = panel["ensembl_gene_id"].astype(str)
    count_gene_ids = set(counts.columns)
    mapped = panel.loc[(panel["panel_status"] == "tested") & #Restrict heatmap to tested panel genes in count matrix 
                       panel["ensembl_gene_id"].isin(count_gene_ids)].copy()
    available_ids = set(mapped["ensembl_gene_id"])
    absent_rows = panel.loc[~panel["ensembl_gene_id"].isin(count_gene_ids) |
                            (panel["panel_status"] != "tested")]
    absent_genes = absent_rows["gene_symbol"].tolist()

    sf = size_factors.set_index("sample_id").loc[metadata["sample_id"], "size_factor"].astype(float)
    norm = counts.loc[metadata["sample_id"]].div(sf.to_numpy(), axis=0)
    lognorm = np.log2(norm + 1.0)
    symbol_order = []
    category_order = []
    row_ids = []
    category_positions = []
    for category, genes in PANEL_CATEGORIES:
        current = []
        for gene in genes:
            found = mapped.loc[mapped["gene_symbol"] == gene]
            if len(found) and found.iloc[0]["ensembl_gene_id"] in available_ids:
                row = found.iloc[0]
                current.append((gene, row["ensembl_gene_id"], category))
        if current:
            if row_ids:
                category_positions.append(len(row_ids) - 0.5)
            for gene, ensembl_id, cat in current:
                if ensembl_id not in row_ids:
                    symbol_order.append(gene)
                    row_ids.append(ensembl_id)
                    category_order.append(cat)

    if not row_ids: 
        raise ValueError("No uniquely mapped predefined panel genes are present in the count matrix.")
    matrix = lognorm.loc[:, row_ids].T #calculate gene-wise Z scores across independent donors 
    row_mean = matrix.mean(axis=1)
    row_sd = matrix.std(axis=1, ddof=1)
    zero_variance = row_sd.isna() | (row_sd == 0)
    z = matrix.sub(row_mean, axis=0).div(row_sd.where(~zero_variance, 1.0), axis=0)
    z.loc[zero_variance, :] = 0.0  # constant rows have no donor-relative variation

    cond_colors = [CONDITION_COLORS[c] for c in metadata["condition"]]
    image = ax.imshow(z.to_numpy(), aspect="auto", cmap=PANEL_CMAP, vmin=-2, vmax=2,
                      interpolation="nearest")
    ax.set_xticks(np.arange(len(metadata)), metadata["donor_id"], rotation=45, ha="right")
    ax.set_yticks(np.arange(len(row_ids)), symbol_order)
    ax.tick_params(axis="y", labelsize=7.5, length=0)
    ax.tick_params(axis="x", labelsize=7.5)
    ax.set_xlabel("Independent donor")
    ax.set_ylabel("Predefined immune gene panel") #set labels and axes titles, ranges, and ticks
    for y in category_positions:
        ax.axhline(y, color="white", linewidth=1.4)
    for label, color in zip(ax.get_yticklabels(), [CATEGORY_COLORS[c] for c in category_order]):
        label.set_color(color) #set colors for panel display 
    cbar = ax.figure.colorbar(image, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Row z-score", fontsize=7) #text label for chart 
    cbar.ax.tick_params(labelsize=7)
    # Column condition bar above the heatmap; gene categories are encoded by
    # the colored tick labels and legend and separated by white rules.
    for i, color in enumerate(cond_colors):
        ax.add_patch(plt.Rectangle((i - 0.5, -1.03), 1, 0.20,
                                   transform=ax.transData, color=color, clip_on=False, linewidth=0))
    ax.text(-0.08, -0.93, "Condition", transform=ax.get_yaxis_transform(),
            ha="right", va="center", fontsize=6.5, color="#42484D", clip_on=False)
    ax.set_ylim(len(row_ids) - 0.5, -1.22)
    condition_legend = ax.legend(handles=[Patch(color=CONDITION_COLORS[HEALTHY], label="Healthy"),
                                         Patch(color=CONDITION_COLORS[MM], label="MM")],
                                 frameon=False, fontsize=7, title="Condition strip", title_fontsize=7,
                                 loc="upper left", bbox_to_anchor=(1.20, 1.0))
    ax.add_artist(condition_legend) #add legend for panel d with immune signature information 
    category_handles = [Patch(color=CATEGORY_COLORS[category], label=category)
                        for category in dict.fromkeys(category_order)]
    category_legend = ax.legend(handles=category_handles, frameon=False, fontsize=6.2,
                                title="Gene category", title_fontsize=6.5,
                                loc="upper left", bbox_to_anchor=(1.20, 0.62))
    ax.add_artist(category_legend)
    return {"panel_genes_requested": int(panel["gene_symbol"].nunique()),
            "panel_genes_plotted": int(len(row_ids)),
            "panel_genes_absent_or_ambiguous": absent_genes,
            "zero_variance_genes_assigned_zero_z": [symbol_order[i] for i, flag in enumerate(zero_variance) if flag],
            "normalization": "DESeq2 size-factor normalized donor pseudobulk counts, log2(count + 1), row-wise z-score"}


def main() -> None:
    #load saved analysis outputs without refitting differential expression 
    counts = read_tsv(COUNT_PATH).set_index("sample_id")
    metadata = validate_donor_metadata(read_tsv(METADATA_PATH))
    de = read_tsv(DE_PATH)
    panel = read_tsv(PANEL_PATH)
    size_factors = read_tsv(SIZE_FACTORS_PATH)
    if counts.index.duplicated().any() or counts.columns.duplicated().any():
        raise ValueError("Pseudobulk matrix has duplicate donor rows or gene columns.")
    counts = counts.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(counts.to_numpy(dtype=np.float64)).all() or (counts.to_numpy() < 0).any():
        raise ValueError("Pseudobulk raw counts must be finite and nonnegative.")
    if set(counts.index) != set(metadata["sample_id"]):
        raise ValueError("Pseudobulk count rows do not match metadata sample IDs.")
    if not set(de["ensembl_gene_id"].dropna()).issubset(set(counts.columns)):
        raise ValueError("DE gene identifiers do not all map to pseudobulk count columns.")

    plt.rcParams.update({ #set consistent figure styling 
        "font.family": "DejaVu Sans", "font.size": 8.5,
        "axes.labelsize": 8.5, "axes.titlesize": 12,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.2), constrained_layout=False)
    fig.subplots_adjust(left=0.09, right=0.77, bottom=0.17, top=0.91, wspace=0.42, hspace=0.40)

    setup_panel(axes[0, 0], "A", "Cell QC by independent donor") #populate panels using valid analysis inputs 
    summary_a = panel_a(axes[0, 0])
    setup_panel(axes[0, 1], "B", "Donor-level PCA")
    summary_b = panel_b(axes[0, 1], counts, metadata, size_factors)
    setup_panel(axes[1, 0], "C", "Differential expression: MM vs Healthy")
    summary_c = panel_c(axes[1, 0], de)
    setup_panel(axes[1, 1], "D", "Predefined immune gene panel")
    summary_d = panel_d(axes[1, 1], counts, metadata, size_factors, panel)

    limitation = ("Unadjusted donor-level model: sex/age could not be linked reliably to analyzed donors; "
                  "donor-level batch/treatment covariates were unavailable.")
    fig.text(0.5, 0.018, limitation, ha="center", va="bottom", fontsize=7.5, color="#42484D")
    fig.suptitle("Bone-marrow T-cell pseudobulk comparison", fontsize=15, fontweight="bold", y=0.975)

    png_path = FIGURES / "Figure1_four_panel_composite.png"
    pdf_path = FIGURES / "Figure1_four_panel_composite.pdf"
    fig.savefig(png_path, dpi=400)
    fig.savefig(pdf_path)
    plt.close(fig)

    summary = { #Record panel statistics and visualization decisions for reproducibility 
        "figure": str(png_path.relative_to(ROOT)),
        "vector_figure": str(pdf_path.relative_to(ROOT)),
        "analysis_unit": "independent biological donor",
        "donors_by_condition": metadata["condition"].value_counts().to_dict(),
        "condition_colors": CONDITION_COLORS,
        "panel_A": summary_a,
        "panel_B": summary_b,
        "panel_C": summary_c,
        "panel_D": summary_d,
        "covariate_limitation": limitation,
        "visualization_handling": {
            "PCA": "Top 500 genes by sample variance among genes with nonzero variance, or all such genes if fewer than 500; log2 size-factor-normalized counts + 1; PCA centers features without gene-wise scaling.",
            "volcano": "Combined highlight threshold is FDR < 0.05 and absolute log2 fold change >= 1. Missing adjusted p-values are omitted and counted; zero adjusted p-values are display-capped only.",
            "immune_panel": "Absent/ambiguous mappings are omitted and named in the build summary; zero-variance plotted genes receive z-score 0; heatmap color scale is clipped at +/-2 for display only.",
        },
    }
    summary_path = TABLES / "figure_build_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print(f"Saved: {png_path}")
    print(f"Saved: {pdf_path}")


if __name__ == "__main__":
    main()
