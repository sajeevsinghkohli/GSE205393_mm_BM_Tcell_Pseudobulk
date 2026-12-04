#!/usr/bin/env python3
"""Create donor-level pseudobulk from the approved sparse Seurat counts.

This script uses only QC-passing T-lineage candidate cells from the approved
9 MM / 3 healthy bone-marrow comparison. Signature ties are retained as T cells
because the T-lineage gate, rather than a subtype assignment, defines the
primary analysis. A/B libraries are collapsed by donor. R reads the processed
Seurat sparse counts one donor at a time and sums untouched integer UMI counts.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "Data/raw/GSE205393_sc_BM_T_humans.RDS.gz"
ANNOTATION = ROOT / "Results/Tables/cell_qc_annotation.tsv"
FEATURE_MAP = ROOT / "Results/Tables/feature_id_map.tsv"
TABLES = ROOT / "Results/Tables"
R_HELPER = ROOT / "scripts/3_pseudobulk_aggregate.R"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable")
    args = parser.parse_args()
    rscript = shutil.which(args.rscript)
    if rscript is None:
        raise SystemExit(f"Cannot find Rscript executable: {args.rscript}")
    for path in (SOURCE, ANNOTATION, FEATURE_MAP, R_HELPER):
        if not path.is_file():
            raise SystemExit(f"Required input is missing: {path}")

    ann = pd.read_csv(ANNOTATION, sep="\t", low_memory=False)
    fmap = pd.read_csv(FEATURE_MAP, sep="\t", low_memory=False)
    required = {"cell_barcode", "library_id", "donor_id", "condition", "qc_pass", "t_lineage_candidate"}
    if not required.issubset(ann.columns):
        raise SystemExit(f"QC annotation lacks required fields: {sorted(required - set(ann.columns))}")
    selected = ann.loc[ann["qc_pass"].astype(bool) & ann["t_lineage_candidate"].astype(bool)].copy()
    if selected["cell_barcode"].duplicated().any():
        raise SystemExit("Selected cell barcodes are not unique")
    if selected[["donor_id", "condition"]].isna().any().any():
        raise SystemExit("Selected cells have missing donor or condition")

    expected_mm = {"T2", "T4", "T5", "T7", "T8", "T9", "T10", "T11", "T12"}
    expected_healthy = {"HD2", "HD3", "HD4"}
    observed = selected.groupby("donor_id")["condition"].agg(lambda x: set(x))
    if set(observed.index) != expected_mm | expected_healthy:
        raise SystemExit(f"Donor inventory differs from approved cohort: {sorted(observed.index)}")
    if any(len(value) != 1 for value in observed):
        raise SystemExit("A donor has inconsistent condition labels")
    donor_condition = selected.groupby("donor_id")["condition"].first()
    if set(donor_condition[donor_condition == "MM"].index) != expected_mm:
        raise SystemExit("Expected nine MM donors with matching condition")
    if set(donor_condition[donor_condition == "HD"].index) != expected_healthy:
        raise SystemExit("Expected three healthy donors with matching condition")
    if selected.groupby("donor_id").size().min() < 100:
        raise SystemExit("At least one donor has fewer than 100 selected T-lineage cells")
    if int((fmap["mapping_status"] == "unique").sum()) != 15692:
        raise SystemExit("Feature map unique-ID count differs from QC audit; review before aggregation")

    TABLES.mkdir(parents=True, exist_ok=True)
    manifest_path = TABLES / "pseudobulk_cell_manifest.tsv"
    counts_path = TABLES / "pseudobulk_counts.tsv"
    audit_path = TABLES / "pseudobulk_count_totals_audit.tsv"
    selected[["cell_barcode", "library_id", "donor_id", "condition"]].to_csv(
        manifest_path, sep="\t", index=False
    )
    command = [
        rscript,
        str(R_HELPER),
        str(SOURCE),
        str(manifest_path),
        str(FEATURE_MAP),
        str(counts_path),
        str(audit_path),
    ]
    print("Running sparse donor aggregation:", " ".join(command), flush=True)
    subprocess.run(command, check=True, cwd=ROOT)

    counts = pd.read_csv(counts_path, sep="\t", index_col="sample_id")
    metadata = pd.read_csv(TABLES / "pseudobulk_counts_metadata.tsv", sep="\t").set_index("sample_id")
    audit = pd.read_csv(audit_path, sep="\t").set_index("sample_id")
    if counts.shape != (12, 15692):
        raise SystemExit(f"Unexpected pseudobulk dimensions: {counts.shape}; expected (12, 15692)")
    if not counts.index.equals(metadata.index) or not counts.index.equals(audit.index):
        raise SystemExit("Pseudobulk sample rows do not align with metadata/audit")
    if counts.index.duplicated().any() or metadata["donor_id"].duplicated().any():
        raise SystemExit("Pseudobulk rows are not one per independent donor")
    if (counts.to_numpy() < 0).any() or not (counts.to_numpy() == counts.to_numpy().round()).all():
        raise SystemExit("Pseudobulk matrix contains negative or non-integer counts")
    if not (counts.sum(axis=1).astype("int64") == audit["mapped_raw_count_total"].astype("int64")).all():
        raise SystemExit("Pseudobulk totals do not match selected mapped raw cell-count totals")
    if not (audit["mapped_raw_count_total"] == audit["pseudobulk_raw_count_total"]).all():
        raise SystemExit("R aggregation audit totals disagree")
    if metadata["condition"].value_counts().to_dict() != {"MM": 9, "Healthy": 3}:
        raise SystemExit(f"Unexpected final condition counts: {metadata['condition'].value_counts().to_dict()}")

    print(f"Validated pseudobulk matrix: {counts.shape[0]} donors x {counts.shape[1]} Ensembl genes")
    print("Donors by condition:", metadata.groupby("condition").size().to_dict())
    print("Retained T cells per donor:")
    print(metadata[["condition", "n_retained_T_cells"]].to_string())
    print("All counts are nonnegative integers; donor totals match selected-cell totals.")


if __name__ == "__main__":
    main()
