#!/usr/bin/env bash
# Run the complete approved GSE205393 donor-level T-cell pseudobulk workflow.
# Usage: PYTHON=/path/to/python3.12 bash run_pipeline.sh

set -Eeuo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
ROOT="$SCRIPT_DIR"
cd "$ROOT"

# Prefer an explicitly selected interpreter, then the repository-local venv,
# then the documented per-user environment, and finally python3.12 on PATH.
# This lets the documented `bash run_pipeline.sh` command use the same pinned
# environment without a machine-specific override.
if [[ -n "${PYTHON:-}" ]]; then
    PYTHON_BIN="$PYTHON"
elif [[ -x "$ROOT/.venv/bin/python" ]]; then
    PYTHON_BIN="$ROOT/.venv/bin/python"
elif [[ -n "${HOME:-}" && -x "$HOME/.venvs/gse205393-py312/bin/python" ]]; then
    PYTHON_BIN="$HOME/.venvs/gse205393-py312/bin/python"
else
    PYTHON_BIN="python3.12"
fi
RSCRIPT_BIN="${RSCRIPT:-Rscript}"

progress() { printf '\n[%s] %s\n' "$(date '+%H:%M:%S')" "$*"; }
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
on_error() {
    local status=$?
    printf '\nERROR: pipeline command failed (exit %s) at line %s: %s\n' \
        "$status" "${BASH_LINENO[0]:-unknown}" "${BASH_COMMAND:-unknown}" >&2
    exit "$status"
}
trap on_error ERR

command -v "$PYTHON_BIN" >/dev/null 2>&1 || fail "Python executable not found: $PYTHON_BIN"
command -v "$RSCRIPT_BIN" >/dev/null 2>&1 || fail "Rscript executable not found: $RSCRIPT_BIN"

PYTHON_VERSION="$($PYTHON_BIN -c 'import sys; print(".".join(map(str, sys.version_info[:3])))')"
[[ "$PYTHON_VERSION" == 3.12.* ]] || fail "Python 3.12 is required; $PYTHON_BIN is $PYTHON_VERSION. Set PYTHON to the documented Python 3.12 executable."

progress "Environment preflight (CPU-only; Python $PYTHON_VERSION)"
"$PYTHON_BIN" - <<'PY'
import importlib.metadata as metadata
import importlib.util
import sys

required = {
    "numpy": "numpy",
    "pandas": "pandas",
    "scipy": "scipy",
    "matplotlib": "matplotlib",
    "sklearn": "scikit-learn",
    "pydeseq2": "pydeseq2",
}
missing = [distribution for module, distribution in required.items()
           if importlib.util.find_spec(module) is None]
if missing:
    raise SystemExit("Missing required Python packages: " + ", ".join(missing)
                     + ". Install from requirements.txt as described in README.md.")
print("Python package versions:")
for module, distribution in required.items():
    print(f"  {distribution}=={metadata.version(distribution)}")
PY

"$RSCRIPT_BIN" --vanilla -e 'needed <- c("SeuratObject", "Matrix", "readxl", "AnnotationDbi", "org.Hs.eg.db"); missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]; if (length(missing)) stop(paste("Missing required R packages:", paste(missing, collapse=", "))); cat("R", as.character(getRversion()), "\n"); for (p in needed) cat(p, as.character(packageVersion(p)), "\n")'

# Bound common numerical libraries to one CPU thread. PyDESeq2 is also
# explicitly configured with n_cpus=1 in its analysis script.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

RUN_MARKER="$(mktemp "$ROOT/.pipeline-run.XXXXXX")"
cleanup() { rm -f -- "$RUN_MARKER"; }
trap cleanup EXIT

progress "1/5 Download/validate processed GEO expression data and author marker signatures"
"$PYTHON_BIN" scripts/1_download_data.py --rscript "$RSCRIPT_BIN"

progress "2/5 Run sparse cell QC and author-signature T-cell annotation"
"$PYTHON_BIN" -S scripts/2_qc_pseudobulk.py --rscript "$RSCRIPT_BIN"

progress "3/5 Aggregate raw counts by independent donor"
"$PYTHON_BIN" scripts/3_pseudobulk_aggregate.py --rscript "$RSCRIPT_BIN"

progress "4/5 Run donor-level PyDESeq2 differential expression"
"$PYTHON_BIN" scripts/4_differential_expression.py

progress "5/5 Assemble the four-panel publication figure"
"$PYTHON_BIN" scripts/5_make_composite_figure.py

EXPECTED_OUTPUTS=(
    Results/Tables/cell_qc_annotation.tsv
    Results/Tables/cell_qc_summary_by_library.tsv
    Results/Tables/cell_qc_summary_by_donor.tsv
    Results/Tables/cell_state_counts_by_donor.tsv
    Results/Tables/author_signature_gene_coverage.tsv
    Results/Tables/feature_id_map.tsv
    Results/Tables/qc_annotation_status.txt
    Results/Tables/pseudobulk_cell_manifest.tsv
    Results/Tables/pseudobulk_counts.tsv
    Results/Tables/pseudobulk_counts_metadata.tsv
    Results/Tables/pseudobulk_counts_gene_annotation.tsv
    Results/Tables/pseudobulk_count_totals_audit.tsv
    Results/Tables/differential_expression_all_genes.tsv
    Results/Tables/differential_expression_ranked.tsv
    Results/Tables/top_10_significant_up_in_MM.tsv
    Results/Tables/top_10_significant_down_in_MM.tsv
    Results/Tables/predefined_immune_gene_panel.tsv
    Results/Tables/differential_expression_summary.json
    Results/Tables/figure_build_summary.json
    Results/Figures/Figure1_four_panel_composite.png
    Results/Figures/Figure1_four_panel_composite.pdf
)
for output in "${EXPECTED_OUTPUTS[@]}"; do
    [[ -s "$output" ]] || fail "Expected output is missing or empty: $output"
    [[ "$output" -nt "$RUN_MARKER" ]] || fail "Expected output was not regenerated during this run: $output"
done

progress "Pipeline completed; all expected reports, tables, and Figure 1 were regenerated"
printf 'Repository root: %s\n' "$ROOT"
printf 'Figure: %s and %s\n' \
    "Results/Figures/Figure1_four_panel_composite.png" \
    "Results/Figures/Figure1_four_panel_composite.pdf"
