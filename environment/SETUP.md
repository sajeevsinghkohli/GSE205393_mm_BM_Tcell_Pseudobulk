# Analysis environment

The reproducible execution path is the standalone scripts orchestrated by `run_pipeline.sh`. Python dependencies are pinned in the root [`requirements.txt`](../requirements.txt), a copy of the resolved Linux x86_64 Python 3.12 environment. The resolution source is [`requirements.in`](requirements.in), and the detailed resolved file is [`requirements.lock.txt`](requirements.lock.txt). Keep the environment outside the repository to avoid consuming the project data budget.

## Verified runtime

- CPython 3.12.13
- PyDESeq2 0.7.0, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Matplotlib 3.11.2, scikit-learn 1.9.1
- R 4.5.2; SeuratObject 5.4.0, Matrix 1.7.6, readxl 1.5.0, AnnotationDbi 1.72.0, org.Hs.eg.db 3.22.0
- CPU-only; PyDESeq2 and common numerical libraries are configured for one CPU thread

## Recreate the Python environment

From any shell with `uv` available:

```bash
uv python install 3.12.13
ENV_DIR="${ENV_DIR:-$HOME/.venvs/gse205393-py312}"
uv venv --python 3.12.13 "$ENV_DIR"
uv pip sync --python "$ENV_DIR/bin/python" requirements.txt
```

Install the R dependencies:

```bash
Rscript --vanilla -e 'install.packages(c("SeuratObject", "Matrix", "readxl", "BiocManager"))'
Rscript --vanilla -e 'BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"), ask=FALSE, update=FALSE)'
```

`run_pipeline.sh` preflights the interpreter and required package imports before it starts. The plain `bash run_pipeline.sh` command automatically checks, in order, `.venv/bin/python` in the repository, `$HOME/.venvs/gse205393-py312/bin/python` (the default above), and `python3.12` on `PATH`. If you install the environment elsewhere, select it explicitly with `PYTHON="$ENV_DIR/bin/python" bash run_pipeline.sh`. Use `RSCRIPT=/path/to/Rscript` when Rscript is not on `PATH`. Do not regenerate the lock during an analysis run; intentional lock updates should record the new resolver, platform, and package versions.

## Pipeline and status

The full ordered workflow is acquisition/reuse, sparse cell QC and marker-signature annotation, donor-level raw-count aggregation, PyDESeq2 differential expression, and composite figure generation. The R helper is called by the aggregation script. The pipeline has been run from the repository root; methods and current outputs are documented in `Docs/GSE205393_ANALYSIS_PLAN.md`, `Docs/GSE205393_QC_ANNOTATION_RESULTS.md`, and `Docs/GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md`. Public GitHub publication has not been performed.
