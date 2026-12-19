#!/usr/bin/env bash
# Recompute every bulk and manuscript table from the data deposit.
#   MC_PANNEN_DATA  folder of the Zenodo deposit (default: ../Zenodo)
#   MC_PANNEN_OUT   output folder (default: ./output)
#   PYTHON, RSCRIPT interpreters (default: python, Rscript)
# The single-nucleus preprocessing (1_snrna_preprocessing) starts from FASTQ files and is run separately.
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python}"; RSCRIPT="${RSCRIPT:-Rscript}"
export IIT_PDAC_ONLINE="${IIT_PDAC_ONLINE:-0}"     # 1 lets msigdbr download its gene sets once
mkdir -p "${MC_PANNEN_OUT:-output}/logs"
run() {
  local f="$1"; shift
  local log="${MC_PANNEN_OUT:-output}/logs/$(basename "${f%.*}").log"
  echo "== $f"
  case "$f" in
    *.R) $RSCRIPT "$f" "$@" > "$log" 2>&1 ;;
    *)   $PYTHON "$f" "$@" > "$log" 2>&1 ;;
  esac || { echo "FAILED: $f (see $log)"; tail -20 "$log"; exit 1; }
}
if [ "${SKIP_BULK:-0}" != "1" ]; then
  run 2_bulk_rnaseq/01_deconvolve.py        # QC, normalisation, reference projection (NNLS)
  run 2_bulk_rnaseq/02_deseq2.R             # DESeq2, four contrasts
  run 2_bulk_rnaseq/03_gsea.R               # fgsea, Hallmark + Reactome
  run 2_bulk_rnaseq/04_gsea_subgroups.R     # MC SST- vs SST+
fi
for f in 3_manuscript_analysis/[0-9][0-9]_*; do run "$f"; done
echo "done"
