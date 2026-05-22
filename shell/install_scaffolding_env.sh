#!/bin/bash

## ============================================================
## Install scaffolding / synteny conda environment
## for the Ardea insignis de novo assembly pipeline
##
## Tools installed:
##   ragtag   – reference-guided scaffolding
##   minimap2 – long-read / assembly alignment
##   syri     – synteny and rearrangement identification
##   plotsr   – synteny visualisation
##   seqkit   – FASTA/Q manipulation utilities
##   pigz     – parallel gzip compression
##
## Date: 2026-05-10
## Author: M. Kapun
## ============================================================

set -euo pipefail

ENV="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/scripts/envs/scaffolding"

echo "[INFO] Creating conda environment at: ${ENV}"

mamba create -y \
    -p "${ENV}" \
    -c bioconda \
    -c conda-forge \
    ragtag \
    minimap2 \
    samtools \
    syri \
    plotsr \
    seqkit \
    pigz

echo ""
echo "[INFO] Verifying installations..."

echo -n "  ragtag   : " && "${ENV}/bin/ragtag.py" --version 2>&1
echo -n "  minimap2 : " && "${ENV}/bin/minimap2" --version 2>&1
echo -n "  syri     : " && "${ENV}/bin/syri" --version 2>&1 || true
echo -n "  plotsr   : " && "${ENV}/bin/plotsr" --version 2>&1 || true
echo -n "  samtools : " && "${ENV}/bin/samtools" --version 2>&1 | head -1
echo -n "  seqkit   : " && "${ENV}/bin/seqkit" version 2>&1
echo -n "  pigz     : " && "${ENV}/bin/pigz" --version 2>&1

echo ""
echo "[DONE] Environment ready: ${ENV}"
