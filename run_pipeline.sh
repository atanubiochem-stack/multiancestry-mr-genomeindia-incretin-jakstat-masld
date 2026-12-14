#!/usr/bin/env bash
set -euo pipefail

# 1. Inspect cis-window preprocessor CLI
python3 study2_preprocess_gwas_loci.py --help

# 2. Run Arm 1 (EUR discovery, SAS replication, MASLD & HbA1c erythrocytic sensitivity)
# Requires 1000G Phase 3 EUR & SAS LD files in data/ld_ref/
Rscript study2_arm1_incretin_inflammatory_mr.R

# 3. Run Arm 2 (GenomeIndia N=9,768 + 83-subpop audit, LOFTEE pLoF burden, Wahlund & LD)
# Requires GenomeIndia 9768GI_SummaryStats/ and MAF_83populations/MAF_83populations.tsv
python3 study2_arm2_genomeindia_83subpop_audit.py
