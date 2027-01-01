#!/usr/bin/env bash
set -euo pipefail

# Primary Arm 1 & Arm 2 pipeline (v1)
python study2_preprocess_gwas_loci.py
Rscript study2_arm1_incretin_inflammatory_mr.R
python study2_arm2_genomeindia_83subpop_audit.py

# v2.0.0 Post-review multi-signal & extension pipelines
Rscript scripts/run_presubmission_mr_and_susie.R
Rscript scripts/run_cismr_cml_sensitivity.R
python scripts/run_presubmission_genomeindia_audit.py
python scripts/extensions/fetch_s2_retic_rdw_hb.py
python scripts/extensions/run_s2_retic_rdw_hb_screen.py
python scripts/extensions/run_s2_gh_local_mr.py
python scripts/extensions/run_mrlink2_oligogenic.py
python scripts/extensions/run_mrlink2_extra.py

# Optional: after placing licensed DIAGRAM zips in data/ext_t2dggi/
# python scripts/extensions/extract_t2dggi_diamante.py
# python scripts/extensions/run_t2dggi_diamante_all3.py
# python scripts/extensions/audit_t2dggi_hits.py
