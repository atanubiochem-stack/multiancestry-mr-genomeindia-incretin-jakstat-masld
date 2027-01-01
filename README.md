# Multi-Ancestry Drug-Target Mendelian Randomisation and 83-Subpopulation GenomeIndia Translational Audit of Incretin, Hepatic, and Inflammatory Therapeutic Targets

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zenodo DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25404937-blue)](https://doi.org/10.5281/zenodo.25404937)

Reproducible bioinformatics and statistical genomics pipeline (**v2.0.0 — updated 2027-01-01 post-Deep Review**) for **Study 2** (*Diabetes, Obesity and Metabolism*, DOM), AIIMS Kalyani, West Bengal, India.

> Mondal S, Dutta AK. *Multi-Ancestry Drug-Target Mendelian Randomisation and 83-Subpopulation GenomeIndia Translational Audit of Incretin, Hepatic, and Inflammatory Therapeutic Targets* (2026–2027).

---

## What's New in v2.0.0

- **Extended erythrocytic HbA1c confounding audit:** Pan-UKBB EUR Haemoglobin (`30020`), RDW (`30070`), and Reticulocyte (`30250`) screening across `GLP1R`, `GIPR`, `SLC5A2`, and positive controls (`scripts/extensions/fetch_s2_retic_rdw_hb.py`, `run_s2_retic_rdw_hb_screen.py`, `results/presubmission_audit/s2_retic_rdw_hb_screening.tsv`) — uncovering pervasive `SLC5A2` HbA1c–RDW concordance (`r = +0.980`).
- **FinnGen R13 in-sample SuSiE fine-mapping:** Precomputed public credible sets across `NAFLD`, `CIRRHOSIS_BROAD`, `N14_CHRONKIDNEYDIS`, `T2D`, and `K11_CHOLELITH` (`data/ext_finngen_susie/`, `results/presubmission_audit/finngen_r13_insample_susie_loci.tsv`).
- **`MR-link-2` oligogenic pleiotropy-robust sensitivity:** van der Graaf et al. (*Nat Commun* 2025;16:6112) runs (`scripts/extensions/run_mrlink2_oligogenic.py`, `run_mrlink2_extra.py`, `results/presubmission_audit/s2_s3_mrlink2_all.tsv`).
- **External South Asian validation & knockout benchmarks:** Local `Genes & Health` `RandomGlucose`/`Creatinine` MR (`s2_gh_sas_rg_creat_mr.tsv`), `Kim et al. (2026)` British South Asian biallelic pLoF knockout benchmark (`kim2026_st16_18genes.tsv`, `kim2026_st14_18genes.tsv`), and `T2DGGI`/`DIAMANTE` SAS T2D MR replication outputs (`s1_s2_s3_t2dggi_diamante_sas_mr.tsv` — replicating `GIPR` at `OR = 0.213, P = 0.0014`; raw DIAGRAM zips excluded per license).
- **Multi-signal `coloc.susie`, `cisMR-cML-DP` & multinomial Wahlund calibration:** `scripts/run_presubmission_mr_and_susie.R`, `scripts/run_cismr_cml_sensitivity.R`, `scripts/run_presubmission_genomeindia_audit.py`, and `s2_sentinel_wahlund_multinomial_cal.tsv`.
- **Regenerated graphical abstract:** Updated 600-DPI DOM Graphical Abstract (`figures/Graphical_Abstract_DOM_Study2_600dpi.png`) incorporating `GIPR`, demoted `SLC5A2`/RDW framing, and `PNPLA3` allele-frequency precision.

---

## Repository Structure

```text
.
├── study2_preprocess_gwas_loci.py
├── study2_arm1_incretin_inflammatory_mr.R
├── study2_arm2_genomeindia_83subpop_audit.py
├── run_pipeline.sh
├── scripts/
│   ├── fetch_study2_tabix_gwas.py
│   ├── fetch_study2_stream_and_ukbppp.py
│   ├── fetch_study2_gnomad.py
│   ├── annotate_study2_vep.py
│   ├── fetch_presubmission_external_gwas.py
│   ├── run_presubmission_mr_and_susie.R
│   ├── run_cismr_cml_sensitivity.R
│   ├── run_presubmission_genomeindia_audit.py
│   ├── regenerate_fixed_figures.py
│   ├── regenerate_fig_table_revisions.py
│   └── extensions/
│       ├── fetch_s2_retic_rdw_hb.py
│       ├── run_s2_retic_rdw_hb_screen.py
│       ├── run_s2_gh_local_mr.py
│       ├── run_mrlink2_oligogenic.py
│       ├── run_mrlink2_extra.py
│       ├── analyze_ext_finngen_kim_mondal.py
│       ├── extract_t2dggi_diamante.py
│       ├── run_t2dggi_diamante_all3.py
│       └── audit_t2dggi_hits.py
├── data/
│   ├── study2/                                  # 40 GRCh38 GWAS + gnomAD + VEP + gwas_ery_ext (Hb/RDW/Retic)
│   ├── presubmission_gwas/                      # 11 non-UKB replication cis-window .tsv.gz extracts
│   └── ext_finngen_susie/                       # Public FinnGen R13 in-sample SuSiE credible-set extracts
├── results/
│   ├── study2_arm1/                             # Primary Arm 1 outputs
│   ├── study2_arm2/                             # Primary Arm 2 outputs
│   └── presubmission_audit/                     # v2 Deep Review, RDW/Retic/Hb, MR-link-2, SuSiE, Kim 2026 & T2DGGI TSVs
├── figures/
│   └── Graphical_Abstract_DOM_Study2_600dpi.png
├── .licenses/
├── DATA_AVAILABILITY.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE
├── requirements.txt
└── install_r_packages.R
```

## Redistribution Notice

Per consortium terms, raw `DIAGRAM` archives (`Suzuki.Nature2024.T2DGGI.SAS.sumstats.zip`, `Mahajan.NatGen2022.DIAMANTE-SAS.sumstat.zip`), raw `Kim et al. (2026)` supplement workbooks, 1000 Genomes LD binaries, and full GenomeIndia archives are **not redistributed** here. See [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md).

## Contact

**Dr. Atanu Kumar Dutta, MD** (Corresponding Author & PI) — AIIMS Kalyani, West Bengal, India  
Email: `atanu.biochem@aiimskalyani.edu.in` | ORCID: [0000-0002-8413-3454](https://orcid.org/0000-0002-8413-3454)
