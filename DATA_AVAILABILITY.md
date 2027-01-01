# Data Availability & Attribution (Study 2 — v2.0.0)

All analyses use aggregate, non-identifiable summary statistics and public allele-frequency releases. Multi-hundred-megabyte raw consortium downloads, unpacked 1000 Genomes binaries, raw GenomeIndia matrices, and license-restricted third-party archives are excluded; compact cis-window inputs and derived summary tables are included below.

| Dataset | Role | Accession / Source | Notes & Redistribution Status |
| :--- | :--- | :--- | :--- |
| **CAD, Stroke, RA** | EUR Outcomes | GWAS Catalog `GCST90132314`, `GCST90104540`, `GCST90132223` (Ishigaki et al. 2022) | Cis-windows included (`data/study2/gwas/`) |
| **BMI, CKD, HF, CRP, eGFR** | EUR Outcomes / Controls | `GCST006900`, `GCST008065`, `GCST008059`, `GCST009541`, `GCST90029070` | Cis-windows included |
| **MASLD / Liver Fat (non-UKB)** | EUR Hepatic Replication (v2) | Anstee `GCST90011885`, UKB MRI-PDFF `GCST90566817`, FinnGen R13 `NAFLD` / `CIRRHOSIS_BROAD` / `N14_CHRONKIDNEYDIS` | Cis-windows included (`data/presubmission_gwas/`) |
| **UKB-PPP pQTL (`EUR` & `CSA`)** | `IL6R`, `GIPR`, `GLP1R` pQTLs | Synapse: `IL6R` (`syn51470461`/`syn51521409`), `GIPR` (`syn52362780`/`syn52324178`), `GLP1R` (`syn52362042`/`syn52323482`) | Cis-windows included |
| **FinnGen Release 13 + SuSiE** | EUR Endpoints & In-Sample Fine-Mapping | `T2D`, `NAFLD`, `CIRRHOSIS_BROAD`, `N14_CHRONKIDNEYDIS`, `AB1_TUBERCULOSIS`, `J10_PNEUMONIA`, `K11_CHOLELITH` | Public GCS bucket; SuSiE extracts in `data/ext_finngen_susie/` |
| **Pan-UKBB EUR Extended CBC** | Erythrocytic Screening (v2) | `30020` (Hb), `30070` (RDW), `30250` (Reticulocyte) | Cis-windows included (`data/study2/gwas_ery_ext/`) |
| **Pan-UKBB (`EUR` & `CSA`)** | Primary Biomarkers, CBC & SAS | `s3://pan-ukb-us-east-1` (`30750`, `30620`, `30710`, `30000`, `30080`, `30050`, `30040`, `30010`, `21001`, `411.4`, `250.2`, `571.5`, `428.2`, `585.3`, `714.1`, `I63`) | Cis-windows included |
| **Genes & Health SAS (`RG`, `Creat`)** | Non-UKB SAS Controls (v2) | `GCST90448611`, `GCST90448603` | Cis-windows included (`data/presubmission_gwas/`) |
| **T2DGGI SAS T2D** | SAS T2D Replication (v2) | Suzuki et al., *Nature* 2024 (`10.1038/s41586-024-07019-6`; DIAGRAM) | **Raw zip excluded per DIAGRAM terms**; compact MR results in `results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv` |
| **DIAMANTE SAS T2D** | SAS T2D Replication (v2) | Mahajan et al., *Nat Genet* 2022 (`10.1038/s41588-022-01058-3`; DIAGRAM) | **Raw zip excluded per DIAGRAM terms**; compact MR results in `results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv` |
| **British South Asian Knockouts** | Knockout Benchmark (v2) | Kim et al., *Nat Genet* 2026 (`10.1038/s41588-026-02546-6`; 44,028 G&H exomes) | Raw `MOESM4_ESM.xlsx` excluded; 18-gene summaries in `results/presubmission_audit/kim2026_st16_18genes.tsv` & `kim2026_st14_18genes.tsv` |
| **1000 Genomes Phase 3 LD** | Arm 1, SuSiE, cML & MR-link-2 | `http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz` | Excluded (~8 GB); place in `data/ld_ref/` |
| **GenomeIndia Overall & 83-Group AF** | Arm 2 Translational Audit | IBDC GenomeIndia (`9768GI_SummaryStats`, `MAF_83populations.tsv`, *N* = 9,768 WGS) | Excluded (~31 GB); [IBDC Portal](https://ibdc.dbt.gov.in/genomeindia/loadindex) |
| **GenomeIndia Phenotypes** | Ecological Concordance | IBDC GIPheno (`https://ibdc.dbt.gov.in/gipheno/`) | Public aggregate summaries; Mondal et al. (2026) raw `media-1.xlsx` excluded |
| **gnomAD v4 & Ensembl VEP/LOFTEE** | AF & pLoF Annotation | `gnomad_r4` GraphQL API & Ensembl REST API | Queried subsets included (`data/study2/gnomad/`, `data/study2/genomeindia/`) |
