# Multi-Ancestry Drug-Target Mendelian Randomisation and 83-Subpopulation GenomeIndia Translational Audit of Incretin, Inflammatory/JAK-STAT, and Hepatic/MASLD Targets

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Reproducible bioinformatics and statistical genomics pipeline for **Study 2**, conducted at the **Department of Biochemistry, All India Institute of Medical Sciences (AIIMS) Kalyani, West Bengal, India (2026)**.

---

## Study Overview

This repository contains the R and Python pipelines, preprocessed GRCh38 *cis*-window datasets (`±200 kb`), gnomAD v4 / Ensembl VEP+LOFTEE reference tables, and all derived tables/figures for:
1. **Target Panel (`8` primary drug targets + `3` erythrocytic HbA1c sensitivity controls, GRCh38):**
   - **Incretin / Metabolic (`3`):** `GLP1R` (`chr6:39,048,562–39,091,303`), `GIPR` (`chr19:45,668,187–45,683,724`), `SLC5A2` (`chr16:31,482,535–31,490,770`)
   - **Inflammatory / JAK-STAT (`3`):** `IL6R` (`chr1:154,405,193–154,469,450`), `TYK2` (`chr19:10,350,528–10,380,608`), `JAK2` (`chr9:4,985,033–5,129,948`)
   - **Hepatic / MASLD (`2`):** `HSD17B13` (`chr4:87,301,953–87,322,948`), `PNPLA3` (`chr22:43,923,761–43,964,488`)
   - **HbA1c Erythrocytic Controls (`3`):** `TMPRSS6` (`chr22:37,065,005–37,110,890`), `HFE` (`chr6:26,087,226–26,098,343`), `G6PD` (`chrX:154,517,825–154,547,584`)
2. **Arm 1 (`study2_arm1_incretin_inflammatory_mr.R`):** Multi-ancestry *cis*-MR (`TwoSampleMR`, `MendelianRandomization::mr_ivw(correl=TRUE)` at $r^2 < 0.001$ and $r^2 < 0.10$), Steiger directionality, Bayesian colocalisation (`coloc.abf`), Pan-UKBB CSA / UKB-PPP SAS replication with Cochran's $Q$ concordance, and explicit **HbA1c erythrocytic confounding sensitivity** (`All-HbA1c` vs `Glycemic-Pure` partitioning against MCH, MCV, and RBC count).
3. **Arm 2 (`study2_arm2_genomeindia_83subpop_audit.py`):** Pan-Indian GenomeIndia (`N = 9,768` WGS) vs gnomAD v4 (`NFE` & `SAS`) allele-frequency audit, 83-subpopulation frequency stratification across linguistic groups, sentinel pharmacogenomic variants (`TYK2` p.Pro1104Ala `rs34536443`, `IL6R` p.Asp358Ala `rs2228145`, `GLP1R` p.Gly168Ser `rs6923761`, `HSD17B13 rs72613567`, `PNPLA3` p.Ile148Met `rs738409`, `TMPRSS6 rs855791`, `HFE rs1800562`), Ensembl VEP + LOFTEE HC pLoF recessive burden, Wahlund homozygosity inflation ($\mathrm{E}[p^2] / p_{\mathrm{pan}}^2$), and 1000G EUR-vs-SAS *cis*-LD transferability.

---

## Repository Structure

```text
.
├── study2_preprocess_gwas_loci.py              # Streaming cis-locus standardiser
├── study2_arm1_incretin_inflammatory_mr.R      # Arm 1 multi-ancestry MR, HbA1c sensitivity & coloc
├── study2_arm2_genomeindia_83subpop_audit.py   # Arm 2 GenomeIndia 83-subpop, pLoF & LD audit
├── run_pipeline.sh                             # Execution workflow
├── scripts/
│   ├── fetch_study2_tabix_gwas.py              # Tabix extractor (GWAS Catalog, FinnGen R13, Pan-UKBB)
│   ├── fetch_study2_stream_and_ukbppp.py       # Streamed GWAS & Synapse UKB-PPP extractor
│   ├── fetch_study2_gnomad.py                  # gnomAD v4 GraphQL batch fetcher
│   └── annotate_study2_vep.py                  # Ensembl REST VEP + LOFTEE HC annotator
├── data/
│   └── study2/
│       ├── gwas/                               # 40 preprocessed GRCh38 cis-window .tsv.gz inputs
│       ├── gnomad/                             # gnomad_v4_study2_grch38.tsv.gz
│       └── genomeindia/                        # study2_loci_vep_loftee.tsv.gz
├── results/
│   ├── study2_arm1/                            # MR, coloc, concordance, HbA1c sensitivity & forest plot (PNG/PDF)
│   └── study2_arm2/                            # GI vs gnomAD, 83-subpop, Wahlund, LD & 4 figures (PNG/PDF)
├── .licenses/                                  # Ensembl & gnomAD legal notice files
├── DATA_AVAILABILITY.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE                                     # MIT License
├── requirements.txt
└── install_r_packages.R
```

---

## Software Requirements

- **Python 3.9+** (tested on `3.11`): `pandas==3.0.6`, `numpy==2.4.6`, `matplotlib==3.11.2`, `pyliftover==0.4.1`, `requests==2.34.2`, `synapseclient==4.15.0` (`pip install -r requirements.txt`)
- **R 4.3+** (tested on `4.6.1`): `data.table`, `dplyr`, `purrr`, `tibble`, `ggplot2`, `R.utils`, `TwoSampleMR`, `MendelianRandomization`, `coloc`, `ieugwasr`, `genetics.binaRies` (`Rscript install_r_packages.R`)
- **PLINK 1.9** (bundled via `genetics.binaRies::get_plink_binary()`, paired with 1000G Phase 3 `EUR` & `SAS` LD panels in `data/ld_ref/`)

See [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md) for all consortium accessions, Synapse IDs, MANE Select transcripts, and Ensembl/gnomAD attribution.

---

## Ethics & License

- **Ethics:** Secondary analysis of anonymized, publicly available summary-level genomic data with an Institutional Ethics Committee (IEC) waiver from AIIMS Kalyani (ICMR National Ethical Guidelines 2017).
- **License:** Released under the [MIT License](LICENSE).

## Contact

**Dr. Atanu Kumar Dutta, MD** (Corresponding Author & Principal Investigator)  
Additional Professor, Department of Biochemistry, AIIMS Kalyani, West Bengal, India  
Email: `atanu.biochem@aiimskalyani.edu.in` | ORCID: [0000-0002-8413-3454](https://orcid.org/0000-0002-8413-3454)

See [CITATION.cff](CITATION.cff) and [.zenodo.json](.zenodo.json) for formal citation metadata.
