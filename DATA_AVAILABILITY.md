# Data Availability & Attribution (Study 2)

All analyses use aggregate, non-identifiable summary statistics and public allele-frequency releases. Multi-hundred-megabyte raw consortium downloads (`data/study2/raw/`), unpacked 1000 Genomes `.bed/.bim/.fam` panels (`data/ld_ref/`), and raw GenomeIndia matrices (`9768GI_SummaryStats/`, `MAF_83populations/`) are excluded from this repository; every preprocessed GRCh38 *cis*-window input file (`.tsv.gz`) required to reproduce Arm 1 and Arm 2 is included under `data/study2/`.

| Dataset | Role | Accession / Source | Notes & Access |
| :--- | :--- | :--- | :--- |
| **CAD, Stroke, RA** | EUR Outcomes | GWAS Catalog `GCST90132314`, `GCST90104540`, `GCST90132223` | Tabix extracted (`scripts/fetch_study2_tabix_gwas.py`) |
| **BMI, CKD, HF, CRP** | EUR Outcomes / Controls | GWAS Catalog `GCST006900`, `GCST008065`, `GCST009541`, `GCST90029070` | Streamed GRCh38/GRCh37->GRCh38 (`scripts/fetch_study2_stream_and_ukbppp.py`) |
| **UKB-PPP pQTL (`EUR` & `CSA`)** | `IL6R`, `GIPR`, `GLP1R` pQTLs | Synapse: `IL6R` (`syn51470461`/`syn51521409`), `GIPR` (`syn52362780`/`syn52324178`), `GLP1R` (`syn52362042`/`syn52323482`) | Requires free Synapse account; Olink rsID maps `syn51397018`, `syn51397031` |
| **FinnGen Release 13** | EUR Safety & MASLD Outcomes | `finngen_R13_T2D`, `NAFLD`, `AB1_TUBERCULOSIS`, `J10_PNEUMONIA` | Public GCS bucket `finngen-public-data-r13` (`scripts/fetch_study2_tabix_gwas.py`) |
| **Pan-UK Biobank (`EUR` & `CSA`)** | Biomarkers, CBC & SAS Replication | `s3://pan-ukb-us-east-1` (`30750`, `30620`, `30710`, `30000`, `30080`, `30050`, `30040`, `30010`, `21001`, `411.4`, `250.2`, `571.5`, `428.2`, `585.3`, `714.1`, `I63`) | Tabix extracted & lifted GRCh37->GRCh38 |
| **1000 Genomes Phase 3 LD** | Arm 1 & Arm 2 LD | `http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz` | Unpack `EUR` & `SAS` binaries into `data/ld_ref/` |
| **GenomeIndia Overall & 83-Group AF** | Arm 2 Translational Audit | IBDC GenomeIndia (`9768GI_SummaryStats`, `MAF_83populations.tsv`, $N=9,768$ WGS, GRCh38) | Download from [IBDC Portal](https://ibdc.dbt.gov.in/genomeindia/loadindex) |
| **gnomAD v4 (`gnomad_r4`)** | NFE & SAS AF Benchmark | GraphQL API (`https://gnomad.broadinstitute.org/api`) | Queried variants stored in `data/study2/gnomad/gnomad_v4_study2_grch38.tsv.gz`; terms at `https://gnomad.broadinstitute.org/terms` (`.licenses/gnomad_database_LICENSE.txt`) |
| **Ensembl VEP + LOFTEE** | Exonic/Splice pLoF Annotation | Ensembl REST API (`https://rest.ensembl.org`, `LoF=loftee`) | MANE Select transcripts: `GLP1R` (`ENST00000373256`), `GIPR` (`ENST00000590918`), `SLC5A2` (`ENST00000330498`), `IL6R` (`ENST00000368485`), `TYK2` (`ENST00000525621`), `JAK2` (`ENST00000381652`), `HSD17B13` (`ENST00000328546`), `PNPLA3` (`ENST00000216180`), `TMPRSS6` (`ENST00000676104`), `HFE` (`ENST00000357618`); terms at `https://www.ensembl.org/info/about/legal/index.html` (`.licenses/ensembl_database_LICENSE.txt`) |
