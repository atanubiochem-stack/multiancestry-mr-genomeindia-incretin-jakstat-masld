#!/usr/bin/env python3
"""Run MR-link-2 (van der Graaf et al., Nat Commun 2025;16:6112) on Study 2 & Study 3
oligogenic and benchmark cis-loci using 1000 Genomes v3 EUR LD reference (n=503).
Explicitly removes palindromic SNPs and flags external 1000G LD-mismatch caveat!
"""
import os, subprocess, sys
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
MRLINK_PY = ROOT / "scratch/mrlink2_src/mrlink2-main/mr_link_2_standalone.py"
REF_BED = ROOT / "data/ld_ref/EUR"
TMP_DIR = ROOT / "scratch/mrlink2_runs"
TMP_DIR.mkdir(parents=True, exist_ok=True)
OUT_TSV = ROOT / "results/presubmission_audit/s2_s3_mrlink2_oligogenic.tsv"
PLINK_DIR = r"C:\Users\Dr. Atanu Dutta\AppData\Local\Programs\R\R-4.6.1\library\genetics.binaRies\bin"

# Load EUR.bim rsID -> (chr, pos37, a1, a2) ONLY for chromosomes needed (1, 2, 6, 10, 16, 19, 22)
NEED_CHRS = {"1", "2", "6", "10", "16", "19", "22"}
print("Loading 1000G v3 EUR.bim for target chromosomes...", flush=True)
bim_lut = {}
with open(str(REF_BED) + ".bim", "r") as f:
    for line in f:
        c, rsid, _, pos, a1, a2 = line.split()
        if c in NEED_CHRS and rsid.startswith("rs"):
            bim_lut[rsid] = (c, int(pos), a1, a2)
print(f"  Loaded {len(bim_lut):,} rsIDs", flush=True)

PAL = {("A","T"),("T","A"),("C","G"),("G","C")}

# (study, label, exp_file, exp_n, out_file, out_n, chr, center_pos38, half_win, no_excl_hla)
# Wait: better specify center_pos37 directly for each gene (hg19)!
PAIRS = [
    ("Study 2", "GIPR_HbA1c_to_T2D_FinnGenR13", "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", 400825,
     "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", 486019, "19", 46179230, 250000, False),
    ("Study 2", "GLP1R_HbA1c_to_T2D_FinnGenR13", "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", 400825,
     "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", 486019, "6", 39036046, 250000, False),
    ("Study 2", "SLC5A2_HbA1c_to_CKD_Wuttke2019", "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", 400825,
     "data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz", 318839, "16", 31498252, 250000, False),
    ("Study 2", "PNPLA3_ALT_to_MASLD_FinnGenR13", "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", 400822,
     "data/study2/gwas/EUR_MASLD_FinnGenR13_GRCh38.tsv.gz", 500186, "22", 44324800, 250000, False),
    ("Study 3", "MTHFR_Folate_to_Hcy_GME", "data/study3/gwas/EUR_Folate_GCST90012742_GRCh38.tsv.gz", 5998,
     "data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz", 5727, "1", 11856000, 250000, False),
    ("Study 3", "CUBN_B12_to_Hcy_GME", "data/study3/gwas/EUR_VitaminB12_GCST90012772_GRCh38.tsv.gz", 19415,
     "data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz", 5727, "10", 17000000, 250000, False),
    ("Study 3", "HFE_MCH_to_HbA1c_MAGIC", "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz", 407992,
     "data/presubmission_gwas/MAGIC_HbA1c_EUR_GCST90002244_GRCh38.tsv.gz", 146806, "6", 26093141, 250000, True),
    ("Study 3", "HFE_HbA1c_to_T2D_FinnGenR13", "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", 400825,
     "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", 486019, "6", 26093141, 250000, True),
    ("Study 3", "TMPRSS6_MCH_to_HbA1c_MAGIC", "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz", 407992,
     "data/presubmission_gwas/MAGIC_HbA1c_EUR_GCST90002244_GRCh38.tsv.gz", 146806, "22", 37483987, 250000, False),
    ("Study 3", "UGT1A1_BiliNonUKB_to_Cholelith_FG13", "data/study3/gwas/EUR_TotalBilirubin_PMID33441150_GRCh38.tsv.gz", 56577,
     "data/study3/gwas/EUR_Cholelithiasis_FinnGenR13_GRCh38.tsv.gz", 500000, "2", 234668879, 250000, False),
]

def prep_file(src_path, n_val, target_chr, lo37, hi37, out_path):
    df = pd.read_csv(src_path, sep="\t", dtype={"chr": str, "rsid": str})
    df = df[df["chr"] == target_chr].copy()
    recs = []
    for r in df.itertuples(index=False):
        rs = r.rsid
        if not isinstance(rs, str) or rs not in bim_lut: continue
        bc, bp, ba1, ba2 = bim_lut[rs]
        if bc != target_chr or not (lo37 <= bp <= hi37): continue
        ea, oa = str(r.effect_allele).upper(), str(r.other_allele).upper()
        if len(ea) != 1 or len(oa) != 1 or (ea, oa) in PAL: continue
        if {ea, oa} != {ba1, ba2}: continue
        if pd.isna(r.beta) or pd.isna(r.se) or r.se <= 0 or pd.isna(r.pval): continue
        z = float(r.beta) / float(r.se)
        if not np.isfinite(z): continue
        recs.append((rs, bc, bp, ea, oa, float(r.beta), float(r.se), z, max(float(r.pval), 1e-300), int(n_val)))
    od = pd.DataFrame(recs, columns=["pos_name","chromosome","position","effect_allele","reference_allele","beta","se","z","pval","n_iids"])
    od = od.drop_duplicates(subset=["pos_name"]).sort_values("position")
    od.to_csv(out_path, sep="\t", index=False)
    return od

env = os.environ.copy()
env["PATH"] = PLINK_DIR + os.pathsep + env.get("PATH", "")

results = []
for study, label, ef, en, of, on, ch, c37, hw, no_hla in PAIRS:
    lo37, hi37 = c37 - hw, c37 + hw
    ep = TMP_DIR / f"{label}_exp.tsv"
    op = TMP_DIR / f"{label}_out.tsv"
    res_p = TMP_DIR / f"{label}_res.tsv"
    print(f"\n>>> [{study}] {label} ({ch}:{lo37}-{hi37}, no_hla={no_hla})", flush=True)
    edf = prep_file(ROOT / ef, en, ch, lo37, hi37, ep)
    odf = prep_file(ROOT / of, on, ch, lo37, hi37, op)
    # Harmonize shared SNP set for MR-link-2
    shared = set(edf["pos_name"]) & set(odf["pos_name"])
    print(f"  exp_snps={len(edf)} out_snps={len(odf)} shared={len(shared)}", flush=True)
    if len(shared) < 20:
        results.append({"study": study, "label": label, "status": f"SKIPPED_low_overlap_{len(shared)}"})
        continue
    # Pass exact shared region bounds
    r_lo = int(min(edf[edf["pos_name"].isin(shared)]["position"])) - 100
    r_hi = int(max(edf[edf["pos_name"].isin(shared)]["position"])) + 100
    cmd = [
        sys.executable, str(MRLINK_PY),
        "--reference_bed", str(REF_BED),
        "--sumstats_exposure", str(ep),
        "--sumstats_outcome", str(op),
        "--prespecified_regions", f"{ch}:{r_lo}-{r_hi}",
        "--maf_threshold", "0.01",
        "--var_explained_grid", "0.99", "0.95",
        "--out", str(res_p),
    ]
    if no_hla:
        cmd.append("--no_exclude_hla")
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180)
    if res_p.exists() and res_p.stat().st_size > 10:
        rdf = pd.read_csv(res_p, sep="\t")
        for row in rdf.to_dict(orient="records"):
            row["study"] = study
            row["label"] = label
            row["ld_ref_caveat"] = "1000G v3 EUR (n=503); external LD mismatch caveat applies"
            row["status"] = "OK"
            results.append(row)
        print("  OK:\n" + rdf[["region","var_explained","m_snps_overlap","alpha","se(alpha)","p(alpha)","sigma_y","p(sigma_y)"]].to_string(index=False), flush=True)
    else:
        print(f"  FAILED/NO_EST rc={proc.returncode} stderr={proc.stderr[-300:]} stdout={proc.stdout[-300:]}", flush=True)
        # Check _no_estimate
        ne = Path(str(res_p) + "_no_estimate")
        if ne.exists(): print("  no_estimate:", ne.read_text()[:300], flush=True)
        results.append({"study": study, "label": label, "status": f"NO_EST_rc{proc.returncode}"})

out_df = pd.DataFrame(results)
out_df.to_csv(OUT_TSV, sep="\t", index=False)
print(f"\nSAVED {OUT_TSV} ({len(out_df)} rows)", flush=True)
