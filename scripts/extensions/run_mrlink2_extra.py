#!/usr/bin/env python3
"""Extra MR-link-2 verification pairs: IL6R->RA, GIPR pQTL->T2D, TMPRSS6 HbA1c->T2D,
TMPRSS6 MCH->MAGIC FG, HFE MCH->MAGIC FG, UGT1A1 BiliNonUKB->CAD.
"""
import os, subprocess, sys
from pathlib import Path
import pandas as pd, numpy as np

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
MRLINK_PY = ROOT / "scratch/mrlink2_src/mrlink2-main/mr_link_2_standalone.py"
REF_BED = ROOT / "data/ld_ref/EUR"
TMP_DIR = ROOT / "scratch/mrlink2_runs"
OUT_PREV = ROOT / "results/presubmission_audit/s2_s3_mrlink2_oligogenic.tsv"
OUT_EXTRA = ROOT / "results/presubmission_audit/s2_s3_mrlink2_extra.tsv"
PLINK_DIR = r"C:\Users\Dr. Atanu Dutta\AppData\Local\Programs\R\R-4.6.1\library\genetics.binaRies\bin"

NEED_CHRS = {"1", "2", "6", "19", "22"}
bim_lut = {}
with open(str(REF_BED) + ".bim", "r") as f:
    for line in f:
        c, rsid, _, pos, a1, a2 = line.split()
        if c in NEED_CHRS and rsid.startswith("rs"):
            bim_lut[rsid] = (c, int(pos), a1, a2)

PAL = {("A","T"),("T","A"),("C","G"),("G","C")}

PAIRS = [
    ("Study 2", "GIPR_pQTL_to_T2D_FinnGenR13", "data/study2/gwas/EUR_GIPR_UKBPPP_GRCh38.tsv.gz", 34557,
     "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", 486019, "19", 46179230, 250000, False),
    ("Study 2", "IL6R_pQTL_to_RA_Ishigaki2022", "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz", 34557,
     "data/study2/gwas/EUR_RA_Ishigaki2022_GRCh38.tsv.gz", 97173, "1", 154415000, 250000, False),
    ("Study 3", "TMPRSS6_HbA1c_to_T2D_FinnGenR13", "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", 400825,
     "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", 486019, "22", 37483987, 250000, False),
    ("Study 3", "TMPRSS6_MCH_to_FG_MAGIC", "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz", 407992,
     "data/presubmission_gwas/MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz", 200622, "22", 37483987, 250000, False),
    ("Study 3", "HFE_MCH_to_FG_MAGIC", "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz", 407992,
     "data/presubmission_gwas/MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz", 200622, "6", 26093141, 250000, True),
    ("Study 3", "UGT1A1_BiliNonUKB_to_CAD_Aragam", "data/study3/gwas/EUR_TotalBilirubin_PMID33441150_GRCh38.tsv.gz", 56577,
     "data/study3/gwas/EUR_CAD_Aragam2022_GRCh38.tsv.gz", 1165690, "2", 234668879, 250000, False),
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
    print(f"\n>>> [{study}] {label}", flush=True)
    edf = prep_file(ROOT / ef, en, ch, lo37, hi37, ep)
    odf = prep_file(ROOT / of, on, ch, lo37, hi37, op)
    shared = set(edf["pos_name"]) & set(odf["pos_name"])
    print(f"  shared={len(shared)}", flush=True)
    if len(shared) < 20:
        results.append({"study": study, "label": label, "status": f"SKIPPED_{len(shared)}"})
        continue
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
    if no_hla: cmd.append("--no_exclude_hla")
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180)
    if res_p.exists() and res_p.stat().st_size > 10:
        rdf = pd.read_csv(res_p, sep="\t")
        for row in rdf.to_dict(orient="records"):
            row["study"] = study; row["label"] = label
            row["ld_ref_caveat"] = "1000G v3 EUR (n=503); external LD mismatch caveat applies"
            row["status"] = "OK"; results.append(row)
        print(rdf[["region","var_explained","m_snps_overlap","alpha","se(alpha)","p(alpha)","sigma_y","p(sigma_y)"]].to_string(index=False), flush=True)
    else:
        print(f"  NO_EST rc={proc.returncode} {proc.stdout[-200:]}", flush=True)
        results.append({"study": study, "label": label, "status": f"NO_EST_rc{proc.returncode}"})

df_e = pd.DataFrame(results)
df_e.to_csv(OUT_EXTRA, sep="\t", index=False)
df_all = pd.concat([pd.read_csv(OUT_PREV, sep="\t"), df_e], ignore_index=True)
df_all.to_csv(ROOT / "results/presubmission_audit/s2_s3_mrlink2_all.tsv", sep="\t", index=False)
print(f"\nSAVED combined s2_s3_mrlink2_all.tsv ({len(df_all)} rows)", flush=True)
