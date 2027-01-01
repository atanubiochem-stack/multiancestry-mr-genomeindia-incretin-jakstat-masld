#!/usr/bin/env python3
"""Run zero-UKB Genes & Health SAS (Jacobs 2024) MR checks for Study 2 loci using
already-complete local extracts: Creatinine (GCST90448603) and Random Glucose (GCST90448611),
paired with EUR discovery weights (EUR-proj., 0% overlap) and SAS de novo IL6R (rs12133641).
Also summarize Kim et al. 2026 ST14/ST16 + ST12 key associations.
"""
import math
from pathlib import Path
import pandas as pd, numpy as np

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
s2_inst = pd.read_csv(ROOT / "results/study2_arm1/study2_arm1_instruments.csv")
# Primary r2<0.001 + r2<0.10 sets
gh_rg = pd.read_csv(ROOT / "data/presubmission_gwas/SAS_GH_RandomGlucose_GCST90448611_GRCh38.tsv.gz", sep="\t")
gh_cr = pd.read_csv(ROOT / "data/presubmission_gwas/SAS_GH_Creatinine_GCST90448603_GRCh38.tsv.gz", sep="\t")
print("GH RG cols:", list(gh_rg.columns), "rows:", len(gh_rg))
print("GH CR cols:", list(gh_cr.columns), "rows:", len(gh_cr))

def ivw_mr(exp_df, out_df, flip_lower=True):
    m = exp_df.merge(out_df, on="rsid", suffixes=("_e", "_o"))
    rows = []
    for r in m.itertuples(index=False):
        ea_e, oa_e = str(r.effect_allele_e).upper(), str(r.other_allele_e).upper()
        ea_o, oa_o = str(r.effect_allele_o).upper(), str(r.other_allele_o).upper()
        if ea_e == ea_o and oa_e == oa_o: by = r.beta_o
        elif ea_e == oa_o and oa_e == ea_o: by = -r.beta_o
        else: continue
        bx = -r.beta_e if flip_lower else r.beta_e
        rows.append((r.rsid, bx, r.se_e, by, r.se_o))
    if not rows: return None
    bxs = np.array([x[1] for x in rows])
    bys = np.array([x[3] for x in rows])
    seys = np.array([x[4] for x in rows])
    w = (bxs ** 2) / (seys ** 2)
    b_ivw = float(np.sum(w * (bys / bxs)) / np.sum(w))
    se_ivw = float(math.sqrt(1.0 / np.sum(w)))
    # Random effects if >1 and Q > k-1
    k = len(rows)
    if k > 1:
        q = float(np.sum(w * ((bys / bxs - b_ivw) ** 2)))
        if q > (k - 1):
            se_ivw *= math.sqrt(q / (k - 1))
    else:
        q = 0.0
    z = b_ivw / se_ivw
    p = math.erfc(abs(z) / math.sqrt(2))
    return {"k": k, "snps": ";".join(x[0] for x in rows), "beta": b_ivw, "se": se_ivw,
            "ci_low": b_ivw - 1.96 * se_ivw, "ci_high": b_ivw + 1.96 * se_ivw, "pval": p, "Q": q}

out_rows = []
for (tgt, anc, lds, exp_nm), grp in s2_inst.groupby(["target", "ancestry", "ld_setting", "exposure"]):
    if lds != "r2_0.001": continue
    for oname, odf in [("GH_SAS_RandomGlucose", gh_rg), ("GH_SAS_Creatinine", gh_cr)]:
        # For RandomGlucose test GLP1R, GIPR, SLC5A2, PNPLA3, HSD17B13, IL6R
        res = ivw_mr(grp, odf, flip_lower=True)
        if res:
            res.update({"target": tgt, "ancestry": anc, "exposure": exp_nm, "outcome": oname})
            out_rows.append(res)
# Also SLC5A2 4-SNP (excl rs8050500)
s5_4 = s2_inst[(s2_inst["target"]=="SLC5A2") & (s2_inst["ld_setting"]=="r2_0.10") & (s2_inst["rsid"]!="rs8050500")]
for oname, odf in [("GH_SAS_RandomGlucose", gh_rg), ("GH_SAS_Creatinine", gh_cr)]:
    res = ivw_mr(s5_4, odf, flip_lower=True)
    if res:
        res.update({"target": "SLC5A2_4SNP_excl_rs8050500", "ancestry": "EUR", "exposure": "HbA1c_4SNP", "outcome": oname})
        out_rows.append(res)

df_out = pd.DataFrame(out_rows)
out_p = ROOT / "results/presubmission_audit/s2_gh_sas_rg_creat_mr.tsv"
df_out.to_csv(out_p, sep="\t", index=False)
print(f"\nSaved {out_p} ({len(df_out)} rows):")
print(df_out[["target","ancestry","outcome","k","beta","ci_low","ci_high","pval"]].to_string(index=False))
