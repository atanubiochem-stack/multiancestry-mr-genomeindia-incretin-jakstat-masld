#!/usr/bin/env python3
"""Screen Study 2 GLP1R, GIPR, SLC5A2 (+ TMPRSS6, HFE positive controls) HbA1c cis-instruments
against Pan-UKBB EUR Haemoglobin (30020, N=407,994), RDW (30070, N=407,993),
and Reticulocyte count (30250, N=401,345).
"""
import gzip
from pathlib import Path
import pandas as pd

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
ERY_DIR = ROOT / "data/study2/gwas_ery_ext"
QC_CSV = ROOT / "results/study2_arm1/study2_arm1_hba1c_instrument_ery_qc.csv"
OUT_TSV = ROOT / "results/presubmission_audit/s2_retic_rdw_hb_screening.tsv"

qc = pd.read_csv(QC_CSV)
# Exclude chrX G6PD from autosomal Pan-UKBB extract (flag separately)
qc["pos_grch38"] = qc["pos_grch38"].astype(int)
qc["chr_str"] = qc["chr"].astype(str)

# Load each extended erythrocytic dataset keyed by (chr, pos_grch38, ref, alt)
def load_ery(label, fname):
    p = ERY_DIR / fname
    df = pd.read_csv(p, sep="\t", dtype={"chr": str})
    df = df[df["pos_grch38"].notna() & (df["pos_grch38"] != "")].copy()
    df["pos_grch38"] = df["pos_grch38"].astype(float).astype(int)
    lut = {}
    for row in df.itertuples(index=False):
        lut[(row.chr, row.pos_grch38, row.ref, row.alt)] = (row.beta, row.se, row.pval, row.eaf, row.low_conf)
    return lut

traits = {
    "Hb": load_ery("Hb", "EUR_Hb_30020_PanUKBB_GRCh38.tsv.gz"),
    "RDW": load_ery("RDW", "EUR_RDW_30070_PanUKBB_GRCh38.tsv.gz"),
    "Retic": load_ery("Retic", "EUR_Retic_30250_PanUKBB_GRCh38.tsv.gz"),
}

rows = []
for r in qc.itertuples(index=False):
    rec = {
        "target": r.target,
        "locus_role": r.locus_role,
        "rsid": r.rsid,
        "chr": r.chr_str,
        "pos_grch38": r.pos_grch38,
        "EA": r.effect_allele,
        "OA": r.other_allele,
        "eaf_HbA1c": r.eaf,
        "beta_HbA1c": r.beta,
        "p_HbA1c": r.pval,
        "p_MCH": r.p_MCH,
        "p_MCV": r.p_MCV,
        "p_RBC": r.p_RBC,
    }
    ext_ps = []
    for tname, lut in traits.items():
        if r.chr_str == "X":
            rec[f"beta_{tname}"] = None; rec[f"se_{tname}"] = None; rec[f"p_{tname}"] = None; rec[f"lowconf_{tname}"] = "chrX_not_extracted"
            continue
        k_fwd = (r.chr_str, r.pos_grch38, r.other_allele, r.effect_allele) # Pan-UKBB alt=EA, ref=OA
        k_rev = (r.chr_str, r.pos_grch38, r.effect_allele, r.other_allele)
        if k_fwd in lut:
            b, se, pv, eaf, lc = lut[k_fwd]
            rec[f"beta_{tname}"] = b; rec[f"se_{tname}"] = se; rec[f"p_{tname}"] = pv; rec[f"lowconf_{tname}"] = lc
            ext_ps.append(pv)
        elif k_rev in lut:
            b, se, pv, eaf, lc = lut[k_rev]
            rec[f"beta_{tname}"] = -b; rec[f"se_{tname}"] = se; rec[f"p_{tname}"] = pv; rec[f"lowconf_{tname}"] = lc
            ext_ps.append(pv)
        else:
            rec[f"beta_{tname}"] = None; rec[f"se_{tname}"] = None; rec[f"p_{tname}"] = None; rec[f"lowconf_{tname}"] = "missing"
    rec["min_p_ext_ery"] = min(ext_ps) if ext_ps else None
    all_ps = [x for x in [r.p_MCH, r.p_MCV, r.p_RBC] + ext_ps if pd.notna(x)]
    rec["min_p_all6_ery"] = min(all_ps) if all_ps else None
    rec["ext_gw_sig_5e8"] = (min(ext_ps) < 5e-8) if ext_ps else False
    rec["ext_sugg_1e5"] = (min(ext_ps) < 1e-5) if ext_ps else False
    # Bonferroni across 15 drug-target SNPs x 3 new traits = 45 tests -> 1.11e-3
    rec["ext_bonf45_1p11e3"] = (min(ext_ps) < 0.05 / 45) if ext_ps else False
    rows.append(rec)

out = pd.DataFrame(rows)
out.to_csv(OUT_TSV, sep="\t", index=False)
print(f"Saved {OUT_TSV} ({len(out)} rows)\n")
pd.set_option("display.max_columns", 30)
pd.set_option("display.width", 220)
cols = ["target","rsid","p_HbA1c","p_MCH","p_MCV","p_RBC","beta_Hb","p_Hb","beta_RDW","p_RDW","beta_Retic","p_Retic","ext_gw_sig_5e8","ext_bonf45_1p11e3"]
print(out[cols].to_string(index=False))

print("\n=== SUMMARY: DRUG TARGETS (15 SNPs) ===")
dt = out[out["locus_role"] == "Drug Target"]
print("  GW-sig (P<5e-8) on Hb/RDW/Retic:", dt[dt["ext_gw_sig_5e8"]]["rsid"].tolist())
print("  Suggestive (P<1e-5) on Hb/RDW/Retic:", dt[dt["ext_sugg_1e5"]]["rsid"].tolist())
print("  Bonferroni-45 (P<1.11e-3) on Hb/RDW/Retic:", dt[dt["ext_bonf45_1p11e3"]]["rsid"].tolist())
print("  Non-Bonferroni/min ext P among 14 remaining (excl rs8050500):")
dt14 = dt[dt["rsid"] != "rs8050500"]
print("   ", dt14.sort_values("min_p_ext_ery")[["target","rsid","p_Hb","p_RDW","p_Retic","min_p_ext_ery"]].head(6).to_string(index=False))
