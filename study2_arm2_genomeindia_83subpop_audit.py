#!/usr/bin/env python3
"""
Study 2 — Arm 2 (Pan-Indian & 83-Subpopulation GenomeIndia Audit)
Targets:
  - Incretin / Metabolic:    GLP1R, GIPR, SLC5A2
  - Inflammatory / JAK-STAT: IL6R, TYK2, JAK2
  - Hepatic / MASLD:         HSD17B13, PNPLA3
  - Erythrocytic Controls:   TMPRSS6, HFE, G6PD

Sentinels (Autosomal in GenomeIndia 9,768 WGS + MAF_83populations):
  - TYK2     rs34536443 (chr19:10352442 G>C, p.Pro1104Ala)
  - IL6R     rs2228145  (chr1:154454494 A>C, p.Asp358Ala)
  - GLP1R    rs6923761  (chr6:39066296 G>A, p.Gly168Ser)
  - HSD17B13 rs72613567 (chr4:87310240 T>TA, splice donor indel)
  - PNPLA3   rs738409   (chr22:43928847 C>G, p.Ile148Met)
  - TMPRSS6  rs855791   (chr22:37066896 A>G, p.Val736Ala)
  - HFE      rs1800562  (chr6:26092913 G>A, p.Cys282Tyr)
Plus chrX sentinel (gnomAD v4 NFE/SAS; GenomeIndia open-access release is autosomes chr1-22 only):
  - G6PD     rs5030868  (chrX:154534419 G>A, Mediterranean)

Outputs in results/study2_arm2/:
  - study2_arm2_af_audit.tsv
  - study2_arm2_plof_gene_summary.tsv
  - study2_arm2_83subpop_variant_summary.tsv
  - study2_arm2_83subpop_sentinel_profiles.tsv
  - study2_arm2_wahlund_homozygosity.tsv
  - study2_arm2_ld_transferability.tsv
  - study2_arm2_gi_vs_gnomad_af.{png,pdf}
  - study2_arm2_sentinel_83subpop.{png,pdf}
  - study2_arm2_erythrocytic_83subpop.{png,pdf}
  - study2_arm2_plof_wahlund_ld.{png,pdf}
"""

from __future__ import annotations

import argparse
import gzip
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


GENE_LOCI: Dict[str, Tuple[str, int, int, str]] = {
    "GLP1R":    ("6",  39048562,  39091303,  "Incretin/Metabolic"),
    "GIPR":     ("19", 45668187,  45683724,  "Incretin/Metabolic"),
    "SLC5A2":   ("16", 31482535,  31490770,  "Incretin/Metabolic"),
    "IL6R":     ("1",  154405193, 154469450, "Inflammatory/JAK-STAT"),
    "TYK2":     ("19", 10350528,  10380608,  "Inflammatory/JAK-STAT"),
    "JAK2":     ("9",  4985033,   5129948,   "Inflammatory/JAK-STAT"),
    "HSD17B13": ("4",  87301953,  87322948,  "Hepatic/MASLD"),
    "PNPLA3":   ("22", 43923761,  43964488,  "Hepatic/MASLD"),
    "TMPRSS6":  ("22", 37065005,  37110890,  "Erythrocytic/HbA1c Control"),
    "HFE":      ("6",  26087226,  26098343,  "Erythrocytic/HbA1c Control"),
    "G6PD":     ("X",  154517825, 154547584, "Erythrocytic/HbA1c Control"),
}

SENTINEL_VARIANTS = [
    {"gene": "TYK2",     "rsid": "rs34536443", "chr": "19", "pos_grch38": 10352442,  "ref": "G", "alt": "C",  "panel": "target", "note": "p.Pro1104Ala (TB risk)"},
    {"gene": "IL6R",     "rsid": "rs2228145",  "chr": "1",  "pos_grch38": 154454494, "ref": "A", "alt": "C",  "panel": "target", "note": "p.Asp358Ala (sIL-6R)"},
    {"gene": "GLP1R",    "rsid": "rs6923761",  "chr": "6",  "pos_grch38": 39066296,  "ref": "G", "alt": "A",  "panel": "target", "note": "p.Gly168Ser (incretin)"},
    {"gene": "HSD17B13", "rsid": "rs72613567", "chr": "4",  "pos_grch38": 87310240,  "ref": "T", "alt": "TA", "panel": "target", "note": "Splice donor (MASLD)"},
    {"gene": "PNPLA3",   "rsid": "rs738409",   "chr": "22", "pos_grch38": 43928847,  "ref": "C", "alt": "G",  "panel": "target", "note": "p.Ile148Met (MASLD)"},
    {"gene": "TMPRSS6",  "rsid": "rs855791",   "chr": "22", "pos_grch38": 37066896,  "ref": "A", "alt": "G",  "panel": "ery",    "note": "p.Val736Ala (HbA1c/iron)"},
    {"gene": "HFE",      "rsid": "rs1800562",  "chr": "6",  "pos_grch38": 26092913,  "ref": "G", "alt": "A",  "panel": "ery",    "note": "p.Cys282Tyr (iron/HbA1c)"},
    {"gene": "G6PD",     "rsid": "rs5030868",  "chr": "X",  "pos_grch38": 154534419, "ref": "G", "alt": "A",  "panel": "ery",    "note": "Mediterranean (chrX)"},
]

GI_LANG_MAP = {
    "AA": "Austroasiatic",
    "DR": "Dravidian",
    "IE": "Indo-European",
    "TB": "Tibeto-Burman",
}

GI_ZONE_MAP = {
    "BPV": "Brahmaputra Valley",
    "CHR": "Central Himalayas",
    "ECP": "Eastern Coastal Plains",
    "EGH": "Eastern Ghats",
    "EPL": "Eastern Plateau",
    "ERP": "Eastern Riverine Plains",
    "NCH": "N. Central Highlands",
    "NDN": "North Deccan",
    "NER": "North Eastern Range",
    "NGH": "Nilgiri Hills",
    "NRP": "N. Riverine Plains",
    "SCH": "S. Central Highlands",
    "SDN": "South Deccan",
    "WCP": "W. Coastal Plains",
    "WGH": "Western Ghats",
    "WHR": "Western Himalayas",
    "WPL": "Western Plains",
}

LANG_PALETTE = {
    "Indo-European":   "#1B4F72",
    "Dravidian":       "#B03A2E",
    "Austroasiatic":   "#1E8449",
    "Tibeto-Burman":   "#7D3C98",
    "Isolate / Other": "#B9770E",
}

GENE_COLORS = {
    "GLP1R":    "#1B4F72",
    "GIPR":     "#2E86C1",
    "SLC5A2":   "#1E8449",
    "HSD17B13": "#117864",
    "PNPLA3":   "#D35400",
    "IL6R":     "#B03A2E",
    "TYK2":     "#7D3C98",
    "JAK2":     "#B9770E",
    "TMPRSS6":  "#566573",
    "HFE":      "#7F8C8D",
    "G6PD":     "#2C3E50",
}


def expand_gi_pop_code(code: str) -> Tuple[str, str]:
    if code == "CAO.frq":
        return ("Isolate / Other", "African-Origin Admixed Outgroup (CAO.frq)")
    parts = code.split("_")
    if len(parts) != 4:
        return ("Other", code)
    lang_c, zone_c, type_c, num_c = parts
    lang = GI_LANG_MAP.get(lang_c, lang_c)
    zone = GI_ZONE_MAP.get(zone_c, zone_c)
    ptype = "Tribal" if type_c == "1" else "Non-Tribal"
    return (lang, f"{lang} · {zone} ({ptype} {num_c}) ({code})")


def load_arm1_variants(instruments_csv: Path, coloc_csv: Path) -> List[dict]:
    items: Dict[Tuple[str, str], dict] = {}
    for sv in SENTINEL_VARIANTS:
        key = (sv["gene"], sv["rsid"])
        items[key] = {
            "gene": sv["gene"], "rsid": sv["rsid"], "chr": sv["chr"],
            "pos_grch38": sv["pos_grch38"], "role": "Sentinel Pharmacogenomic",
            "note": sv["note"], "eaf_eur": np.nan, "effect_allele": sv["alt"],
            "other_allele": sv["ref"],
        }

    if instruments_csv.exists():
        df_i = pd.read_csv(instruments_csv)
        df_i = df_i[df_i["ancestry"] == "EUR"].sort_values(["ld_setting", "pval"])
        for _, r in df_i.iterrows():
            gene = str(r["target"])
            rsid = str(r["rsid"])
            if gene not in GENE_LOCI:
                continue
            key = (gene, rsid)
            if key in items:
                if "MR" not in items[key]["role"]:
                    items[key]["role"] += " + MR instrument"
                items[key]["eaf_eur"] = float(r["eaf"]) if pd.notna(r["eaf"]) else np.nan
                continue
            items[key] = {
                "gene": gene, "rsid": rsid, "chr": str(r["chr"]),
                "pos_grch38": int(float(r["pos_grch38"])),
                "role": "MR instrument (r2<0.001)" if r["ld_setting"] == "r2_0.001" else "MR instrument (r2<0.10)",
                "note": str(r["exposure"]),
                "eaf_eur": float(r["eaf"]) if pd.notna(r["eaf"]) else np.nan,
                "effect_allele": str(r["effect_allele"]).upper(),
                "other_allele": str(r["other_allele"]).upper(),
            }

    if coloc_csv.exists():
        df_c = pd.read_csv(coloc_csv)
        df_c = df_c[(df_c["ancestry"] == "EUR") & (df_c["PP.H4"] >= 0.50)]
        for _, r in df_c.iterrows():
            gene = str(r["target"])
            rsid = str(r["lead_snp"])
            if gene not in GENE_LOCI or not rsid.startswith("rs"):
                continue
            c = GENE_LOCI[gene][0]
            pos = int(float(r["lead_pos_grch38"]))
            key = (gene, rsid)
            if key in items:
                if "Coloc" not in items[key]["role"]:
                    items[key]["role"] += " + Coloc lead"
            else:
                items[key] = {
                    "gene": gene, "rsid": rsid, "chr": c, "pos_grch38": pos,
                    "role": f"Coloc lead ({r['outcome']}, PP.H4={r['PP.H4']:.2f})",
                    "note": str(r["outcome"]), "eaf_eur": np.nan,
                    "effect_allele": "", "other_allele": "",
                }
    return list(items.values())


def load_pan_gi_map(positions_by_chr: Dict[str, Set[int]], gi_dir: Path) -> Dict[Tuple[str, int], Tuple[str, str, float]]:
    out: Dict[Tuple[str, int], Tuple[str, str, float]] = {}
    for c, pos_set in sorted(positions_by_chr.items()):
        fp = gi_dir / f"GI_9768_CBR-NIBMG_JointCall_AF_chr{c}.tsv"
        if not fp.exists() or not pos_set:
            continue
        max_p = max(pos_set)
        min_p = min(pos_set)
        with open(fp, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                try:
                    pos = int(p[1])
                except ValueError:
                    continue
                if pos < min_p:
                    continue
                if pos > max_p:
                    break
                if pos in pos_set:
                    ref = p[3].strip().upper()
                    alt = p[4].strip().upper()
                    if (c, pos) not in out or (len(ref) == 1 and len(alt) == 1):
                        out[(c, pos)] = (ref, alt, float(p[5]))
    return out


def stream_83subpop(subpop_tsv: Path, target_coords: Set[Tuple[str, int, str, str]]) -> Tuple[List[str], Dict[Tuple[str, int, str, str], np.ndarray]]:
    pos_strs = {str(pos) for _, pos, _, _ in target_coords}
    chr_set = {c for c, _, _, _ in target_coords}
    coord_by_chrpos: Dict[Tuple[str, int], List[Tuple[str, int, str, str]]] = defaultdict(list)
    for k in target_coords:
        coord_by_chrpos[(k[0], k[1])].append(k)

    found: Dict[Tuple[str, int, str, str], np.ndarray] = {}
    opener = gzip.open if subpop_tsv.suffix == ".gz" else open
    with opener(subpop_tsv, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        pop_cols = hdr[4:]
        for line in f:
            t1 = line.find("\t")
            if t1 < 0:
                continue
            chrom = line[:t1]
            if chrom.startswith("chr"):
                chrom = chrom[3:]
            if chrom not in chr_set:
                continue
            t2 = line.find("\t", t1 + 1)
            if t2 < 0:
                continue
            pos_s = line[t1 + 1 : t2]
            if pos_s not in pos_strs:
                continue
            parts = line.rstrip("\r\n").split("\t")
            pos = int(pos_s)
            ref = parts[2].strip().upper()
            alt = parts[3].strip().upper()
            key = (chrom, pos, ref, alt)
            if key in target_coords:
                vals = np.array([float(x) if x not in ("NA", ".", "") else np.nan for x in parts[4:]], dtype=float)
                found[key] = vals
            elif (chrom, pos) in coord_by_chrpos and len(coord_by_chrpos[(chrom, pos)]) == 1:
                tkey = coord_by_chrpos[(chrom, pos)][0]
                if len(tkey[2]) != len(tkey[3]) or (ref == tkey[3] and alt == tkey[2]):
                    vals = np.array([float(x) if x not in ("NA", ".", "") else np.nan for x in parts[4:]], dtype=float)
                    if ref == tkey[3] and alt == tkey[2]:
                        vals = 1.0 - vals
                    found[tkey] = vals
    return pop_cols, found


def compute_ld_transferability(variants_by_gene: Dict[str, List[str]], ld_dir: Path) -> pd.DataFrame:
    plink_res = subprocess.run(
        ["Rscript", "-e", "cat(genetics.binaRies::get_plink_binary())"],
        capture_output=True, text=True
    )
    plink_bin = plink_res.stdout.strip()
    if not plink_bin or not Path(plink_bin).exists():
        print("[WARN] PLINK binary not found; skipping LD transferability audit", flush=True)
        return pd.DataFrame()

    rows = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for gene, snps in variants_by_gene.items():
            snps = [s for s in sorted(set(snps)) if s.startswith("rs")]
            if not snps:
                continue
            c, g_start, g_end, g_class = GENE_LOCI[gene]
            if c == "X":
                continue
            snp_file = tmp / f"{gene}_snps.txt"
            snp_file.write_text("\n".join(snps) + "\n", encoding="utf-8")

            ld_dfs = {}
            for pop in ("EUR", "SAS"):
                bfile = ld_dir / pop
                out_pref = tmp / f"{gene}_{pop}"
                cmd = [
                    plink_bin, "--bfile", str(bfile),
                    "--chr", c,
                    "--r2", "--ld-snp-list", str(snp_file),
                    "--ld-window-kb", "200",
                    "--ld-window", "99999",
                    "--ld-window-r2", "0.0",
                    "--out", str(out_pref),
                ]
                subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                ld_path = Path(f"{out_pref}.ld")
                if ld_path.exists():
                    df_ld = pd.read_csv(ld_path, sep=r"\s+")
                    df_ld = df_ld[df_ld["SNP_A"] != df_ld["SNP_B"]]
                    ld_dfs[pop] = df_ld[["SNP_A", "SNP_B", "R2"]].rename(columns={"R2": f"R2_{pop}"})

            if "EUR" in ld_dfs and "SAS" in ld_dfs and not ld_dfs["EUR"].empty:
                m = pd.merge(ld_dfs["EUR"], ld_dfs["SAS"], on=["SNP_A", "SNP_B"], how="inner")
                strong_eur = m[m["R2_EUR"] >= 0.80]
                mod_eur = m[m["R2_EUR"] >= 0.50]
                rows.append({
                    "gene": gene,
                    "target_class": g_class,
                    "n_seed_snps": len(snps),
                    "n_shared_cis_pairs": len(m),
                    "n_eur_strong_tags_r2_08": len(strong_eur),
                    "pct_strong_tags_retained_sas_08": 100.0 * (strong_eur["R2_SAS"] >= 0.80).mean() if len(strong_eur) else np.nan,
                    "pct_strong_tags_retained_sas_05": 100.0 * (strong_eur["R2_SAS"] >= 0.50).mean() if len(strong_eur) else np.nan,
                    "mean_r2_eur_among_05": float(mod_eur["R2_EUR"].mean()) if len(mod_eur) else np.nan,
                    "mean_r2_sas_among_05": float(mod_eur["R2_SAS"].mean()) if len(mod_eur) else np.nan,
                    "sas_to_eur_ld_ratio": float(mod_eur["R2_SAS"].mean() / mod_eur["R2_EUR"].mean()) if len(mod_eur) and mod_eur["R2_EUR"].mean() > 0 else np.nan,
                })
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description="Study 2 Arm 2: Pan-Indian & 83-subpopulation GenomeIndia audit")
    ap.add_argument("--subpop-wide-tsv", type=Path, default=Path("MAF_83populations/MAF_83populations.tsv"))
    ap.add_argument("--vep-loftee-tsv", type=Path, default=Path("data/study2/genomeindia/study2_loci_vep_loftee.tsv.gz"))
    ap.add_argument("--gnomad-tsv", type=Path, default=Path("data/study2/gnomad/gnomad_v4_study2_grch38.tsv.gz"))
    ap.add_argument("--instruments-csv", type=Path, default=Path("results/study2_arm1/study2_arm1_instruments.csv"))
    ap.add_argument("--coloc-csv", type=Path, default=Path("results/study2_arm1/study2_arm1_coloc_results.csv"))
    ap.add_argument("--gi-dir", type=Path, default=Path("9768GI_SummaryStats"))
    ap.add_argument("--ld-dir", type=Path, default=Path("data/ld_ref"))
    ap.add_argument("--outdir", type=Path, default=Path("results/study2_arm2"))
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    print("==================================================================")
    print(" Study 2 Arm 2: 11-Locus GenomeIndia & 83-Subpopulation Audit")
    print("==================================================================", flush=True)

    arm1_vars = load_arm1_variants(args.instruments_csv, args.coloc_csv)
    df_vep = pd.read_csv(args.vep_loftee_tsv, sep="\t")
    df_vep["chr"] = df_vep["chr"].astype(str)
    df_vep["loftee_hc_bool"] = df_vep["loftee_hc"].astype(str).str.upper() == "TRUE"
    df_hc = df_vep[df_vep["loftee_hc_bool"]].copy()

    df_gno = pd.read_csv(args.gnomad_tsv, sep="\t") if args.gnomad_tsv.exists() else pd.DataFrame()
    gno_by_rs = {str(r["rsid"]): r for _, r in df_gno.iterrows()} if not df_gno.empty else {}

    pos_by_chr: Dict[str, Set[int]] = defaultdict(set)
    for v in arm1_vars:
        if str(v["chr"]) != "X":
            pos_by_chr[str(v["chr"])].add(int(v["pos_grch38"]))
    for _, r in df_hc.iterrows():
        if str(r["chr"]) != "X":
            pos_by_chr[str(r["chr"])].add(int(r["pos_grch38"]))
    gi_pan_map = load_pan_gi_map(pos_by_chr, args.gi_dir)

    af_rows = []
    target_coords: Set[Tuple[str, int, str, str]] = set()
    coord_meta: Dict[Tuple[str, int, str, str], dict] = {}
    for v in arm1_vars:
        c = str(v["chr"])
        pos = int(v["pos_grch38"])
        gi_hit = gi_pan_map.get((c, pos)) if c != "X" else None
        ref_gi, alt_gi, af_gi = gi_hit if gi_hit else ("", "", np.nan)
        gr = gno_by_rs.get(v["rsid"])
        af_nfe = float(gr["af_nfe"]) if (gr is not None and pd.notna(gr["af_nfe"])) else np.nan
        af_sas = float(gr["af_sas"]) if (gr is not None and pd.notna(gr["af_sas"])) else np.nan
        hom_nfe = int(gr["hom_nfe"]) if (gr is not None and pd.notna(gr["hom_nfe"])) else np.nan
        hom_sas = int(gr["hom_sas"]) if (gr is not None and pd.notna(gr["hom_sas"])) else np.nan
        an_nfe = int(gr["an_nfe"]) if (gr is not None and pd.notna(gr["an_nfe"])) else np.nan
        an_sas = int(gr["an_sas"]) if (gr is not None and pd.notna(gr["an_sas"])) else np.nan

        af_gi_gno_aligned = np.nan
        if pd.notna(af_gi) and gr is not None:
            g_ref, g_alt = str(gr["ref_gnomad"]), str(gr["alt_gnomad"])
            if ref_gi == g_ref and alt_gi == g_alt:
                af_gi_gno_aligned = af_gi
            elif ref_gi == g_alt and alt_gi == g_ref:
                af_gi_gno_aligned = 1.0 - af_gi
            elif v["rsid"] == "rs72613567" and "A" in g_alt and "TA" in alt_gi:
                af_gi_gno_aligned = af_gi  # Left-aligned vs Ensembl representation of identical TA splice-donor insertion

        af_rows.append({
            "gene": v["gene"], "target_class": GENE_LOCI[v["gene"]][3],
            "rsid": v["rsid"], "chr": c, "pos_grch38": pos,
            "role": v["role"], "note": v["note"],
            "ref_gi": ref_gi, "alt_gi": alt_gi, "af_gi_pan": af_gi,
            "af_gi_aligned_gnomad": af_gi_gno_aligned,
            "af_gnomad_nfe": af_nfe, "af_gnomad_sas": af_sas,
            "hom_gnomad_nfe": hom_nfe, "an_gnomad_nfe": an_nfe,
            "hom_gnomad_sas": hom_sas, "an_gnomad_sas": an_sas,
            "delta_af_gi_minus_nfe": (af_gi_gno_aligned - af_nfe) if (pd.notna(af_gi_gno_aligned) and pd.notna(af_nfe)) else np.nan,
            "delta_af_gi_minus_sas": (af_gi_gno_aligned - af_sas) if (pd.notna(af_gi_gno_aligned) and pd.notna(af_sas)) else np.nan,
        })
        if c != "X" and ref_gi and alt_gi:
            k = (c, pos, ref_gi, alt_gi)
            target_coords.add(k)
            coord_meta[k] = {"gene": v["gene"], "snp": v["rsid"], "role": v["role"], "af_gi_pan": af_gi, "af_nfe": af_nfe, "af_sas": af_sas}

    hc_coords_by_gene: Dict[str, List[Tuple[str, int, str, str, float]]] = defaultdict(list)
    for _, r in df_hc.iterrows():
        c = str(r["chr"])
        pos = int(r["pos_grch38"])
        ref = str(r["ref"]).upper()
        alt = str(r["alt"]).upper()
        af_gi = float(r["af_gi"])
        k = (c, pos, ref, alt)
        target_coords.add(k)
        hc_coords_by_gene[str(r["gene"])].append((c, pos, ref, alt, af_gi))
        if k not in coord_meta:
            coord_meta[k] = {"gene": str(r["gene"]), "snp": f"chr{c}:{pos}:{ref}>{alt}", "role": "HC pLoF", "af_gi_pan": af_gi, "af_nfe": np.nan, "af_sas": np.nan}

    df_af_audit = pd.DataFrame(af_rows)
    df_af_audit.to_csv(args.outdir / "study2_arm2_af_audit.tsv", sep="\t", index=False)
    print(f"[1/5] Wrote pan-Indian vs gnomAD v4 audit ({len(df_af_audit)} variants)", flush=True)

    plof_gene_rows = []
    for gene, (c, _, _, g_class) in GENE_LOCI.items():
        if c == "X":
            plof_gene_rows.append({
                "gene": gene, "target_class": g_class,
                "n_exonic_splice_variants_gi": np.nan, "n_missense_variants_gi": np.nan,
                "n_loftee_hc_plof": np.nan, "pan_indian_plof_caf": np.nan,
                "max_single_plof_af": np.nan, "naive_pan_carriers_per_100k": np.nan,
                "naive_pan_hom_per_100k": np.nan,
            })
            continue
        sub = df_vep[df_vep["gene"] == gene]
        hc = sub[sub["loftee_hc_bool"]]
        miss = sub[sub["consequence"].astype(str).str.contains("missense_variant", na=False)]
        caf_pan = float(hc["af_gi"].sum())
        max_af = float(hc["af_gi"].max()) if len(hc) else 0.0
        plof_gene_rows.append({
            "gene": gene,
            "target_class": g_class,
            "n_exonic_splice_variants_gi": len(sub),
            "n_missense_variants_gi": len(miss),
            "n_loftee_hc_plof": len(hc),
            "pan_indian_plof_caf": caf_pan,
            "max_single_plof_af": max_af,
            "naive_pan_carriers_per_100k": 1e5 * min(1.0, 2.0 * caf_pan * (1.0 - caf_pan) + caf_pan**2),
            "naive_pan_hom_per_100k": 1e5 * (caf_pan**2),
        })
    df_plof_gene = pd.DataFrame(plof_gene_rows)
    df_plof_gene.to_csv(args.outdir / "study2_arm2_plof_gene_summary.tsv", sep="\t", index=False)
    print(f"[2/5] Wrote LOFTEE HC pLoF summary ({int(df_plof_gene['n_loftee_hc_plof'].dropna().sum())} total autosomal HC pLoFs)", flush=True)

    print(f"[3/5] Streaming {args.subpop_wide_tsv} for {len(target_coords)} coordinates ...", flush=True)
    pop_cols, subpop_vecs = stream_83subpop(args.subpop_wide_tsv, target_coords)
    print(f"      Matched {len(subpop_vecs)}/{len(target_coords)} coordinates across {len(pop_cols)} subpopulations", flush=True)

    pop_langs = [expand_gi_pop_code(c)[0] for c in pop_cols]
    pop_descs = [expand_gi_pop_code(c)[1] for c in pop_cols]

    subpop_var_rows = []
    for k, vec in subpop_vecs.items():
        meta = coord_meta[k]
        valid_mask = ~np.isnan(vec)
        v_valid = vec[valid_mask]
        c_valid = [pop_cols[i] for i in range(len(pop_cols)) if valid_mask[i]]
        if len(v_valid) == 0:
            continue
        pbar = float(np.mean(v_valid))
        var_p = float(np.var(v_valid))
        fst_mean = (var_p / (pbar * (1.0 - pbar))) if 0.0 < pbar < 1.0 else 0.0

        imax = int(np.argmax(v_valid))
        imin = int(np.argmin(v_valid))
        row = {
            "gene": meta["gene"],
            "snp": meta["snp"],
            "role": meta["role"],
            "chr": k[0], "pos_grch38": k[1], "ref_gi": k[2], "alt_gi": k[3],
            "af_gi_pan": meta["af_gi_pan"],
            "af_gnomad_nfe": meta["af_nfe"],
            "af_gnomad_sas": meta["af_sas"],
            "n_subpops": int(np.sum(valid_mask)),
            "af_popmin": float(v_valid[imin]),
            "af_q25": float(np.percentile(v_valid, 25)),
            "af_median": float(np.median(v_valid)),
            "af_q75": float(np.percentile(v_valid, 75)),
            "af_popmax": float(v_valid[imax]),
            "popmax_code": c_valid[imax],
            "popmax_desc": expand_gi_pop_code(c_valid[imax])[1],
            "popmin_code": c_valid[imin],
            "hudson_fst_83subpop": fst_mean,
            "pct_subpops_maf_ge_1pct": float(100.0 * np.mean(np.minimum(v_valid, 1.0 - v_valid) >= 0.01)),
            "pct_subpops_maf_ge_5pct": float(100.0 * np.mean(np.minimum(v_valid, 1.0 - v_valid) >= 0.05)),
        }
        for lg in ["Austroasiatic", "Dravidian", "Indo-European", "Tibeto-Burman", "Isolate / Other"]:
            vals_lg = [vec[i] for i in range(len(pop_cols)) if valid_mask[i] and pop_langs[i] == lg]
            row[f"mean_af_{lg}"] = float(np.mean(vals_lg)) if vals_lg else np.nan
        subpop_var_rows.append(row)

    df_sub_vars = pd.DataFrame(subpop_var_rows)
    df_sub_vars.to_csv(args.outdir / "study2_arm2_83subpop_variant_summary.tsv", sep="\t", index=False)

    sentinel_long = []
    wahlund_rows = []
    for sv in SENTINEL_VARIANTS:
        if sv["chr"] == "X":
            continue
        k = (sv["chr"], sv["pos_grch38"], sv["ref"], sv["alt"])
        af_pan = gi_pan_map.get((sv["chr"], sv["pos_grch38"]), (sv["ref"], sv["alt"], np.nan))[2]
        if k not in subpop_vecs:
            continue
        vec = subpop_vecs[k]
        valid = np.where(~np.isnan(vec))[0]
        q_valid = vec[valid]
        w_hom_per_100k = float(1e5 * np.mean(q_valid**2))
        naive_hom_per_100k = float(1e5 * (af_pan**2))
        imax = int(valid[int(np.argmax(q_valid))])
        wahlund_rows.append({
            "entity_type": "Sentinel Variant",
            "gene": sv["gene"],
            "variant_or_class": f"{sv['rsid']} ({sv['note']})",
            "n_variants": 1,
            "pan_indian_af_or_caf": af_pan,
            "mean_subpop_af_or_caf": float(np.mean(q_valid)),
            "hudson_fst": float(np.var(q_valid) / (np.mean(q_valid) * (1.0 - np.mean(q_valid)))) if 0 < np.mean(q_valid) < 1 else 0.0,
            "naive_pan_hom_per_100k": naive_hom_per_100k,
            "wahlund_hom_per_100k": w_hom_per_100k,
            "wahlund_inflation_factor": (w_hom_per_100k / naive_hom_per_100k) if naive_hom_per_100k > 0 else np.nan,
            "wahlund_carriers_per_100k": float(1e5 * np.mean(2.0 * q_valid * (1.0 - q_valid) + q_valid**2)),
            "popmax_code": pop_cols[imax],
            "popmax_desc": pop_descs[imax],
            "popmax_af_or_caf": float(vec[imax]),
            "popmax_hom_per_100k": float(1e5 * (vec[imax] ** 2)),
        })
        for i in valid:
            q = float(vec[i])
            sentinel_long.append({
                "gene": sv["gene"], "rsid": sv["rsid"], "panel": sv["panel"], "note": sv["note"],
                "pop_code": pop_cols[i], "linguistic_group": pop_langs[i], "pop_description": pop_descs[i],
                "af": q, "carriers_per_100k": 1e5 * (2.0 * q * (1.0 - q) + q**2),
                "expected_hom_per_100k": 1e5 * (q**2),
            })

    for gene, (c, _, _, _) in GENE_LOCI.items():
        if c == "X":
            continue
        hc_list = hc_coords_by_gene.get(gene, [])
        if not hc_list:
            continue
        caf_vec = np.zeros(len(pop_cols), dtype=float)
        pan_caf = 0.0
        matched_hc = 0
        for c0, pos, ref, alt, af_gi in hc_list:
            pan_caf += af_gi
            if (c0, pos, ref, alt) in subpop_vecs:
                v = np.nan_to_num(subpop_vecs[(c0, pos, ref, alt)], nan=0.0)
                caf_vec += v
                matched_hc += 1
        naive_hom_per_100k = float(1e5 * (pan_caf**2))
        if matched_hc > 0 and np.max(caf_vec) > 0:
            caf_vec = np.minimum(1.0, caf_vec)
            w_hom_per_100k = float(1e5 * np.mean(caf_vec**2))
            imax = int(np.argmax(caf_vec))
            w_ihom = (w_hom_per_100k / naive_hom_per_100k) if naive_hom_per_100k > 0 else np.nan
            w_mean = float(np.mean(caf_vec))
            w_fst = float(np.var(caf_vec) / (w_mean * (1.0 - w_mean))) if 0 < w_mean < 1 else 0.0
            w_carr = float(1e5 * np.mean(2.0 * caf_vec * (1.0 - caf_vec) + caf_vec**2))
            pmax_code = pop_cols[imax]
            pmax_desc = pop_descs[imax]
            pmax_af = float(caf_vec[imax])
            pmax_hom = float(1e5 * (caf_vec[imax] ** 2))
        else:
            w_hom_per_100k = np.nan
            w_ihom = np.nan
            w_mean = np.nan
            w_fst = np.nan
            w_carr = np.nan
            pmax_code = "N/A (AC=1 singletons)"
            pmax_desc = "Pan-GI singletons absent from 83-subpop matrix"
            pmax_af = np.nan
            pmax_hom = np.nan
        wahlund_rows.append({
            "entity_type": "LOFTEE HC pLoF Burden",
            "gene": gene,
            "variant_or_class": f"{gene} cumulative HC pLoF",
            "n_variants": matched_hc,
            "pan_indian_af_or_caf": pan_caf,
            "mean_subpop_af_or_caf": w_mean,
            "hudson_fst": w_fst,
            "naive_pan_hom_per_100k": naive_hom_per_100k,
            "wahlund_hom_per_100k": w_hom_per_100k,
            "wahlund_inflation_factor": w_ihom,
            "wahlund_carriers_per_100k": w_carr,
            "popmax_code": pmax_code,
            "popmax_desc": pmax_desc,
            "popmax_af_or_caf": pmax_af,
            "popmax_hom_per_100k": pmax_hom,
        })

    df_sent_long = pd.DataFrame(sentinel_long)
    df_wahlund = pd.DataFrame(wahlund_rows)
    df_sent_long.to_csv(args.outdir / "study2_arm2_83subpop_sentinel_profiles.tsv", sep="\t", index=False)
    df_wahlund.to_csv(args.outdir / "study2_arm2_wahlund_homozygosity.tsv", sep="\t", index=False)

    sentinel_summary_rows = []
    for sv in SENTINEL_VARIANTS:
        c, pos, s_ref, s_alt = sv["chr"], sv["pos_grch38"], sv["ref"], sv["alt"]
        gi_hit = gi_pan_map.get((c, pos)) if c != "X" else None
        af_gi_pan = np.nan
        if gi_hit is not None:
            r_gi, a_gi, raw_af = gi_hit
            if r_gi == s_ref and a_gi == s_alt:
                af_gi_pan = float(raw_af)
            elif r_gi == s_alt and a_gi == s_ref:
                af_gi_pan = 1.0 - float(raw_af)

        gr = gno_by_rs.get(sv["rsid"])
        af_nfe = af_sas = np.nan
        hom_nfe = hom_sas = an_nfe = an_sas = np.nan
        if gr is not None:
            g_ref, g_alt = str(gr["ref_gnomad"]), str(gr["alt_gnomad"])
            raw_nfe = float(gr["af_nfe"]) if pd.notna(gr["af_nfe"]) else np.nan
            raw_sas = float(gr["af_sas"]) if pd.notna(gr["af_sas"]) else np.nan
            if g_ref == s_ref and g_alt == s_alt:
                af_nfe, af_sas = raw_nfe, raw_sas
            elif g_ref == s_alt and g_alt == s_ref:
                af_nfe = 1.0 - raw_nfe if pd.notna(raw_nfe) else np.nan
                af_sas = 1.0 - raw_sas if pd.notna(raw_sas) else np.nan
            hom_nfe = int(gr["hom_nfe"]) if pd.notna(gr["hom_nfe"]) else np.nan
            hom_sas = int(gr["hom_sas"]) if pd.notna(gr["hom_sas"]) else np.nan
            an_nfe = int(gr["an_nfe"]) if pd.notna(gr["an_nfe"]) else np.nan
            an_sas = int(gr["an_sas"]) if pd.notna(gr["an_sas"]) else np.nan

        w_sub = df_wahlund[(df_wahlund["entity_type"] == "Sentinel Variant") & (df_wahlund["gene"] == sv["gene"])] if not df_wahlund.empty else pd.DataFrame()
        w_row = w_sub.iloc[0] if not w_sub.empty else None
        sentinel_summary_rows.append({
            "gene": sv["gene"],
            "rsid": sv["rsid"],
            "panel": sv["panel"],
            "note": sv["note"],
            "chr": c,
            "pos_grch38": pos,
            "ref_grch38": s_ref,
            "alt_grch38": s_alt,
            "genomeindia_release_coverage": "chrX absent (autosomes chr1-22 only)" if c == "X" else "Autosome covered",
            "af_gi_pan": af_gi_pan,
            "af_gnomad_nfe": af_nfe,
            "af_gnomad_sas": af_sas,
            "an_gnomad_nfe": an_nfe,
            "an_gnomad_sas": an_sas,
            "hom_gnomad_nfe": hom_nfe,
            "hom_gnomad_sas": hom_sas,
            "mean_subpop_af_gi": float(w_row["mean_subpop_af_or_caf"]) if w_row is not None else np.nan,
            "hudson_fst_83subpop": float(w_row["hudson_fst"]) if w_row is not None else np.nan,
            "naive_pan_hom_per_100k": float(w_row["naive_pan_hom_per_100k"]) if w_row is not None else np.nan,
            "wahlund_hom_per_100k": float(w_row["wahlund_hom_per_100k"]) if w_row is not None else np.nan,
            "wahlund_inflation_factor": float(w_row["wahlund_inflation_factor"]) if w_row is not None else np.nan,
            "wahlund_carriers_per_100k": float(w_row["wahlund_carriers_per_100k"]) if w_row is not None else np.nan,
            "popmax_code": w_row["popmax_code"] if w_row is not None else "",
            "popmax_desc": w_row["popmax_desc"] if w_row is not None else "",
            "popmax_af": float(w_row["popmax_af_or_caf"]) if w_row is not None else np.nan,
            "popmax_hom_per_100k": float(w_row["popmax_hom_per_100k"]) if w_row is not None else np.nan,
        })
    pd.DataFrame(sentinel_summary_rows).to_csv(
        args.outdir / "study2_arm2_sentinel_gnomad_gi_summary.tsv", sep="\t", index=False
    )
    print(f"[4/5] Computed Wahlund homozygosity & F_ST audit ({len(df_wahlund)} entities; 8-sentinel summary saved)", flush=True)

    seeds_by_gene: Dict[str, List[str]] = defaultdict(list)
    for v in arm1_vars:
        seeds_by_gene[v["gene"]].append(v["rsid"])
    df_ld = compute_ld_transferability(seeds_by_gene, args.ld_dir)
    if not df_ld.empty:
        df_ld.to_csv(args.outdir / "study2_arm2_ld_transferability.tsv", sep="\t", index=False)
    print(f"[5/5] Computed EUR-vs-SAS LD transferability ({len(df_ld)} autosomal loci); rendering figures ...", flush=True)

    # ==========================================================================
    # Publication Figures (300 DPI PNG + PDF)
    # ==========================================================================
    # Figure A: Pan-Indian GenomeIndia vs gnomAD v4 NFE & SAS AF
    fig_a, axes_a = plt.subplots(1, 2, figsize=(14.5, 6.2))
    pdat = df_af_audit.dropna(subset=["af_gi_aligned_gnomad", "af_gnomad_nfe", "af_gnomad_sas"]).copy()
    sent_offsets = {
        "rs855791":   (12, -16),
        "rs2228145":  (14, 4),
        "rs738409":   (-22, 24),
        "rs72613567": (-66, 2),
        "rs6923761":  (14, -18),
        "rs34536443": (-4, 24),
        "rs1800562":  (28, -2),
    }
    for ax, xcol, xlabel, title_suf in [
        (axes_a[0], "af_gnomad_nfe", "gnomAD v4 NFE Allele Frequency", "GenomeIndia vs European (NFE)"),
        (axes_a[1], "af_gnomad_sas", "gnomAD v4 SAS Allele Frequency", "GenomeIndia vs South Asian (SAS)"),
    ]:
        ax.plot([0, 1], [0, 1], "--", color="grey", lw=1.0, zorder=1)
        for gene, col in GENE_COLORS.items():
            if gene == "G6PD":
                continue
            sub = pdat[pdat["gene"] == gene]
            if ax is axes_a[0]:
                ax.scatter([], [], c=col, s=42, alpha=0.85, edgecolors="white", lw=0.4, label=gene)
            if sub.empty:
                continue
            is_sent = sub["role"].str.contains("Sentinel", na=False)
            if (~is_sent).any():
                s0 = sub[~is_sent]
                ax.scatter(s0[xcol], s0["af_gi_aligned_gnomad"], c=col, s=34, alpha=0.80, edgecolors="white", lw=0.4, zorder=3)
            if is_sent.any():
                s1 = sub[is_sent]
                ax.scatter(s1[xcol], s1["af_gi_aligned_gnomad"], c=col, s=105, marker="D", edgecolors="black", lw=0.9, zorder=5)
                for _, sr in s1.iterrows():
                    ox, oy = sent_offsets.get(sr["rsid"], (10, 6))
                    ax.annotate(
                        f"{sr['gene']}\n{sr['rsid']}",
                        (sr[xcol], sr["af_gi_aligned_gnomad"]),
                        xytext=(ox, oy),
                        textcoords="offset points",
                        fontsize=7.6,
                        fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.84),
                        arrowprops=dict(arrowstyle="-", color="0.35", lw=0.7),
                        zorder=6,
                    )
        ax.set_xlim(-0.02, 0.96)
        ax.set_ylim(-0.02, 0.96)
        ax.set_xlabel(xlabel, fontsize=10.5)
        ax.set_ylabel("GenomeIndia (n = 9,768 WGS) Allele Frequency", fontsize=10.5)
        ax.set_title(title_suf, fontsize=11.5, fontweight="bold")
        ax.grid(alpha=0.25)
    axes_a[0].legend(title="Autosomal Loci (Diamonds = Sentinels)", frameon=True, fontsize=8.0, ncol=2, loc="upper left")
    fig_a.suptitle("Study 2: Allele Frequency Transferability Across GenomeIndia & gnomAD v4 (10 Autosomal Loci)", fontsize=13, fontweight="bold")
    fig_a.tight_layout(rect=[0, 0, 1, 0.96])
    fig_a.savefig(args.outdir / "study2_arm2_gi_vs_gnomad_af.png", dpi=300)
    fig_a.savefig(args.outdir / "study2_arm2_gi_vs_gnomad_af.pdf")
    plt.close(fig_a)

    # Helper to wrap expanded subpopulation labels cleanly across two lines
    def format_subpop_label(desc: str) -> str:
        if " (" in desc and desc.endswith(")"):
            # Split "... Plains (Non-Tribal 05) (DR_ECP_2_05)" before first "(Non-Tribal" or "(Tribal"
            for pat in (" (Non-Tribal", " (Tribal"):
                if pat in desc:
                    idx = desc.index(pat)
                    return desc[:idx] + "\n" + desc[idx + 1 :]
        if len(desc) > 28 and " " in desc:
            mid = desc.rfind(" ", 0, 28)
            if mid > 8:
                return desc[:mid] + "\n" + desc[mid + 1 :]
        return desc

    # Helper to plot 83-subpopulation multi-panel sentinel figure
    def plot_sentinel_grid(sent_list: List[dict], title: str, out_stem: str) -> None:
        if df_sent_long.empty or not sent_list:
            return
        n = len(sent_list)
        fig, axes = plt.subplots(2, n, figsize=(max(13.0, 5.2 * n), 11.2))
        if n == 1:
            axes = axes.reshape(2, 1)
        lang_order = ["Indo-European", "Dravidian", "Austroasiatic", "Tibeto-Burman", "Isolate / Other"]
        for col_i, sv in enumerate(sent_list):
            sub = df_sent_long[df_sent_long["rsid"] == sv["rsid"]].copy()
            if sub.empty:
                continue
            ax_top, ax_bot = axes[0, col_i], axes[1, col_i]
            data_groups = [sub[sub["linguistic_group"] == lg]["af"].values * 100.0 for lg in lang_order]
            bp = ax_top.boxplot(data_groups, tick_labels=["IE", "DR", "AA", "TB", "CAO"], patch_artist=True, widths=0.52)
            ax_top.tick_params(axis="x", labelsize=8.5)
            for patch, lg in zip(bp["boxes"], lang_order):
                patch.set_facecolor(LANG_PALETTE[lg])
                patch.set_alpha(0.55)
            for gi, lg in enumerate(lang_order, 1):
                y = sub[sub["linguistic_group"] == lg]["af"].values * 100.0
                x = np.random.default_rng(42 + gi).normal(gi, 0.06, size=len(y))
                ax_top.scatter(x, y, c=LANG_PALETTE[lg], s=18, alpha=0.85, edgecolors="white", lw=0.3, zorder=4)
            w_row = df_wahlund[(df_wahlund["gene"] == sv["gene"]) & (df_wahlund["entity_type"] == "Sentinel Variant")]
            fst_v = float(w_row["hudson_fst"].iloc[0]) if not w_row.empty else np.nan
            ihom_v = float(w_row["wahlund_inflation_factor"].iloc[0]) if not w_row.empty else np.nan
            ax_top.set_title(f"{sv['gene']} {sv['rsid']}\n({sv['note']})\nF_ST={fst_v:.3f}, I_hom={ihom_v:.2f}x",
                             fontsize=9.6, fontweight="bold")
            ax_top.set_ylabel("Allele Frequency (%)", fontsize=9.0)
            ax_top.grid(axis="y", alpha=0.25)

            top12 = sub.sort_values("af", ascending=False).head(12).iloc[::-1]
            colors12 = [LANG_PALETTE.get(lg, "#555555") for lg in top12["linguistic_group"]]
            labels12 = [format_subpop_label(d) for d in top12["pop_description"]]
            ax_bot.barh(range(len(top12)), top12["af"] * 100.0, color=colors12, alpha=0.88, height=0.72)
            ax_bot.set_yticks(range(len(top12)))
            ax_bot.set_yticklabels(labels12, fontsize=6.6)
            ax_bot.set_xlabel("Subpopulation AF (%)", fontsize=9.0)
            ax_bot.set_title(f"Top 12 Subpopulations ({sv['rsid']})", fontsize=9.4, fontweight="bold")
            ax_bot.grid(axis="x", alpha=0.25)

        fig.suptitle(title, fontsize=13.5, fontweight="bold")
        fig.text(
            0.5, 0.008,
            "Linguistic groups: IE = Indo-European | DR = Dravidian | AA = Austroasiatic | TB = Tibeto-Burman | CAO = African-Origin Admixed Outgroup",
            ha="center", fontsize=9.0, style="italic", color="0.3",
        )
        fig.tight_layout(rect=[0.01, 0.025, 0.99, 0.94])
        fig.subplots_adjust(wspace=0.72 if n >= 4 else 0.58, hspace=0.34)
        fig.savefig(args.outdir / f"{out_stem}.png", dpi=300)
        fig.savefig(args.outdir / f"{out_stem}.pdf")
        plt.close(fig)

    plot_sentinel_grid(
        [sv for sv in SENTINEL_VARIANTS if sv["panel"] == "target"],
        "Study 2: 83-Subpopulation Stratification of Metabolic, Hepatic (MASLD) & Immune Sentinels",
        "study2_arm2_sentinel_83subpop",
    )
    plot_sentinel_grid(
        [sv for sv in SENTINEL_VARIANTS if sv["panel"] == "ery" and sv["chr"] != "X"],
        "Study 2: 83-Subpopulation Stratification of Autosomal Erythrocytic HbA1c Confounders (TMPRSS6, HFE)",
        "study2_arm2_erythrocytic_83subpop",
    )

    # Figure D: Gene-Level pLoF Wahlund Inflation & LD Transferability
    fig_d, (ax_d1, ax_d2) = plt.subplots(1, 2, figsize=(15.5, 5.8))
    plof_w = df_wahlund[df_wahlund["entity_type"] == "LOFTEE HC pLoF Burden"].copy()
    if not plof_w.empty:
        x = np.arange(len(plof_w))
        w = 0.36
        vals_naive = plof_w["naive_pan_hom_per_100k"].fillna(0.0).values
        vals_wahl = plof_w["wahlund_hom_per_100k"].fillna(0.0).values
        ax_d1.bar(x - w/2, vals_naive, width=w, color="#2874A6", label="Naive Pan-Indian HWE")
        ax_d1.bar(x + w/2, vals_wahl, width=w, color="#B03A2E", label="Wahlund-Corrected (83 Subpops)")
        for xi, (_, rw) in enumerate(plof_w.iterrows()):
            if pd.isna(rw["wahlund_hom_per_100k"]):
                ax_d1.text(xi + w/2, 0.25, "AC=1", ha="center", va="bottom", fontsize=7.0, color="0.45", rotation=90)
            elif pd.notna(rw["wahlund_inflation_factor"]) and float(rw["wahlund_hom_per_100k"]) >= 0.3:
                ax_d1.text(xi + w/2, float(rw["wahlund_hom_per_100k"]) + 0.25, f"{float(rw['wahlund_inflation_factor']):.0f}x",
                           ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#78281F")
        ax_d1.set_ylim(0, max(14.5, float(vals_wahl.max()) * 1.15))
        ax_d1.set_xticks(x)
        ax_d1.set_xticklabels(plof_w["gene"], rotation=25, ha="right", fontsize=9.0, fontweight="bold")
        ax_d1.set_ylabel("Expected pLoF Homozygotes per 100,000", fontsize=10)
        ax_d1.set_title("LOFTEE HC pLoF Homozygosity Under Endogamy (Wahlund Effect)", fontsize=10.5, fontweight="bold")
        ax_d1.legend(frameon=True, fontsize=8.5, loc="upper right")
        ax_d1.grid(axis="y", alpha=0.25)
    df_ld_plot = df_ld[df_ld["n_eur_strong_tags_r2_08"].fillna(0) > 0].copy() if not df_ld.empty else df_ld
    if not df_ld_plot.empty:
        x2 = np.arange(len(df_ld_plot))
        s08 = df_ld_plot["pct_strong_tags_retained_sas_08"].fillna(0.0).values
        s05 = df_ld_plot["pct_strong_tags_retained_sas_05"].fillna(0.0).values
        ax_d2.bar(x2, s08, color="#1E8449", alpha=0.85, label="Strong tags retained (r2_SAS >= 0.80)")
        ax_d2.bar(x2, s05 - s08, bottom=s08, color="#82E0AA", alpha=0.85, label="Moderate tags retained (0.50 <= r2_SAS < 0.80)")
        for xi, v08 in enumerate(s08):
            ax_d2.text(xi, float(s05[xi]) + 1.5, f"{v08:.0f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#145A32")
        ax_d2.set_xticks(x2)
        ax_d2.set_xticklabels(df_ld_plot["gene"], rotation=25, ha="right", fontsize=9.0, fontweight="bold")
        ax_d2.set_ylim(0, 122)
        ax_d2.set_ylabel("% of EUR r2 >= 0.80 Cis-Tags Retained in SAS", fontsize=10)
        ax_d2.set_title("1000G EUR-to-SAS Cis-LD Tag Transferability (8 Drug-Target Loci)", fontsize=10.5, fontweight="bold")
        ax_d2.legend(frameon=True, fontsize=8.2, loc="upper center", ncol=2)
        ax_d2.grid(axis="y", alpha=0.25)
    fig_d.suptitle("Study 2: Rare pLoF Endogamy Inflation & Cis-LD Tag Decay Across Autosomal Loci", fontsize=12.5, fontweight="bold")
    fig_d.tight_layout(rect=[0, 0, 1, 0.95])
    fig_d.savefig(args.outdir / "study2_arm2_plof_wahlund_ld.png", dpi=300)
    fig_d.savefig(args.outdir / "study2_arm2_plof_wahlund_ld.pdf")
    plt.close(fig_d)

    print(f"[DONE] Study 2 Arm 2 audit complete -> {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
