#!/usr/bin/env python3
"""
Fetch gnomAD v4 (NFE & SAS) allele frequencies and homozygote counts for all
unique Study 2 MR instruments, colocalisation lead SNPs, and the 3 sentinel
pharmacogenomic variants using the gnomad-database skill script.

Produces: data/study2/gnomad/gnomad_v4_study2_grch38.tsv.gz
"""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Set, Tuple


GNOMAD_SCRIPT = Path(
    r"C:\Users\Dr. Atanu Dutta\.gemini\config\plugins\genomics\skills\gnomad_database\scripts\get_variant_frequency.py"
)

SENTINELS = [
    ("TYK2",     "rs34536443", "19", 10352442,  "G", "C"),
    ("IL6R",     "rs2228145",  "1",  154454494, "A", "C"),
    ("GLP1R",    "rs6923761",  "6",  39066296,  "G", "A"),
    ("HSD17B13", "rs72613567", "4",  87310240,  "T", "TA"),
    ("PNPLA3",   "rs738409",   "22", 43928847,  "C", "G"),
    ("TMPRSS6",  "rs855791",   "22", 37066896,  "A", "G"),
    ("HFE",      "rs1800562",  "6",  26092913,  "G", "A"),
    ("G6PD",     "rs5030868",  "X",  154534419, "G", "A"),
]

RAW_DIR = Path("data/study2/gnomad/raw")
OUT_PATH = Path("data/study2/gnomad/gnomad_v4_study2_grch38.tsv.gz")


def load_gi_ref_alt(chrs_needed: Set[str], pos_needed: Set[Tuple[str, int]]) -> Dict[Tuple[str, int], Tuple[str, str, float]]:
    out: Dict[Tuple[str, int], Tuple[str, str, float]] = {}
    for c in sorted(chrs_needed):
        fp = Path(f"9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr{c}.tsv")
        if not fp.exists():
            continue
        with open(fp, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                try:
                    pos = int(p[1])
                except ValueError:
                    continue
                if (c, pos) in pos_needed:
                    ref = p[3].strip().upper()
                    alt = p[4].strip().upper()
                    if len(ref) == 1 and len(alt) == 1:
                        out[(c, pos)] = (ref, alt, float(p[5]))
    return out


def collect_target_variants() -> Dict[str, dict]:
    variants: Dict[str, dict] = {}
    for gene, rsid, c, pos, ref, alt in SENTINELS:
        variants[rsid] = {"rsid": rsid, "chr": c, "pos": pos, "ref": ref, "alt": alt, "genes": {gene}}

    inst_csv = Path("results/study2_arm1/study2_arm1_instruments.csv")
    if inst_csv.exists():
        with open(inst_csv, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                rsid = row["rsid"].strip()
                c = row["chr"].strip()
                pos = int(float(row["pos_grch38"]))
                gene = row["target"].strip()
                if rsid not in variants:
                    variants[rsid] = {"rsid": rsid, "chr": c, "pos": pos, "ref": None, "alt": None, "genes": set()}
                variants[rsid]["genes"].add(gene)

    coloc_csv = Path("results/study2_arm1/study2_arm1_coloc_results.csv")
    if coloc_csv.exists():
        # Lookup chr from GENE_LOCI map via instruments or GWAS files
        gene_chr = {
            "GLP1R": "6", "GIPR": "19", "SLC5A2": "16", "IL6R": "1",
            "TYK2": "19", "JAK2": "9", "HSD17B13": "4", "PNPLA3": "22",
            "TMPRSS6": "22", "HFE": "6", "G6PD": "X",
        }
        with open(coloc_csv, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                rsid = row["lead_snp"].strip()
                gene = row["target"].strip()
                c = gene_chr.get(gene, "")
                pos = int(float(row["lead_pos_grch38"]))
                if not rsid.startswith("rs") or not c:
                    continue
                if rsid not in variants:
                    variants[rsid] = {"rsid": rsid, "chr": c, "pos": pos, "ref": None, "alt": None, "genes": set()}
                variants[rsid]["genes"].add(gene)

    # Fill exact GRCh38 REF/ALT from GenomeIndia VCF-ordered JointCall files
    chrs_needed = {v["chr"] for v in variants.values()}
    pos_needed = {(v["chr"], v["pos"]) for v in variants.values()}
    gi_map = load_gi_ref_alt(chrs_needed, pos_needed)
    for v in variants.values():
        hit = gi_map.get((v["chr"], v["pos"]))
        if hit and not v["ref"]:
            v["ref"], v["alt"], _ = hit
    return variants


def extract_pop_stats(data: dict) -> dict:
    v = (data.get("data") or {}).get("variant")
    if not v:
        return {}
    res = {
        "variant_id": v.get("variant_id", ""),
        "gnomad_rsids": ",".join(v.get("rsids") or []),
    }
    for pop in ("nfe", "sas"):
        tot_ac = tot_an = tot_hom = 0
        gn_ac = gn_an = gn_hom = 0
        for src in ("genome", "exome"):
            blk = v.get(src) or {}
            pops = {p["id"]: p for p in blk.get("populations", [])}
            if pop in pops and pops[pop].get("an", 0) > 0:
                ac = int(pops[pop]["ac"])
                an = int(pops[pop]["an"])
                hom = int(pops[pop].get("homozygote_count") or 0)
                tot_ac += ac
                tot_an += an
                tot_hom += hom
                if src == "genome":
                    gn_ac, gn_an, gn_hom = ac, an, hom
        res[f"ac_{pop}"] = tot_ac
        res[f"an_{pop}"] = tot_an
        res[f"af_{pop}"] = (tot_ac / tot_an) if tot_an > 0 else None
        res[f"hom_{pop}"] = tot_hom
        res[f"af_{pop}_genome"] = (gn_ac / gn_an) if gn_an > 0 else None
    return res


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    variants = collect_target_variants()
    print(f"[gnomAD v4] Collected {len(variants)} unique variants to query", flush=True)

    rows = []
    def _chr_sort_key(kv):
        c = kv[1]["chr"]
        return (23 if c in ("X", "23") else int(c), kv[1]["pos"])
    for idx, (rsid, info) in enumerate(sorted(variants.items(), key=_chr_sort_key), 1):
        vid = f"{info['chr']}-{info['pos']}-{info['ref']}-{info['alt']}" if (info["ref"] and info["alt"]) else None
        out_json = RAW_DIR / f"{rsid}.json"
        # Reuse sentinel cache if present
        for s_gene, s_rsid, *_ in SENTINELS:
            if rsid == s_rsid and (RAW_DIR / f"sentinel_{s_gene}.json").exists():
                out_json = RAW_DIR / f"sentinel_{s_gene}.json"

        if not out_json.exists() or out_json.stat().st_size < 50:
            cmd = ["uv", "run", str(GNOMAD_SCRIPT), "--dataset", "gnomad_r4", "--output", str(out_json)]
            if vid:
                cmd += ["--variant_id", vid]
            else:
                cmd += ["--rsid", rsid]
            print(f"[{idx}/{len(variants)}] Querying {rsid} ({vid or 'by rsid'}) ...", flush=True)
            for attempt in range(3):
                try:
                    subprocess.check_call(cmd, timeout=45)
                    break
                except Exception as e:
                    print(f"  retry {attempt+1}/3 ({rsid}): {e}", flush=True)
                    time.sleep(8)
            time.sleep(6.5)  # Respect gnomAD 10 queries/min limit
        else:
            print(f"[{idx}/{len(variants)}] Using cached {out_json.name}", flush=True)

        if not out_json.exists():
            continue
        data = json.loads(out_json.read_text(encoding="utf-8", errors="replace"))
        stats = extract_pop_stats(data)
        if not stats or stats.get("an_nfe", 0) == 0:
            continue
        vid_parts = stats["variant_id"].split("-")
        g_chr, g_pos, g_ref, g_alt = (vid_parts + ["", "", "", ""])[:4]
        rows.append({
            "rsid": rsid,
            "genes": ",".join(sorted(info["genes"])),
            "chr": g_chr or info["chr"],
            "pos_grch38": g_pos or str(info["pos"]),
            "ref_gnomad": g_ref,
            "alt_gnomad": g_alt,
            "ac_nfe": stats["ac_nfe"],
            "an_nfe": stats["an_nfe"],
            "af_nfe": stats["af_nfe"],
            "hom_nfe": stats["hom_nfe"],
            "ac_sas": stats["ac_sas"],
            "an_sas": stats["an_sas"],
            "af_sas": stats["af_sas"],
            "hom_sas": stats["hom_sas"],
            "af_nfe_genome": stats["af_nfe_genome"],
            "af_sas_genome": stats["af_sas_genome"],
        })

    cols = [
        "rsid", "genes", "chr", "pos_grch38", "ref_gnomad", "alt_gnomad",
        "ac_nfe", "an_nfe", "af_nfe", "hom_nfe",
        "ac_sas", "an_sas", "af_sas", "hom_sas",
        "af_nfe_genome", "af_sas_genome",
    ]
    with gzip.open(OUT_PATH, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("\t".join(cols) + "\n")
        for r in rows:
            vals = []
            for c in cols:
                v = r[c]
                if v is None:
                    vals.append("NA")
                elif isinstance(v, float):
                    vals.append(f"{v:.6g}")
                else:
                    vals.append(str(v))
            gz.write("\t".join(vals) + "\n")
    print(f"[DONE] Wrote {len(rows)} gnomAD v4 variants -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
