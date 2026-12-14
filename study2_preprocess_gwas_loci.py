#!/usr/bin/env python3
"""
Study 2 GWAS & pQTL Preprocessor:
Incretin/Metabolic, Inflammatory/JAK-STAT, Hepatic/MASLD & Erythrocytic HbA1c Loci
===================================================================================
Streams multi-gigabyte raw summary statistics files with low memory (<50 MB RAM),
extracts ±100 kb cis-windows on GRCh38 for:
  - Incretin / Metabolic: GLP1R (chr6), GIPR (chr19), SLC5A2 (chr16)
  - Inflammatory / JAK-STAT: IL6R (chr1), TYK2 (chr19), JAK2 (chr9)
  - Hepatic / MASLD: HSD17B13 (chr4), PNPLA3 (chr22)
  - Erythrocytic HbA1c Sensitivity: TMPRSS6 (chr22), HFE (chr6), G6PD (chrX -> 23)
and writes compact .tsv.gz files with canonical columns:
  rsid | chr | pos_grch38 | effect_allele | other_allele | eaf | beta | se | pval
"""

from __future__ import annotations

import argparse
import gzip
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Canonical GRCh38 coordinates ± 100 kb
CIS_WINDOWS_GRCH38: Dict[str, Tuple[str, int, int]] = {
    # Incretin / Metabolic
    "GLP1R":    ("6",  39_048_562 - 100_000,  39_091_303 + 100_000),
    "GIPR":     ("19", 45_668_187 - 100_000,  45_683_724 + 100_000),
    "SLC5A2":   ("16", 31_482_535 - 100_000,  31_490_770 + 100_000),
    # Inflammatory / JAK-STAT
    "IL6R":     ("1",  154_405_193 - 100_000, 154_469_450 + 100_000),
    "TYK2":     ("19", 10_350_528 - 100_000,  10_380_608 + 100_000),
    "JAK2":     ("9",  4_985_033 - 100_000,   5_129_948 + 100_000),
    # Hepatic / MASLD
    "HSD17B13": ("4",  87_301_953 - 100_000,  87_322_948 + 100_000),
    "PNPLA3":   ("22", 43_923_792 - 100_000,  43_964_488 + 100_000),
    # Erythrocytic HbA1c sensitivity loci
    "TMPRSS6":  ("22", 37_065_005 - 100_000,  37_110_890 + 100_000),
    "HFE":      ("6",  26_087_226 - 100_000,  26_098_343 + 100_000),
    "G6PD":     ("23", 154_517_825 - 100_000, 154_547_572 + 100_000),
}

TARGET_CHRS = {v[0] for v in CIS_WINDOWS_GRCH38.values()}


def norm_chr(raw: str) -> str:
    s = raw.strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return "23" if s.upper() == "X" else s


def in_any_cis_window(chrom: str, pos: int) -> bool:
    for c, start, end in CIS_WINDOWS_GRCH38.values():
        if chrom == c and start <= pos <= end:
            return True
    return False


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" else open(path, "r", encoding="utf-8", errors="replace")


def load_rsid_map(path: Optional[Path]) -> Dict[Tuple[str, int, str, str], str]:
    mapping: Dict[Tuple[str, int, str, str], str] = {}
    if path is None:
        return mapping
    with open_text(path) as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            chrom = norm_chr(parts[idx.get("CHROM", idx.get("chr", 0))])
            if chrom not in TARGET_CHRS:
                continue
            pos = int(parts[idx.get("GENPOS", idx.get("pos_grch38", 1))])
            if not in_any_cis_window(chrom, pos):
                continue
            a0 = parts[idx.get("ALLELE0", idx.get("other_allele", 2))].upper()
            a1 = parts[idx.get("ALLELE1", idx.get("effect_allele", 3))].upper()
            rsid = parts[idx.get("ID", idx.get("rsid", 4))]
            mapping[(chrom, pos, a0, a1)] = rsid
            mapping[(chrom, pos, a1, a0)] = rsid
    return mapping


def parse_float(val: str) -> Optional[float]:
    if val in ("", "NA", "NaN", "nan", ".", "None", "null"):
        return None
    try:
        x = float(val)
        return None if math.isnan(x) or math.isinf(x) else x
    except ValueError:
        return None


def pick(parts: List[str], idx: Dict[str, int], candidates: List[str], default: str = "") -> str:
    for c in candidates:
        if c in idx and idx[c] < len(parts):
            return parts[idx[c]]
    return default


def process_file(input_path: Path, output_path: Path, fmt: str, rsid_map: Dict[Tuple[str, int, str, str], str]) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    with open_text(input_path) as fin, gzip.open(output_path, "wt", encoding="utf-8") as fout:
        fout.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        header_line = fin.readline().rstrip("\r\n")
        sep = "\t" if "\t" in header_line else None
        header = header_line.lstrip("#").split(sep)
        idx = {c: i for i, c in enumerate(header)}

        for line in fin:
            parts = line.rstrip("\r\n").split(sep)
            if len(parts) < 5:
                continue

            chrom = norm_chr(pick(parts, idx, ["chromosome", "chrom", "CHROM", "chr", "CHR"]))
            if chrom not in TARGET_CHRS:
                continue
            pos_raw = pick(parts, idx, ["base_pair_location", "GENPOS", "pos", "POS", "pos_grch38", "BP"])
            if not pos_raw.isdigit():
                continue
            pos = int(pos_raw)
            if not in_any_cis_window(chrom, pos):
                continue

            if fmt == "ukb_ppp":
                oa = pick(parts, idx, ["ALLELE0"]).upper()
                ea = pick(parts, idx, ["ALLELE1"]).upper()
                eaf = parse_float(pick(parts, idx, ["A1FREQ"]))
                beta = parse_float(pick(parts, idx, ["BETA"]))
                se = parse_float(pick(parts, idx, ["SE"]))
                log10p = parse_float(pick(parts, idx, ["LOG10P"]))
                pval = (10.0 ** (-log10p)) if log10p is not None else None
                rsid = pick(parts, idx, ["ID", "rsid"], "")
                if not rsid.startswith("rs"):
                    rsid = rsid_map.get((chrom, pos, oa, ea), f"chr{chrom}:{pos}:{oa}:{ea}")
            elif fmt == "finngen":
                oa = pick(parts, idx, ["ref"]).upper()
                ea = pick(parts, idx, ["alt"]).upper()
                eaf = parse_float(pick(parts, idx, ["af_alt"]))
                beta = parse_float(pick(parts, idx, ["beta"]))
                se = parse_float(pick(parts, idx, ["sebeta"]))
                pval = parse_float(pick(parts, idx, ["pval"]))
                rsid = pick(parts, idx, ["rsids"], f"chr{chrom}:{pos}:{oa}:{ea}").split(",")[0]
            elif fmt == "pan_ukbb_sas":
                oa = pick(parts, idx, ["ref"]).upper()
                ea = pick(parts, idx, ["alt"]).upper()
                eaf = parse_float(pick(parts, idx, ["af_SAS", "af_CSA"]))
                beta = parse_float(pick(parts, idx, ["beta_SAS", "beta_CSA"]))
                se = parse_float(pick(parts, idx, ["se_SAS", "se_CSA"]))
                neglog10 = parse_float(pick(parts, idx, ["neglog10_pval_SAS", "neglog10_pval_CSA"]))
                pval = (10.0 ** (-neglog10)) if neglog10 is not None else parse_float(pick(parts, idx, ["pval_SAS"]))
                rsid = pick(parts, idx, ["rsid"], "")
                if not rsid.startswith("rs"):
                    rsid = rsid_map.get((chrom, pos, oa, ea), f"chr{chrom}:{pos}:{oa}:{ea}")
            else:  # gwas_catalog or generic harmonized
                ea = pick(parts, idx, ["effect_allele", "EA", "A1", "alt"]).upper()
                oa = pick(parts, idx, ["other_allele", "OA", "A2", "ref"]).upper()
                eaf = parse_float(pick(parts, idx, ["effect_allele_frequency", "eaf", "EAF", "af_alt"]))
                beta = parse_float(pick(parts, idx, ["beta", "BETA"]))
                if beta is None:
                    or_val = parse_float(pick(parts, idx, ["odds_ratio", "OR"]))
                    if or_val is not None and or_val > 0:
                        beta = math.log(or_val)
                se = parse_float(pick(parts, idx, ["standard_error", "se", "SE"]))
                pval = parse_float(pick(parts, idx, ["p_value", "pval", "P"]))
                rsid = pick(parts, idx, ["variant_id", "rsid", "SNP", "hm_rsid"], f"chr{chrom}:{pos}:{oa}:{ea}")

            if None in (eaf, beta, se, pval) or se <= 0:
                continue
            fout.write(f"{rsid}\t{chrom}\t{pos}\t{ea}\t{oa}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n")
            kept += 1
    return kept


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Study 2 cis-locus extractor (Incretin, JAK-STAT, MASLD, and Erythrocytic HbA1c loci)"
    )
    ap.add_argument("--input", required=True, type=Path)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--format", required=True, choices=["gwas_catalog", "ukb_ppp", "finngen", "pan_ukbb_sas"])
    ap.add_argument("--rsid-map", type=Path, default=None)
    args = ap.parse_args()

    rsid_map = load_rsid_map(args.rsid_map)
    n = process_file(args.input, args.output, args.format, rsid_map)
    print(f"[Study 2 Preprocessor] Wrote {n:,} cis-window variants across {len(CIS_WINDOWS_GRCH38)} loci to {args.output}")


if __name__ == "__main__":
    main()