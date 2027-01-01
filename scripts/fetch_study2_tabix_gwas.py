#!/usr/bin/env python3
"""
Fetch and preprocess Study 2 cis-window summary statistics (+/- 200 kb around
GLP1R, GIPR, SLC5A2, IL6R, TYK2, JAK2) from tabix-indexed EBI GWAS Catalog,
FinnGen R13, and Pan-UK Biobank (EUR & CSA) sources.
"""

from __future__ import annotations

import gzip
import math
import struct
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

import requests
from pyliftover import LiftOver

SESSION = requests.Session()


# GRCh38 target & sensitivity gene loci +/- 200 kb
REGIONS_GRCH38: List[Tuple[str, int, int]] = [
    ("1",  154_405_193 - 200_000, 154_469_450 + 200_000),  # IL6R
    ("4",  87_301_953  - 200_000, 87_322_948  + 200_000),  # HSD17B13
    ("6",  26_087_226  - 200_000, 26_098_343  + 200_000),  # HFE
    ("6",  39_048_562  - 200_000, 39_091_303  + 200_000),  # GLP1R
    ("9",  4_985_033   - 200_000, 5_129_948   + 200_000),  # JAK2
    ("16", 31_482_535  - 200_000, 31_490_770  + 200_000),  # SLC5A2
    ("19", 10_350_528  - 200_000, 10_380_608  + 200_000),  # TYK2
    ("19", 45_668_187  - 200_000, 45_683_724  + 200_000),  # GIPR
    ("22", 37_065_005  - 200_000, 37_110_890  + 200_000),  # TMPRSS6
    ("22", 43_923_761  - 200_000, 43_964_488  + 200_000),  # PNPLA3
    ("X",  154_517_825 - 200_000, 154_547_584 + 200_000),  # G6PD
]

# Equivalent GRCh37 regions +/- 400 kb buffer (covers liftover shifts before exact GRCh38 trim)
REGIONS_GRCH37: List[Tuple[str, int, int]] = [
    ("1",  154_377_669 - 400_000, 154_441_926 + 400_000),  # IL6R hg19
    ("4",  88_223_105  - 400_000, 88_244_100  + 400_000),  # HSD17B13 hg19
    ("6",  26_087_454  - 400_000, 26_098_571  + 400_000),  # HFE hg19
    ("6",  39_016_574  - 400_000, 39_055_519  + 400_000),  # GLP1R hg19
    ("9",  4_985_033   - 400_000, 5_129_948   + 400_000),  # JAK2 hg19
    ("16", 31_494_323  - 400_000, 31_502_091  + 400_000),  # SLC5A2 hg19
    ("19", 10_461_204  - 400_000, 10_491_284  + 400_000),  # TYK2 hg19
    ("19", 46_171_444  - 400_000, 46_186_980  + 400_000),  # GIPR hg19
    ("22", 37_461_045  - 400_000, 37_506_930  + 400_000),  # TMPRSS6 hg19
    ("22", 44_319_641  - 400_000, 44_360_368  + 400_000),  # PNPLA3 hg19
    ("X",  153_280_000,           154_150_000),             # G6PD hg19
]

OUT_DIR = Path("data/study2/gwas")


def fetch_curl(url: str, byte_range: str | None = None, expected_len: int | None = None) -> bytes:
    dl_url = url.replace("https://ftp.ebi.ac.uk/", "http://ftp.ebi.ac.uk/")
    headers = {"Range": f"bytes={byte_range}"} if byte_range is not None else {}
    last_err = None
    for attempt in range(6):
        try:
            r = SESSION.get(dl_url, headers=headers, timeout=(15, 60))
            if r.status_code not in (200, 206):
                r.raise_for_status()
            data = r.content
            if expected_len is not None and len(data) > expected_len:
                raise RuntimeError(f"Unexpected extra bytes: {len(data)} > {expected_len}")
            return data
        except Exception as e:
            last_err = e
            print(f"    retry {attempt + 1}/6 ({byte_range or 'full'}): {e}", flush=True)
            time.sleep(min(10, 2 * (attempt + 1)))
    raise last_err


def fetch_range_chunked(url: str, start: int, end: int, chunk_size: int = 2097152) -> bytes:
    parts: List[bytes] = []
    cur = start
    while cur <= end:
        nxt = min(end, cur + chunk_size - 1)
        exp = nxt - cur + 1
        data = fetch_curl(url, f"{cur}-{nxt}", expected_len=exp)
        parts.append(data)
        if len(data) < exp:
            break
        cur = nxt + 1
    return b"".join(parts)


def reg2bins(beg: int, end: int) -> set[int]:
    bins = {0}
    end -= 1
    for shift, offset in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        for k in range(offset + (beg >> shift), offset + (end >> shift) + 1):
            bins.add(k)
    return bins


def parse_tbi_ranges(tbi_bytes: bytes, regions: List[Tuple[str, int, int]]) -> List[Tuple[int, int]]:
    raw = gzip.decompress(tbi_bytes)
    if raw[:4] != b"TBI\x01":
        raise ValueError("Invalid TBI magic")
    n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack_from("<8i", raw, 4)
    offset = 36
    names = [n.decode() for n in raw[offset : offset + l_nm].split(b"\x00")[:-1]]
    offset += l_nm

    target_by_ref: Dict[int, List[Tuple[int, int]]] = {}
    for idx, rname in enumerate(names):
        norm = rname[3:] if rname.lower().startswith("chr") else rname
        if norm in ("23", "x", "X"):
            norm = "X"
        for reg_chr, beg, end in regions:
            if norm == reg_chr:
                target_by_ref.setdefault(idx, []).append((beg - 1, end))

    byte_intervals: List[Tuple[int, int]] = []
    for ref_idx in range(n_ref):
        n_bin = struct.unpack_from("<i", raw, offset)[0]
        offset += 4
        bins_data: Dict[int, List[Tuple[int, int]]] = {}
        need_ref = ref_idx in target_by_ref
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", raw, offset)
            offset += 8
            if need_ref:
                bins_data[bin_id] = [
                    struct.unpack_from("<QQ", raw, offset + 16 * c) for c in range(n_chunk)
                ]
            offset += 16 * n_chunk

        n_intv = struct.unpack_from("<i", raw, offset)[0]
        offset += 4
        if need_ref:
            intv = struct.unpack_from(f"<{n_intv}Q", raw, offset)
            for beg, end in target_by_ref[ref_idx]:
                q_bins = reg2bins(beg, end)
                lin_idx = beg >> 14
                min_voff = intv[lin_idx] if lin_idx < n_intv else 0
                for b in q_bins:
                    for cnk_beg, cnk_end in bins_data.get(b, ()):
                        if cnk_end > min_voff:
                            s_voff = max(cnk_beg, min_voff)
                            byte_intervals.append((s_voff >> 16, (cnk_end >> 16) + 65536))
        offset += 8 * n_intv

    if not byte_intervals:
        return []
    byte_intervals.sort()
    merged: List[Tuple[int, int]] = [byte_intervals[0]]
    for s, e in byte_intervals[1:]:
        ps, pe = merged[-1]
        if s <= pe + 65536:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def iter_bgzf_lines(buf: bytes) -> List[str]:
    pos = 0
    chunks: List[bytes] = []
    n = len(buf)
    while pos + 18 <= n:
        if buf[pos] != 31 or buf[pos + 1] != 139 or not (buf[pos + 3] & 4):
            break
        xlen = struct.unpack_from("<H", buf, pos + 10)[0]
        sub = pos + 12
        end_sub = sub + xlen
        bsize = None
        while sub + 4 <= end_sub:
            si1, si2, slen = struct.unpack_from("<BBH", buf, sub)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, sub + 4)[0]
                break
            sub += 4 + slen
        if bsize is None or pos + bsize + 1 > n:
            break
        chunks.append(gzip.decompress(buf[pos : pos + bsize + 1]))
        pos += bsize + 1
    return b"".join(chunks).decode("utf-8", "replace").splitlines()


def in_grch38(c: str, pos: int) -> bool:
    for rc, b, e in REGIONS_GRCH38:
        if c == rc and b <= pos <= e:
            return True
    return False


def in_grch37(c: str, pos: int) -> bool:
    for rc, b, e in REGIONS_GRCH37:
        if c == rc and b <= pos <= e:
            return True
    return False


def safe_float(val: str) -> float | None:
    s = val.strip()
    if not s or s.upper() in {"NA", "NAN", ".", "NULL", "INF", "-INF"}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def build_rsid_lookup_from_gcst() -> Dict[Tuple[str, int, str, str], str]:
    lookup: Dict[Tuple[str, int, str, str], str] = {}
    for p in sorted(OUT_DIR.glob("EUR_*.tsv.gz")):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            _ = f.readline()
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                rsid, c, pos_s, ea, oa = parts[0], parts[1], parts[2], parts[3].upper(), parts[4].upper()
                if not rsid.startswith("rs"):
                    continue
                pos = int(pos_s)
                lookup.setdefault((c, pos, ea, oa), rsid)
                lookup.setdefault((c, pos, oa, ea), rsid)
    print(f"[INFO] Built Study 2 GRCh38 rsID lookup with {len(lookup)//2:,} allele pairs", flush=True)
    return lookup


def fetch_grch38_tabix(name: str, url: str, schema: str, out_path: Path, refresh: bool = False) -> None:
    if not refresh and out_path.exists() and out_path.stat().st_size > 1000:
        print(f">>> Skipping {name} (exists: {out_path})", flush=True)
        return
    print(f"\n>>> Fetching {name} ...", flush=True)
    ranges = parse_tbi_ranges(fetch_curl(url + ".tbi"), REGIONS_GRCH38)
    hdr_lines = iter_bgzf_lines(fetch_curl(url, "0-65535"))
    cols = hdr_lines[0].lstrip("#").split("\t")
    idx = {c: i for i, c in enumerate(cols)}
    if schema == "gwas_catalog":
        m = {
            "rsid": idx["rsid"], "chr": idx["chromosome"], "pos": idx["base_pair_location"],
            "ea": idx["effect_allele"], "oa": idx["other_allele"],
            "eaf": idx["effect_allele_frequency"], "beta": idx["beta"], "se": idx["standard_error"], "pval": idx["p_value"],
        }
    elif schema == "finngen":
        m = {
            "rsid": idx["rsids"], "chr": idx["chrom"], "pos": idx["pos"],
            "ea": idx["alt"], "oa": idx["ref"],
            "eaf": idx["af_alt"], "beta": idx["beta"], "se": idx["sebeta"], "pval": idx["pval"],
        }
    else:
        raise ValueError(schema)

    tmp = out_path.with_suffix(".tmp.gz")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    kept = 0
    with gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        for s, e in ranges:
            for line in iter_bgzf_lines(fetch_range_chunked(url, s, e)):
                if not line or line.startswith("#") or line.startswith("chromosome\t"):
                    continue
                parts = line.split("\t")
                if len(parts) <= max(m.values()):
                    continue
                c = parts[m["chr"]].strip()
                c = c[3:] if c.lower().startswith("chr") else c
                if c in ("23", "x"):
                    c = "X"
                try:
                    pos = int(parts[m["pos"]])
                except ValueError:
                    continue
                if not in_grch38(c, pos):
                    continue
                ea = parts[m["ea"]].strip().upper()
                oa = parts[m["oa"]].strip().upper()
                if not ea or not oa or len(ea) > 10 or len(oa) > 10 or "," in ea or "," in oa or "*" in ea or "*" in oa:
                    continue
                rsid = parts[m["rsid"]].strip().split(",")[0].strip()
                if not rsid or rsid == "NA":
                    continue
                eaf = safe_float(parts[m["eaf"]])
                beta = safe_float(parts[m["beta"]])
                se = safe_float(parts[m["se"]])
                pval = safe_float(parts[m["pval"]])
                if None in (beta, se, pval) or se <= 0:
                    continue
                key = (c, pos, ea, oa, rsid)
                if key in seen:
                    continue
                seen.add(key)
                eaf_s = f"{eaf:.6g}" if eaf is not None else "NA"
                gz.write(f"{rsid}\t{c}\t{pos}\t{ea}\t{oa}\t{eaf_s}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n")
                kept += 1
    tmp.replace(out_path)
    print(f"  Wrote {kept:,} variants -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


def fetch_pan_ukbb_tabix(name: str, url: str, tbi_url: str, pop: str, out_path: Path, lo: LiftOver, rsid_lookup: dict, refresh: bool = False) -> None:
    if not refresh and out_path.exists() and out_path.stat().st_size > 1000:
        print(f">>> Skipping {name} (exists: {out_path})", flush=True)
        return
    print(f"\n>>> Fetching {name} ({pop}) ...", flush=True)
    ranges = parse_tbi_ranges(fetch_curl(tbi_url), REGIONS_GRCH37)
    hdr_lines = iter_bgzf_lines(fetch_curl(url, "0-65535"))
    cols = hdr_lines[0].split("\t")
    idx = {c: i for i, c in enumerate(cols)}
    af_col = f"af_{pop}" if f"af_{pop}" in idx else f"af_controls_{pop}"
    beta_col, se_col, nlp_col = f"beta_{pop}", f"se_{pop}", f"neglog10_pval_{pop}"

    tmp = out_path.with_suffix(".tmp.gz")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    kept = 0
    with gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        for s, e in ranges:
            for line in iter_bgzf_lines(fetch_range_chunked(url, s, e)):
                if not line or line.startswith("chr\t"):
                    continue
                parts = line.split("\t")
                if len(parts) <= max(idx[af_col], idx[beta_col], idx[se_col], idx[nlp_col]):
                    continue
                c = parts[idx["chr"]].strip()
                c = c[3:] if c.lower().startswith("chr") else c
                if c in ("23", "x"):
                    c = "X"
                try:
                    pos37 = int(parts[idx["pos"]])
                except ValueError:
                    continue
                if not in_grch37(c, pos37):
                    continue
                ref = parts[idx["ref"]].strip().upper()
                alt = parts[idx["alt"]].strip().upper()
                if not ref or not alt or len(ref) > 10 or len(alt) > 10 or "," in ref or "," in alt or "*" in ref or "*" in alt:
                    continue
                eaf = safe_float(parts[idx[af_col]])
                beta = safe_float(parts[idx[beta_col]])
                se = safe_float(parts[idx[se_col]])
                nlp = safe_float(parts[idx[nlp_col]])
                if None in (eaf, beta, se, nlp) or se <= 0:
                    continue
                lifted = lo.convert_coordinate(f"chr{c}", pos37)
                if not lifted:
                    continue
                lc, pos38, _, _ = lifted[0]
                lc = lc[3:] if lc.lower().startswith("chr") else lc
                if lc in ("23", "x"):
                    lc = "X"
                if not in_grch38(lc, pos38):
                    continue
                key = (lc, pos38, alt, ref)
                if key in seen:
                    continue
                seen.add(key)
                rsid = rsid_lookup.get((lc, pos38, alt, ref)) or f"chr{lc}:{pos38}:{ref}:{alt}"
                pval = 1e-300 if nlp > 300.0 else (10.0 ** (-nlp))
                gz.write(f"{rsid}\t{lc}\t{pos38}\t{alt}\t{ref}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n")
                kept += 1
    tmp.replace(out_path)
    print(f"  Wrote {kept:,} lifted variants -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="Re-extract all tabix GWAS files across all 11 Study 2 loci")
    args = ap.parse_args()

    grch38_jobs = [
        ("EUR_CAD_Aragam2022", "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz", "gwas_catalog", OUT_DIR / "EUR_CAD_Aragam2022_GRCh38.tsv.gz"),
        ("EUR_Stroke_GIGASTROKE", "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90104001-GCST90105000/GCST90104540/harmonised/GCST90104540.h.tsv.gz", "gwas_catalog", OUT_DIR / "EUR_Stroke_GIGASTROKE_GRCh38.tsv.gz"),
        ("EUR_RA_Ishigaki2022", "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz", "gwas_catalog", OUT_DIR / "EUR_RA_Ishigaki2022_GRCh38.tsv.gz"),
        ("EUR_T2D_FinnGenR13", "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_T2D.gz", "finngen", OUT_DIR / "EUR_T2D_FinnGenR13_GRCh38.tsv.gz"),
        ("EUR_MASLD_FinnGenR13", "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_NAFLD.gz", "finngen", OUT_DIR / "EUR_MASLD_FinnGenR13_GRCh38.tsv.gz"),
        ("EUR_TB_FinnGenR13", "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_AB1_TUBERCULOSIS.gz", "finngen", OUT_DIR / "EUR_TB_FinnGenR13_GRCh38.tsv.gz"),
        ("EUR_Pneumonia_FinnGenR13", "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_J10_PNEUMONIA.gz", "finngen", OUT_DIR / "EUR_Pneumonia_FinnGenR13_GRCh38.tsv.gz"),
    ]
    for name, url, schema, out_p in grch38_jobs:
        fetch_grch38_tabix(name, url, schema, out_p, refresh=args.refresh)

    lo = LiftOver("data/pan_ukbb/hg19ToHg38.over.chain.gz")
    rsid_lookup = build_rsid_lookup_from_gcst()

    pan_jobs = [
        ("EUR_HbA1c_PanUKBB", "sumstats_flat_files/biomarkers-30750-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/biomarkers-30750-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_HbA1c_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_WBC_PanUKBB", "sumstats_flat_files/continuous-30000-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30000-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_WBC_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_Platelets_PanUKBB", "sumstats_flat_files/continuous-30080-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30080-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_Platelets_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_ALT_PanUKBB", "sumstats_flat_files/biomarkers-30620-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/biomarkers-30620-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_ALT_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_CRP_PanUKBB", "sumstats_flat_files/biomarkers-30710-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/biomarkers-30710-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_CRP_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_MCH_PanUKBB", "sumstats_flat_files/continuous-30050-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30050-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_MCH_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_MCV_PanUKBB", "sumstats_flat_files/continuous-30040-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30040-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_MCV_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_RBC_PanUKBB", "sumstats_flat_files/continuous-30010-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30010-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_RBC_PanUKBB_GRCh38.tsv.gz"),
        ("EUR_BMI_PanUKBB", "sumstats_flat_files/continuous-21001-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-21001-both_sexes-irnt.tsv.bgz.tbi", "EUR", OUT_DIR / "EUR_BMI_PanUKBB_GRCh38.tsv.gz"),
        ("SAS_HbA1c_PanUKBB", "sumstats_flat_files/biomarkers-30750-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/biomarkers-30750-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_HbA1c_GRCh38.tsv.gz"),
        ("SAS_BMI_PanUKBB", "sumstats_flat_files/continuous-21001-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-21001-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_BMI_GRCh38.tsv.gz"),
        ("SAS_CRP_PanUKBB", "sumstats_flat_files/biomarkers-30710-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/biomarkers-30710-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_CRP_GRCh38.tsv.gz"),
        ("SAS_WBC_PanUKBB", "sumstats_flat_files/continuous-30000-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30000-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_WBC_GRCh38.tsv.gz"),
        ("SAS_Platelets_PanUKBB", "sumstats_flat_files/continuous-30080-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30080-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_Platelets_GRCh38.tsv.gz"),
        ("SAS_ALT_PanUKBB", "sumstats_flat_files/biomarkers-30620-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/biomarkers-30620-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_ALT_GRCh38.tsv.gz"),
        ("SAS_MCH_PanUKBB", "sumstats_flat_files/continuous-30050-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30050-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_MCH_GRCh38.tsv.gz"),
        ("SAS_MCV_PanUKBB", "sumstats_flat_files/continuous-30040-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30040-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_MCV_GRCh38.tsv.gz"),
        ("SAS_RBC_PanUKBB", "sumstats_flat_files/continuous-30010-both_sexes-irnt.tsv.bgz", "sumstats_flat_files_tabix/continuous-30010-both_sexes-irnt.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_RBC_GRCh38.tsv.gz"),
        ("SAS_CAD_PanUKBB", "sumstats_flat_files/phecode-411.4-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/phecode-411.4-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_CAD_GRCh38.tsv.gz"),
        ("SAS_T2D_PanUKBB", "sumstats_flat_files/phecode-250.2-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/phecode-250.2-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_T2D_GRCh38.tsv.gz"),
        ("SAS_MASLD_PanUKBB", "sumstats_flat_files/phecode-571.5-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/phecode-571.5-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_MASLD_GRCh38.tsv.gz"),
        ("SAS_Stroke_PanUKBB", "sumstats_flat_files/icd10-I63-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/icd10-I63-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_Stroke_GRCh38.tsv.gz"),
        ("SAS_HF_PanUKBB", "sumstats_flat_files/phecode-428.2-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/phecode-428.2-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_HF_GRCh38.tsv.gz"),
        ("SAS_CKD_PanUKBB", "sumstats_flat_files/phecode-585.3-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/phecode-585.3-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_CKD_GRCh38.tsv.gz"),
        ("SAS_RA_PanUKBB", "sumstats_flat_files/phecode-714.1-both_sexes.tsv.bgz", "sumstats_flat_files_tabix/phecode-714.1-both_sexes.tsv.bgz.tbi", "CSA", OUT_DIR / "SAS_PanUKBB_RA_GRCh38.tsv.gz"),
    ]
    base = "https://pan-ukb-us-east-1.s3.amazonaws.com/"
    # Group Pan-UKBB jobs by S3 path so EUR & CSA sharing one .tsv.bgz download byte-ranges only ONCE
    from collections import defaultdict
    grouped = defaultdict(list)
    for name, rel_u, rel_t, pop, out_p in pan_jobs:
        if not args.refresh and out_p.exists() and out_p.stat().st_size > 1000:
            print(f">>> Skipping {name} (exists: {out_p})", flush=True)
            continue
        grouped[(rel_u, rel_t)].append((name, pop, out_p))

    for (rel_u, rel_t), targets in grouped.items():
        if len(targets) == 1:
            name, pop, out_p = targets[0]
            fetch_pan_ukbb_tabix(name, base + rel_u, base + rel_t, pop, out_p, lo, rsid_lookup, refresh=True)
            continue
        # Multi-population single-pass read
        url, tbi_url = base + rel_u, base + rel_t
        print(f"\n>>> Fetching {', '.join(t[0] for t in targets)} (single-pass S3) ...", flush=True)
        ranges = parse_tbi_ranges(fetch_curl(tbi_url), REGIONS_GRCH37)
        hdr_lines = iter_bgzf_lines(fetch_curl(url, "0-65535"))
        cols = hdr_lines[0].split("\t")
        idx = {c: i for i, c in enumerate(cols)}
        writers = []
        for name, pop, out_p in targets:
            af_c = f"af_{pop}" if f"af_{pop}" in idx else f"af_controls_{pop}"
            tmp = out_p.with_suffix(".tmp.gz")
            out_p.parent.mkdir(parents=True, exist_ok=True)
            gz = gzip.open(tmp, "wt", encoding="utf-8", newline="\n")
            gz.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
            writers.append([name, pop, out_p, tmp, gz, af_c, f"beta_{pop}", f"se_{pop}", f"neglog10_pval_{pop}", set(), 0])

        for s, e in ranges:
            for line in iter_bgzf_lines(fetch_range_chunked(url, s, e)):
                if not line or line.startswith("chr\t"):
                    continue
                parts = line.split("\t")
                if len(parts) <= idx["alt"]:
                    continue
                c = parts[idx["chr"]].strip()
                c = c[3:] if c.lower().startswith("chr") else c
                if c in ("23", "x"):
                    c = "X"
                try:
                    pos37 = int(parts[idx["pos"]])
                except ValueError:
                    continue
                if not in_grch37(c, pos37):
                    continue
                ref = parts[idx["ref"]].strip().upper()
                alt = parts[idx["alt"]].strip().upper()
                if not ref or not alt or len(ref) > 10 or len(alt) > 10 or "," in ref or "," in alt or "*" in ref or "*" in alt:
                    continue
                lifted = lo.convert_coordinate(f"chr{c}", pos37)
                if not lifted:
                    continue
                lc, pos38, _, _ = lifted[0]
                lc = lc[3:] if lc.lower().startswith("chr") else lc
                if lc in ("23", "x"):
                    lc = "X"
                if not in_grch38(lc, pos38):
                    continue
                key = (lc, pos38, alt, ref)
                rsid = rsid_lookup.get((lc, pos38, alt, ref)) or f"chr{lc}:{pos38}:{ref}:{alt}"
                for w in writers:
                    _, _, _, _, gz, af_c, b_c, se_c, p_c, seen_s, _ = w
                    if key in seen_s or len(parts) <= max(idx[af_c], idx[b_c], idx[se_c], idx[p_c]):
                        continue
                    eaf = safe_float(parts[idx[af_c]])
                    beta = safe_float(parts[idx[b_c]])
                    se = safe_float(parts[idx[se_c]])
                    nlp = safe_float(parts[idx[p_c]])
                    if None in (eaf, beta, se, nlp) or se <= 0:
                        continue
                    seen_s.add(key)
                    pval = 1e-300 if nlp > 300.0 else (10.0 ** (-nlp))
                    gz.write(f"{rsid}\t{lc}\t{pos38}\t{alt}\t{ref}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n")
                    w[10] += 1

        for name, pop, out_p, tmp, gz, *_ , kept in writers:
            gz.close()
            tmp.replace(out_p)
            print(f"  Wrote {kept:,} lifted variants ({name}) -> {out_p} ({out_p.stat().st_size/1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
