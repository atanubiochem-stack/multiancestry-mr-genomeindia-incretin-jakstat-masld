#!/usr/bin/env python3
"""
Download & extract Study 2 cis-windows (+/- 200 kb GRCh38) from:
  1. Non-tabix GWAS streams (BMI Yengo 2018, CKD Wuttke 2019, HF HERMES, CRP Said 2022)
  2. UKB-PPP EUR & CSA pQTL archives on Synapse (IL6R, GIPR, GLP1R) + olink_rsid_maps
"""

from __future__ import annotations

import gzip
import math
import subprocess
import tarfile
from pathlib import Path
from typing import Dict, List, Tuple

import requests
import synapseclient
from pyliftover import LiftOver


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

REGIONS_GRCH37: List[Tuple[str, int, int]] = [
    ("1",  154_377_669 - 400_000, 154_441_926 + 400_000),
    ("4",  88_223_105  - 400_000, 88_244_100  + 400_000),
    ("6",  26_087_454  - 400_000, 26_098_571  + 400_000),
    ("6",  39_016_574  - 400_000, 39_055_519  + 400_000),
    ("9",  4_985_033   - 400_000, 5_129_948   + 400_000),
    ("16", 31_494_323  - 400_000, 31_502_091  + 400_000),
    ("19", 10_461_204  - 400_000, 10_491_284  + 400_000),
    ("19", 46_171_444  - 400_000, 46_186_980  + 400_000),
    ("22", 37_461_045  - 400_000, 37_506_930  + 400_000),
    ("22", 44_319_641  - 400_000, 44_360_368  + 400_000),
    ("X",  153_280_000,           154_150_000),
]

RAW_DIR = Path("data/study2/raw")
OUT_DIR = Path("data/study2/gwas")


def norm_chr(s: str) -> str:
    s = s.strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return "X" if s.upper() in ("X", "23") else s


def in_grch38(c: str, pos: int) -> bool:
    return any(c == rc and b <= pos <= e for rc, b, e in REGIONS_GRCH38)


def in_grch37(c: str, pos: int) -> bool:
    return any(c == rc and b <= pos <= e for rc, b, e in REGIONS_GRCH37)


def safe_float(val: str) -> float | None:
    s = val.strip()
    if not s or s.upper() in {"NA", "NAN", ".", "NULL", "INF", "-INF"}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def download_file(url: str, dest: Path) -> None:
    import time
    dl_url = url.replace("https://ftp.ebi.ac.uk/", "http://ftp.ebi.ac.uk/")
    if dest.exists() and dest.stat().st_size > 100000:
        print(f">>> Using cached {dest}", flush=True)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    print(f">>> Downloading {dest.name} ...", flush=True)
    for attempt in range(6):
        try:
            existing = tmp.stat().st_size if tmp.exists() else 0
            headers = {"Range": f"bytes={existing}-"} if existing > 0 else {}
            with requests.get(dl_url, headers=headers, stream=True, timeout=(20, 60)) as r:
                if existing > 0 and r.status_code == 200:
                    existing = 0
                elif r.status_code not in (200, 206):
                    r.raise_for_status()
                total = int(r.headers.get("Content-Length", "0")) + existing
                mode = "ab" if (existing > 0 and r.status_code == 206) else "wb"
                written = existing
                next_log = written + 25 * 1024 * 1024
                with open(tmp, mode) as f:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
                            written += len(chunk)
                            if written >= next_log:
                                print(f"    {dest.name}: {written/(1024*1024):.1f} MB", flush=True)
                                next_log = written + 25 * 1024 * 1024
                if total > existing and written < total:
                    raise RuntimeError(f"Short read {written} < {total}")
            tmp.replace(dest)
            print(f"    Saved {dest} ({dest.stat().st_size/(1024*1024):.1f} MB)", flush=True)
            return
        except Exception as e:
            print(f"    retry {attempt + 1}/6 ({dest.name}): {e}", flush=True)
            time.sleep(min(15, 3 * (attempt + 1)))
    raise RuntimeError(f"Failed to download {url}")


def process_stream_gwas(src: Path, out_path: Path, mode: str, lo: LiftOver) -> None:
    if out_path.exists() and out_path.stat().st_size > 1000:
        print(f">>> Skipping {out_path.name} (exists)", flush=True)
        return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".tmp.gz")
    seen = set()
    kept = 0
    with gzip.open(src, "rt", encoding="utf-8", errors="replace") as fin, gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as fout:
        fout.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        hdr = fin.readline().rstrip("\r\n")
        sep = "\t" if "\t" in hdr else None
        cols = hdr.split(sep)
        idx = {c: i for i, c in enumerate(cols)}

        for line in fin:
            parts = line.rstrip("\r\n").split(sep)
            if len(parts) < 8:
                continue
            if mode == "bmi_yengo":
                c = norm_chr(parts[idx["CHR"]])
                try:
                    pos37 = int(parts[idx["POS"]])
                except ValueError:
                    continue
                if not in_grch37(c, pos37):
                    continue
                lifted = lo.convert_coordinate(f"chr{c}", pos37)
                if not lifted:
                    continue
                lc, pos, _, _ = lifted[0]
                c = norm_chr(lc)
                if not in_grch38(c, pos):
                    continue
                rsid = parts[idx["SNP"]].strip()
                ea = parts[idx["Tested_Allele"]].strip().upper()
                oa = parts[idx["Other_Allele"]].strip().upper()
                eaf = safe_float(parts[idx["Freq_Tested_Allele_in_HRS"]])
                beta = safe_float(parts[idx["BETA"]])
                se = safe_float(parts[idx["SE"]])
                pval = safe_float(parts[idx["P"]])
            elif mode == "ckd_wuttke":
                c = norm_chr(parts[idx["Chr"]])
                try:
                    pos37 = int(parts[idx["Pos_b37"]])
                except ValueError:
                    continue
                if not in_grch37(c, pos37):
                    continue
                lifted = lo.convert_coordinate(f"chr{c}", pos37)
                if not lifted:
                    continue
                lc, pos, _, _ = lifted[0]
                c = norm_chr(lc)
                if not in_grch38(c, pos):
                    continue
                rsid = parts[idx["RSID"]].strip()
                ea = parts[idx["Allele1"]].strip().upper()
                oa = parts[idx["Allele2"]].strip().upper()
                eaf = safe_float(parts[idx["Freq1"]])
                beta = safe_float(parts[idx["Effect"]])
                se = safe_float(parts[idx["StdErr"]])
                pval = safe_float(parts[idx["P-value"]])
            elif mode == "gwas_harm":
                c = norm_chr(parts[idx["hm_chrom"]])
                try:
                    pos = int(parts[idx["hm_pos"]])
                except ValueError:
                    continue
                if not in_grch38(c, pos):
                    continue
                rsid = parts[idx["hm_rsid"]].strip()
                if not rsid or rsid == "NA":
                    rsid = parts[idx["variant_id"]].strip()
                ea = parts[idx["hm_effect_allele"]].strip().upper()
                oa = parts[idx["hm_other_allele"]].strip().upper()
                eaf = safe_float(parts[idx["hm_effect_allele_frequency"]])
                if eaf is None and "effect_allele_frequency" in idx:
                    eaf = safe_float(parts[idx["effect_allele_frequency"]])
                beta = safe_float(parts[idx["hm_beta"]])
                if beta is None and "beta" in idx:
                    beta = safe_float(parts[idx["beta"]])
                se = safe_float(parts[idx["standard_error"]])
                pval = safe_float(parts[idx["p_value"]])
            else:
                raise ValueError(mode)

            if not ea or not oa or len(ea) > 10 or len(oa) > 10 or "," in ea or "," in oa or "*" in ea or "*" in oa or not rsid or rsid == "NA":
                continue
            if beta is None or se is None or se <= 0 or pval is None:
                continue
            key = (c, pos, ea, oa, rsid)
            if key in seen:
                continue
            seen.add(key)
            eaf_s = f"{eaf:.6g}" if eaf is not None else "NA"
            fout.write(f"{rsid}\t{c}\t{pos}\t{ea}\t{oa}\t{eaf_s}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n")
            kept += 1

    tmp.replace(out_path)
    print(f"  Wrote {kept:,} variants -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


def load_olink_map(map_path: Path) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    with gzip.open(map_path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(idx["ID"], idx["POS38"], idx["rsid"]):
                continue
            vid = parts[idx["ID"]]
            chrom = norm_chr(vid.split(":", 1)[0])
            pos_s = parts[idx["POS38"]]
            if not pos_s.isdigit():
                continue
            if not in_grch38(chrom, int(pos_s)):
                continue
            rs = parts[idx["rsid"]].strip()
            if rs.startswith("rs"):
                mapping[vid] = rs
    print(f"  Loaded {len(mapping):,} cis-window rsIDs from {map_path.name}", flush=True)
    return mapping


def process_ukbppp_tar(syn: synapseclient.Synapse, syn_id: str, target_chr: str, rsid_map: Dict[str, str], out_path: Path) -> None:
    if out_path.exists() and out_path.stat().st_size > 1000:
        print(f">>> Skipping {out_path.name} (exists)", flush=True)
        return
    dl_dir = RAW_DIR / "ukbppp"
    dl_dir.mkdir(parents=True, exist_ok=True)
    ent = syn.get(syn_id, downloadFile=False)
    fh = syn._getFileHandleDownload(ent.dataFileHandleId, ent.id, objectType="FileEntity")
    fname = fh["fileHandle"]["fileName"]
    fsize = int(fh["fileHandle"]["contentSize"])
    # Include syn_id prefix so EUR and SAS tars with identical filenames never collide
    tar_path = dl_dir / f"{syn_id}_{fname}"
    legacy_path = dl_dir / fname
    if legacy_path.exists() and legacy_path.stat().st_size == fsize and not tar_path.exists():
        legacy_path.replace(tar_path)
    if not (tar_path.exists() and tar_path.stat().st_size == fsize):
        print(f">>> Downloading UKB-PPP {syn_id} ({fsize/(1024*1024):.1f} MB) -> {out_path.name} ...", flush=True)
        download_file(fh["preSignedURL"], tar_path)
    gz_extract = dl_dir / f"{syn_id}_chr{target_chr}.gz"
    with tarfile.open(tar_path, "r") as tf:
        members = [m for m in tf.getmembers() if f"_chr{target_chr}_" in m.name]
        with tf.extractfile(members[0]) as src, open(gz_extract, "wb") as dst:
            dst.write(src.read())

    tmp = out_path.with_suffix(".tmp.gz")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    seen = set()
    with gzip.open(gz_extract, "rt", encoding="utf-8", errors="replace") as fin, gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as fout:
        fout.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        cols = fin.readline().rstrip("\r\n").split()
        idx = {c: i for i, c in enumerate(cols)}
        for line in fin:
            parts = line.rstrip("\r\n").split()
            if len(parts) <= idx["LOG10P"]:
                continue
            c = norm_chr(parts[idx["CHROM"]])
            pos = int(parts[idx["GENPOS"]])
            if not in_grch38(c, pos):
                continue
            ea = parts[idx["ALLELE1"]].upper()
            oa = parts[idx["ALLELE0"]].upper()
            if len(ea) != 1 or len(oa) != 1:
                continue
            eaf = safe_float(parts[idx["A1FREQ"]])
            beta = safe_float(parts[idx["BETA"]])
            se = safe_float(parts[idx["SE"]])
            nlp = safe_float(parts[idx["LOG10P"]])
            if None in (eaf, beta, se, nlp) or se <= 0:
                continue
            vid = parts[idx["ID"]]
            rsid = rsid_map.get(vid, vid)
            if not rsid.startswith("rs"):
                continue
            key = (c, pos, ea, oa, rsid)
            if key in seen:
                continue
            seen.add(key)
            pval = 1e-300 if nlp > 300.0 else (10.0 ** (-nlp))
            fout.write(f"{rsid}\t{c}\t{pos}\t{ea}\t{oa}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n")
            kept += 1
    tmp.replace(out_path)
    print(f"  Wrote {kept:,} variants -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--stream-only", action="store_true", help="Skip Synapse UKB-PPP downloads and run GWAS streams only")
    args = ap.parse_args()

    if not args.stream_only:
        # 1. Synapse UKB-PPP pQTLs (IL6R, GIPR, GLP1R)
        tok_file = Path("Synapse token.txt")
        raw = tok_file.read_text(encoding="utf-8-sig", errors="ignore").strip()
        token = raw.split("=", 1)[1].strip() if "=" in raw and raw.split("=", 1)[0].strip().upper().endswith("TOKEN") else raw
        token = token.strip().strip('"').strip("'")
        syn = synapseclient.Synapse(silent=True)
        syn.login(authToken=token, silent=True)

        dl_dir = RAW_DIR / "ukbppp"
        dl_dir.mkdir(parents=True, exist_ok=True)
        chr1_map = load_olink_map(Path("data/raw/ukbppp/olink_rsid_map_mac5_info03_b0_7_chr1_patched_v2.tsv.gz"))
        chr6_map = load_olink_map(Path(syn.get("syn51397018", downloadLocation=str(dl_dir)).path))
        chr19_map = load_olink_map(Path(syn.get("syn51397031", downloadLocation=str(dl_dir)).path))

        process_ukbppp_tar(syn, "syn51470461", "1", chr1_map, OUT_DIR / "EUR_IL6R_UKBPPP_GRCh38.tsv.gz")
        process_ukbppp_tar(syn, "syn51521409", "1", chr1_map, OUT_DIR / "SAS_IL6R_UKBPPP_GRCh38.tsv.gz")
        process_ukbppp_tar(syn, "syn52362780", "19", chr19_map, OUT_DIR / "EUR_GIPR_UKBPPP_GRCh38.tsv.gz")
        process_ukbppp_tar(syn, "syn52324178", "19", chr19_map, OUT_DIR / "SAS_GIPR_UKBPPP_GRCh38.tsv.gz")
        process_ukbppp_tar(syn, "syn52362042", "6", chr6_map, OUT_DIR / "EUR_GLP1R_UKBPPP_GRCh38.tsv.gz")
        process_ukbppp_tar(syn, "syn52323482", "6", chr6_map, OUT_DIR / "SAS_GLP1R_UKBPPP_GRCh38.tsv.gz")

    # 2. Non-tabix GWAS streams (BMI Yengo 2018, CKD Wuttke 2019, HF HERMES, CRP Said 2022)
    lo = LiftOver("data/pan_ukbb/hg19ToHg38.over.chain.gz")
    stream_jobs = [
        (
            "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006900/Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz",
            RAW_DIR / "GCST006900_BMI_Yengo2018.txt.gz",
            OUT_DIR / "EUR_BMI_Yengo2018_GRCh38.tsv.gz",
            "bmi_yengo",
        ),
        (
            "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008065/CKD_overall_EA_JW_20180223_nstud23.dbgap.txt.gz",
            RAW_DIR / "CKD_overall_EA_JW_20180223_nstud23.dbgap.txt.gz",
            OUT_DIR / "EUR_CKD_Wuttke2019_GRCh38.tsv.gz",
            "ckd_wuttke",
        ),
        (
            "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009541/harmonised/31919418-GCST009541-EFO_0003144.h.tsv.gz",
            RAW_DIR / "31919418-GCST009541-EFO_0003144.h.tsv.gz",
            OUT_DIR / "EUR_HF_HERMES_GRCh38.tsv.gz",
            "gwas_harm",
        ),
        (
            "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90029001-GCST90030000/GCST90029070/harmonised/35459240-GCST90029070-EFO_0004458.h.tsv.gz",
            RAW_DIR / "35459240-GCST90029070-EFO_0004458.h.tsv.gz",
            OUT_DIR / "EUR_CRP_Said2022_GRCh38.tsv.gz",
            "gwas_harm",
        ),
    ]
    for url, raw_p, out_p, mode in stream_jobs:
        if out_p.exists() and out_p.stat().st_size > 1000:
            print(f">>> Skipping {out_p.name} (exists)", flush=True)
            continue
        download_file(url, raw_p)
        process_stream_gwas(raw_p, out_p, mode, lo)


if __name__ == "__main__":
    main()
