#!/usr/bin/env python3
"""
Annotate GenomeIndia (9768GI_SummaryStats) exonic & splice-region variants (+/-25 bp)
across the 6 Study 2 drug-target MANE Select transcripts using Ensembl REST VEP + LOFTEE:
  - GLP1R  (chr6,  ENST00000373256)
  - GIPR   (chr19, ENST00000590918)
  - SLC5A2 (chr16, ENST00000330498)
  - IL6R   (chr1,  ENST00000368485)
  - TYK2   (chr19, ENST00000525621)
  - JAK2   (chr9,  ENST00000381652)

Produces: data/study2/genomeindia/study2_loci_vep_loftee.tsv.gz
"""

from __future__ import annotations

import gzip
import json
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple


GENES = [
    {
        "gene": "IL6R",
        "chr": "1",
        "tx_id": "ENST00000368485",
        "struct_json": Path("data/study2/genomeindia/raw/IL6R_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr1.tsv"),
    },
    {
        "gene": "GLP1R",
        "chr": "6",
        "tx_id": "ENST00000373256",
        "struct_json": Path("data/study2/genomeindia/raw/GLP1R_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr6.tsv"),
    },
    {
        "gene": "JAK2",
        "chr": "9",
        "tx_id": "ENST00000381652",
        "struct_json": Path("data/study2/genomeindia/raw/JAK2_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr9.tsv"),
    },
    {
        "gene": "SLC5A2",
        "chr": "16",
        "tx_id": "ENST00000330498",
        "struct_json": Path("data/study2/genomeindia/raw/SLC5A2_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr16.tsv"),
    },
    {
        "gene": "TYK2",
        "chr": "19",
        "tx_id": "ENST00000525621",
        "struct_json": Path("data/study2/genomeindia/raw/TYK2_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr19.tsv"),
    },
    {
        "gene": "GIPR",
        "chr": "19",
        "tx_id": "ENST00000590918",
        "struct_json": Path("data/study2/genomeindia/raw/GIPR_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr19.tsv"),
    },
    {
        "gene": "HSD17B13",
        "chr": "4",
        "tx_id": "ENST00000328546",
        "struct_json": Path("data/study2/genomeindia/raw/HSD17B13_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr4.tsv"),
    },
    {
        "gene": "PNPLA3",
        "chr": "22",
        "tx_id": "ENST00000216180",
        "struct_json": Path("data/study2/genomeindia/raw/PNPLA3_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr22.tsv"),
    },
    {
        "gene": "TMPRSS6",
        "chr": "22",
        "tx_id": "ENST00000676104",
        "struct_json": Path("data/study2/genomeindia/raw/TMPRSS6_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr22.tsv"),
    },
    {
        "gene": "HFE",
        "chr": "6",
        "tx_id": "ENST00000357618",
        "struct_json": Path("data/study2/genomeindia/raw/HFE_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr6.tsv"),
    },
]

OUT_PATH = Path("data/study2/genomeindia/study2_loci_vep_loftee.tsv.gz")
SPLICE_PAD = 25


def load_exon_intervals(struct_json: Path, pad: int = SPLICE_PAD) -> List[Tuple[int, int]]:
    data = json.loads(struct_json.read_text(encoding="utf-8"))
    exons = data.get("Exon", [])
    intervals = sorted((int(e["start"]) - pad, int(e["end"]) + pad) for e in exons)
    merged: List[Tuple[int, int]] = []
    for s, e in intervals:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return merged


def overlaps_any(pos: int, ref_len: int, intervals: List[Tuple[int, int]]) -> bool:
    v_start = pos
    v_end = pos + max(1, ref_len) - 1
    for s, e in intervals:
        if v_end >= s and v_start <= e:
            return True
    return False


def query_vep_batch(vcf_lines: List[str]) -> List[dict]:
    url = "https://rest.ensembl.org/vep/human/region?LoF=loftee"
    body = json.dumps({"variants": vcf_lines}).encode("utf-8")
    for attempt in range(4):
        req = urllib.request.Request(
            url,
            data=body,
            headers={"Content-Type": "application/json", "Accept": "application/json", "Connection": "close"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                return json.load(resp)
        except urllib.error.HTTPError as e:
            err_body = ""
            try:
                err_body = e.read().decode("utf-8", errors="ignore")[:160]
            except Exception:
                pass
            print(f"  [VEP HTTP {e.code}] retry {attempt+1}/4: {err_body}", flush=True)
            if e.code == 429:
                wait = float(e.headers.get("Retry-After", 3.0))
                time.sleep(wait)
            elif e.code == 400 and len(vcf_lines) > 1:
                break
            else:
                time.sleep(2.0 * (attempt + 1))
        except Exception as e:
            print(f"  [VEP {type(e).__name__}] retry {attempt+1}/4: {e}", flush=True)
            time.sleep(2.0 * (attempt + 1))
    if len(vcf_lines) > 1:
        mid = len(vcf_lines) // 2
        return query_vep_batch(vcf_lines[:mid]) + query_vep_batch(vcf_lines[mid:])
    print(f"  [VEP SKIP] single variant failed: {vcf_lines[0]}", flush=True)
    return []


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    by_tsv: Dict[Path, List[dict]] = defaultdict(list)
    for gcfg in GENES:
        gcfg["intervals"] = load_exon_intervals(gcfg["struct_json"])
        gcfg["min_pos"] = gcfg["intervals"][0][0]
        gcfg["max_pos"] = gcfg["intervals"][-1][1]
        gcfg["candidates"] = []
        by_tsv[gcfg["gi_tsv"]].append(gcfg)

    for gi_tsv, gcfgs in by_tsv.items():
        gcfgs_sorted = sorted(gcfgs, key=lambda x: x["min_pos"])
        overall_max = max(x["max_pos"] for x in gcfgs_sorted)
        with open(gi_tsv, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue
                if pos > overall_max:
                    break
                for gcfg in gcfgs_sorted:
                    if pos < gcfg["min_pos"] or pos > gcfg["max_pos"]:
                        continue
                    ref = parts[3].strip().upper()
                    alt = parts[4].strip().upper()
                    if not ref or not alt or "*" in alt or "," in alt:
                        continue
                    if not overlaps_any(pos, len(ref), gcfg["intervals"]):
                        continue
                    try:
                        af = float(parts[5])
                    except ValueError:
                        continue
                    gcfg["candidates"].append((pos, ref, alt, af))

    all_rows: List[Tuple[str, str, int, str, str, float, str, str, str, str]] = []
    cache_dir = Path("data/study2/genomeindia/raw/vep_cache")
    cache_dir.mkdir(parents=True, exist_ok=True)
    for gcfg in GENES:
        gene = gcfg["gene"]
        chrom = gcfg["chr"]
        tx_id = gcfg["tx_id"]
        candidates = gcfg["candidates"]
        print(f"[{gene}] Found {len(candidates)} GenomeIndia variants in {tx_id} exons (+/-{SPLICE_PAD} bp)", flush=True)

        cache_file = cache_dir / f"{gene}_vep.json"
        if cache_file.exists():
            gene_rows = [tuple(r) for r in json.loads(cache_file.read_text(encoding="utf-8"))]
            all_rows.extend(gene_rows)
            print(f"[{gene}] Loaded {len(gene_rows)} cached rows", flush=True)
            continue

        gene_rows: List[Tuple[str, str, int, str, str, float, str, str, str, str]] = []
        batch_size = 25
        for i in range(0, len(candidates), batch_size):
            batch = candidates[i : i + batch_size]
            vcf_lines = [f"{chrom} {pos} {gene}_{pos}_{ref}_{alt} {ref} {alt} . . ." for pos, ref, alt, _ in batch]
            vep_res = query_vep_batch(vcf_lines)
            time.sleep(0.25)

            af_lookup = {f"{gene}_{pos}_{ref}_{alt}": (pos, ref, alt, af) for pos, ref, alt, af in batch}
            for item in vep_res:
                vid = item.get("id", "")
                if vid not in af_lookup:
                    continue
                pos, ref, alt, af = af_lookup[vid]
                tx_csqs = [
                    tc for tc in item.get("transcript_consequences", [])
                    if tc.get("transcript_id") == tx_id
                ]
                if not tx_csqs:
                    conseq = item.get("most_severe_consequence", "")
                    loftee_hc = "FALSE"
                    impact = ""
                    aa = ""
                else:
                    tc = tx_csqs[0]
                    conseq = ",".join(tc.get("consequence_terms", []))
                    lof_val = str(tc.get("lof") or "").upper()
                    loftee_hc = "TRUE" if lof_val == "HC" else "FALSE"
                    impact = str(tc.get("impact") or "")
                    aa_ch = str(tc.get("amino_acids") or "")
                    ppos = str(tc.get("protein_start") or "")
                    aa = f"{aa_ch}@{ppos}" if aa_ch and ppos else ""
                gene_rows.append((gene, chrom, pos, ref, alt, af, conseq, loftee_hc, tx_id, f"{impact}|{aa}"))

            print(f"[{gene}] Annotated {min(i + batch_size, len(candidates))}/{len(candidates)}", flush=True)

        cache_file.write_text(json.dumps(gene_rows), encoding="utf-8")
        all_rows.extend(gene_rows)

    with gzip.open(OUT_PATH, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("gene\tchr\tpos_grch38\tref\talt\taf_gi\tconsequence\tloftee_hc\ttx_id\timpact_aa\n")
        for gene, chrom, pos, ref, alt, af, conseq, hc, tx_id, imp in all_rows:
            gz.write(f"{gene}\t{chrom}\t{pos}\t{ref}\t{alt}\t{af:.8g}\t{conseq}\t{hc}\t{tx_id}\t{imp}\n")

    hc_count = sum(1 for r in all_rows if r[7] == "TRUE")
    print(f"[DONE] Wrote {len(all_rows)} annotated variants ({hc_count} LOFTEE HC pLoF) -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
