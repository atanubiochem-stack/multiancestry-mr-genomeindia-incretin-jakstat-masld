#!/usr/bin/env python3
"""Extract Pan-UKBB EUR Reticulocyte (30250), RDW (30070), and Haemoglobin (30020)
+/-250 kb around Study 2 GLP1R, GIPR, SLC5A2 (+ TMPRSS6, HFE controls) via HTTP Range tabix!
"""
import gzip, struct, time
from pathlib import Path
from typing import List
import requests
from pyliftover import LiftOver

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
OUT_DIR = ROOT / "data/study2/gwas_ery_ext"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CHAIN = ROOT / "data/pan_ukbb/hg19ToHg38.over.chain.gz"
SESSION = requests.Session()

# Exact GRCh37 (hg19) gene bounds (Pan-UKBB tabix flat files are GRCh37)
REGIONS_GRCH37 = [
    ("GLP1R",   "6",  39016574 - 250_000, 39055519 + 250_000),
    ("GIPR",    "19", 46171479 - 250_000, 46186980 + 250_000),
    ("SLC5A2",  "16", 31494323 - 250_000, 31502181 + 250_000),
    ("TMPRSS6", "22", 37461045 - 250_000, 37506930 + 250_000),
    ("HFE",     "6",  26087454 - 250_000, 26098571 + 250_000),
]

targets = {}
with gzip.open(ROOT / "data/pan_ukbb/phenotype_manifest.tsv.bgz", "rt", encoding="utf-8", errors="replace") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    idx = {k: i for i, k in enumerate(hdr)}
    for line in f:
        cols = line.rstrip("\n").split("\t")
        if cols[0] == "continuous" and cols[idx["phenocode"]] in ("30020", "30070", "30250"):
            pc = cols[idx["phenocode"]]
            # Prefer exact standard pheno (not coding/modifier duplicates if any)
            if pc not in targets or cols[idx.get("modifier", 0)] in ("irnt", ""):
                s3 = cols[idx["aws_path"]]
                url = s3.replace("s3://pan-ukb-us-east-1/", "https://pan-ukb-us-east-1.s3.amazonaws.com/")
                n_eur = cols[idx["n_cases_EUR"]] if "n_cases_EUR" in idx else ""
                targets[pc] = (cols[idx["description"]], url, n_eur, cols[idx.get("modifier", 0)])

print("Found Pan-UKBB URLs:", flush=True)
for k, v in sorted(targets.items()):
    print(f"  {k}: {v[0]} | mod={v[3]} | N_EUR={v[2]} | {v[1]}", flush=True)

def fetch_bytes(url: str, br: str | None = None) -> bytes:
    headers = {"Range": f"bytes={br}"} if br else {}
    for att in range(5):
        try:
            r = SESSION.get(url, headers=headers, timeout=(15, 60))
            if r.status_code not in (200, 206):
                r.raise_for_status()
            return r.content
        except Exception as e:
            print(f"  retry {att+1}: {e}", flush=True)
            time.sleep(2 * (att + 1))
    raise RuntimeError(f"Failed {url} {br}")

def reg2bins(beg: int, end: int) -> set[int]:
    bins = {0}; end -= 1
    for shift, offset in [(26,1),(23,9),(20,73),(17,585),(14,4681)]:
        for k in range(offset + (beg >> shift), offset + (end >> shift) + 1):
            bins.add(k)
    return bins

def parse_tbi(tbi_bytes: bytes, regs):
    raw = gzip.decompress(tbi_bytes)
    n_ref, _, _, _, _, _, _, l_nm = struct.unpack_from("<8i", raw, 4)
    off = 36
    names = [n.decode() for n in raw[off:off+l_nm].split(b"\x00")[:-1]]
    off += l_nm
    tgt = {}
    for i, nm in enumerate(names):
        c = nm.replace("chr", "")
        for g, rc, b, e in regs:
            if c == rc:
                tgt.setdefault(i, []).append((b - 1, e))
    ivs = []
    for ri in range(n_ref):
        n_bin = struct.unpack_from("<i", raw, off)[0]; off += 4
        bdata = {}
        need = ri in tgt
        for _ in range(n_bin):
            bid, nc = struct.unpack_from("<Ii", raw, off); off += 8
            if need:
                bdata[bid] = [struct.unpack_from("<QQ", raw, off + 16*k) for k in range(nc)]
            off += 16 * nc
        n_intv = struct.unpack_from("<i", raw, off)[0]; off += 4
        if need:
            intv = struct.unpack_from(f"<{n_intv}Q", raw, off)
            for beg, end in tgt[ri]:
                li = beg >> 14
                mv = intv[li] if li < n_intv else 0
                for b in reg2bins(beg, end):
                    for cb, ce in bdata.get(b, ()):
                        if ce > mv:
                            ivs.append((max(cb, mv) >> 16, (ce >> 16) + 65536))
        off += 8 * n_intv
    ivs.sort()
    merged = []
    for s, e in ivs:
        if merged and s <= merged[-1][1] + 65536:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return merged

def iter_bgzf(buf: bytes) -> List[str]:
    pos = 0; chunks = []; n = len(buf)
    while pos + 18 <= n:
        if buf[pos] != 31 or buf[pos+1] != 139 or not (buf[pos+3] & 4): break
        xlen = struct.unpack_from("<H", buf, pos+10)[0]
        sub = pos + 12; esub = sub + xlen; bsize = None
        while sub + 4 <= esub:
            si1, si2, sl = struct.unpack_from("<BBH", buf, sub)
            if si1 == 66 and si2 == 67 and sl == 2:
                bsize = struct.unpack_from("<H", buf, sub+4)[0]; break
            sub += 4 + sl
        if bsize is None or pos + bsize + 1 > n: break
        chunks.append(gzip.decompress(buf[pos:pos+bsize+1]))
        pos += bsize + 1
    return b"".join(chunks).decode("utf-8", "replace").splitlines()

lo = LiftOver(str(CHAIN))
print(f"Loaded local liftover chain: {CHAIN}", flush=True)

for pc, (desc, url, n_eur, mod) in sorted(targets.items()):
    label = {"30020": "Hb", "30070": "RDW", "30250": "Retic"}[pc]
    out_p = OUT_DIR / f"EUR_{label}_{pc}_PanUKBB_GRCh38.tsv.gz"
    if out_p.exists() and out_p.stat().st_size > 1000:
        print(f"Skipping {label} (exists)", flush=True); continue
    print(f"\n>>> Fetching {label} ({pc}: {desc}, mod={mod}, N_EUR={n_eur})", flush=True)
    tbi = fetch_bytes(url + ".tbi")
    ranges = parse_tbi(tbi, REGIONS_GRCH37)
    hdr = iter_bgzf(fetch_bytes(url, "0-65535"))[0].split("\t")
    hix = {c: i for i, c in enumerate(hdr)}
    print(f"  {len(ranges)} byte ranges; cols={hdr[:14]}", flush=True)
    bc = hix.get("beta_EUR")
    sc = hix.get("se_EUR")
    pc_col = hix.get("neglog10_pval_EUR")
    ac = hix.get("af_EUR")
    lc = hix.get("low_confidence_EUR")
    if bc is None:
        print("  EUR columns missing! available:", [c for c in hdr if "beta" in c][:10])
        continue
    kept = 0
    with gzip.open(out_p, "wt", encoding="utf-8") as fout:
        fout.write("chr\tpos_grch37\tpos_grch38\tref\talt\teaf\tbeta\tse\tpval\tlow_conf\tgene\n")
        for s, e in ranges:
            cur = s; bufs = []
            while cur <= e:
                nxt = min(e, cur + 2_097_152 - 1)
                d = fetch_bytes(url, f"{cur}-{nxt}")
                bufs.append(d)
                if len(d) < (nxt - cur + 1): break
                cur = nxt + 1
            for line in iter_bgzf(b"".join(bufs)):
                if line.startswith("chr\t"): continue
                cols = line.split("\t")
                if len(cols) <= max(bc, sc, pc_col): continue
                c = cols[0]
                try: p37 = int(cols[1])
                except ValueError: continue
                ghit = next((g for g, rc, lo37, hi37 in REGIONS_GRCH37 if c == rc and lo37 <= p37 <= hi37), None)
                if not ghit: continue
                b, se, nlp = cols[bc], cols[sc], cols[pc_col]
                if not b or b == "NA" or not se or se == "NA" or not nlp or nlp == "NA": continue
                try:
                    pval = 10.0 ** (-float(nlp))
                    if pval < 1e-300: pval = 1e-300
                except ValueError: continue
                lf = lo.convert_coordinate("chr" + c, p37)
                p38 = str(int(lf[0][1])) if lf else ""
                eaf = cols[ac] if ac is not None and ac < len(cols) else ""
                lconf = cols[lc] if lc is not None and lc < len(cols) else ""
                fout.write(f"{c}\t{p37}\t{p38}\t{cols[2]}\t{cols[3]}\t{eaf}\t{b}\t{se}\t{pval:.6e}\t{lconf}\t{ghit}\n")
                kept += 1
    print(f"  DONE {out_p.name}: {kept:,} rows ({out_p.stat().st_size:,} B)", flush=True)
