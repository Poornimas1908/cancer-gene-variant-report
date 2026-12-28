import csv
import gzip
import sys
import time

import requests

DEFAULT_VCF = "data/vcf/HG003_chr17.clinvar.vcf.gz"
DEFAULT_OUT = "results/variants_annotated.tsv"
URL = "https://rest.ensembl.org/vep/human/region"
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}
PARAMS = {"canonical": 1, "hgvs": 1, "AlphaMissense": 1, "REVEL": 1,
          "af_gnomade": 1, "af_gnomadg": 1}
BATCH = 100
SKIP_POPS = ("_ami", "_remaining")   # small or bottlenecked groups
PANEL_GENES = {"BRCA1", "TP53", "NF1", "RAD51C", "RAD51D", "BRIP1", "ERBB2"}

COLUMNS = ["chrom", "pos", "ref", "alt", "gene", "impact", "consequence",
           "transcript", "hgvsc", "hgvsp", "am_class", "am_score", "revel",
           "gnomade_af", "gnomadg_af", "gnomad_max_af", "n_freq_records",
           "clnsig", "clnrevstat"]


def parse_info(text):
    info = {}
    for item in text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            info[k] = v
    return info


def read_vcf(path):
    variants = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = f[0], f[1], f[3], f[4]
            if alt.startswith("<") or "*" in alt:
                continue
            info = parse_info(f[7])
            variants.append({
                "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                "clnsig": info.get("CLNSIG", "."),
                "clnrevstat": info.get("CLNREVSTAT", "."),
            })
    return variants


def vep_string(v):
    chrom = v["chrom"].replace("chr", "")
    return f"{chrom} {v['pos']} . {v['ref']} {v['alt']} . . ."


def query(batch):
    body = {"variants": [vep_string(v) for v in batch]}
    for _ in range(5):
        r = requests.post(URL, headers=HEADERS, params=PARAMS, json=body, timeout=300)
        if r.status_code == 200:
            return r.json()
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 2)))
            continue
        print("Error", r.status_code, r.text[:300])
        time.sleep(2)
    raise SystemExit("Ensembl request failed repeatedly. See the error above.")


def pick(item):
    """Choose one transcript per variant: panel genes first, then canonical."""
    tcs = item.get("transcript_consequences", [])
    panel = [t for t in tcs if t.get("gene_symbol") in PANEL_GENES]
    pool = panel or tcs
    canon = [t for t in pool if t.get("canonical") == 1]
    return (canon or pool or [None])[0]


def walk(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield k, v
            yield from walk(v)
    elif isinstance(obj, list):
        for x in obj:
            yield from walk(x)


def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def first_number(value):
    f = to_float(value)
    if f is not None:
        return f
    if isinstance(value, (dict, list)):
        for _, v in walk(value):
            f = to_float(v)
            if f is not None:
                return f
    return None


def fmt(x):
    if x is None or x == "":
        return ""
    return f"{x:.6g}" if isinstance(x, float) else x


def get_predictors(t):
    am_class, am_score, revel = "", None, None
    for k, v in walk(t):
        kl = k.lower()
        if kl == "am_class" and isinstance(v, str) and not am_class:
            am_class = v
        elif kl == "am_pathogenicity" and am_score is None:
            am_score = to_float(v)
        elif "revel" in kl and revel is None:
            revel = first_number(v)
    return am_class, am_score, revel


def get_freqs(item, alt):
    e = g = None
    pops = []
    n = 0
    for cv in item.get("colocated_variants", []):
        freqs = cv.get("frequencies", {}).get(alt)
        if not freqs:
            continue
        n += 1
        for pop, val in freqs.items():
            p, f = pop.lower(), to_float(val)
            if f is None:
                continue
            if p == "gnomade":
                e = max(e or 0.0, f)
            elif p == "gnomadg":
                g = max(g or 0.0, f)
            if p.startswith(("gnomade", "gnomadg")) and not p.endswith(SKIP_POPS):
                pops.append(f)
    return e, g, (max(pops) if pops else None), n


def main(vcf=DEFAULT_VCF, out=DEFAULT_OUT):
    variants = read_vcf(vcf)
    print("Variants read:", len(variants))
    seen = {"matched": 0, "alphamissense": 0, "revel": 0, "gnomad": 0}
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLUMNS)
        for i in range(0, len(variants), BATCH):
            batch = variants[i:i + BATCH]
            by_input = {r.get("input"): r for r in query(batch)}
            for v in batch:
                item = by_input.get(vep_string(v))
                base = [v["chrom"], v["pos"], v["ref"], v["alt"]]
                tail = [v["clnsig"], v["clnrevstat"]]
                if item is None:
                    w.writerow(base + [""] * 13 + tail)
                    continue
                seen["matched"] += 1
                t = pick(item)
                if t:
                    first = [t.get("gene_symbol", ""), t.get("impact", ""),
                             ",".join(t.get("consequence_terms", [])),
                             t.get("transcript_id", ""), t.get("hgvsc", ""),
                             t.get("hgvsp", "")]
                    am_class, am_score, revel = get_predictors(t)
                else:
                    first = ["", "MODIFIER", item.get("most_severe_consequence", ""),
                             "", "", ""]
                    am_class, am_score, revel = "", None, None
                e, g, mx, n = get_freqs(item, v["alt"])
                seen["alphamissense"] += am_score is not None
                seen["revel"] += revel is not None
                seen["gnomad"] += mx is not None or e is not None or g is not None
                w.writerow(base + first + [am_class, fmt(am_score), fmt(revel),
                                           fmt(e), fmt(g), fmt(mx), n] + tail)
            print(f"Done {min(i + BATCH, len(variants))}/{len(variants)}")
            time.sleep(0.5)
    print("--- Check: how many variants received each field ---")
    for k, val in seen.items():
        print(f"{k}: {val}")
    print("Saved:", out)


if __name__ == "__main__":
    args = sys.argv[1:]
    main(*args) if args else main()
