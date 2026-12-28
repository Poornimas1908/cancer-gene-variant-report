import gzip
import random

SRC = "data/clinvar/clinvar_cancer_genes.vcf.gz"
OUT = "data/test/clinvar_testset.vcf.gz"
PANEL = {"BRCA1", "TP53", "NF1", "RAD51C", "RAD51D", "BRIP1", "ERBB2"}
N_PER_CLASS = 250
GOOD_REVIEW = {"criteria_provided,_multiple_submitters,_no_conflicts",
               "reviewed_by_expert_panel", "practice_guideline"}
PATH = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BENIGN = {"Benign", "Likely_benign", "Benign/Likely_benign"}

random.seed(42)   # same sample every time


def parse_info(text):
    d = {}
    for item in text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d


header, path_lines, benign_lines = [], [], []
with gzip.open(SRC, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            header.append(line)
            continue
        f = line.rstrip("\n").split("\t")
        ref, alt = f[3], f[4]
        if "," in alt or alt.startswith("<") or len(ref) > 50 or len(alt) > 50:
            continue
        info = parse_info(f[7])
        genes = {g.split(":")[0] for g in info.get("GENEINFO", "").split("|")}
        if not (genes & PANEL):
            continue
        if info.get("CLNREVSTAT") not in GOOD_REVIEW:
            continue
        sig = info.get("CLNSIG")
        if sig in PATH:
            path_lines.append(line)
        elif sig in BENIGN:
            benign_lines.append(line)

print("Available (well-reviewed): pathogenic", len(path_lines), "| benign", len(benign_lines))
chosen = random.sample(path_lines, min(N_PER_CLASS, len(path_lines))) \
       + random.sample(benign_lines, min(N_PER_CLASS, len(benign_lines)))
with gzip.open(OUT, "wt") as out:
    out.writelines(header)
    out.writelines(chosen)
print("Test set size:", len(chosen), "->", OUT)
