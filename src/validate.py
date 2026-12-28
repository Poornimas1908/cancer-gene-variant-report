import sys

import pandas as pd

import acmg_lite as rules
import annotate_vep as ann

TEST_VCF = "data/test/clinvar_testset.vcf.gz"
ANN_OUT = "results/validation_annotated.tsv"
RES_OUT = "results/validation_results.tsv"

if "--skip-annotate" not in sys.argv:
    ann.main(TEST_VCF, ANN_OUT)

df = rules.load_and_classify(ANN_OUT)


def group(c):
    if c in ("Pathogenic", "Likely pathogenic"):
        return "P/LP"
    if c in ("Benign", "Likely benign"):
        return "B/LB"
    if c == "Uncertain significance":
        return "VUS"
    return "Not assessed"


def vtype(c):
    terms = set(str(c).split(","))
    if terms & rules.LOF_TERMS:
        return "loss-of-function"
    if "missense_variant" in terms:
        return "missense"
    if "synonymous_variant" in terms:
        return "synonymous"
    return "other/non-coding"


df["pred"] = df["acmg_class"].map(group)
df["type"] = df["consequence"].apply(vtype)
df.to_csv(RES_OUT, sep="\t", index=False)

print("\n===== Confusion table (rows = ClinVar, columns = our tool) =====")
print(pd.crosstab(df["clinvar_simple"], df["pred"]).to_string())

for truth, name, wrong in [("P/LP", "PATHOGENIC", "B/LB"), ("B/LB", "BENIGN", "P/LP")]:
    s = df[df["clinvar_simple"] == truth]
    n = len(s)
    if n == 0:
        continue
    ok = (s["pred"] == truth).sum()
    vus = (s["pred"] == "VUS").sum()
    na = (s["pred"] == "Not assessed").sum()
    bad = (s["pred"] == wrong).sum()
    print(f"\n--- ClinVar {name} variants: {n} ---")
    print(f"correct call:              {ok} ({100 * ok / n:.0f}%)")
    print(f"called VUS:                {vus} ({100 * vus / n:.0f}%)")
    print(f"not assessed (non-coding): {na} ({100 * na / n:.0f}%)")
    print(f"WRONG DIRECTION:           {bad} ({100 * bad / n:.0f}%)")

b = df[df["clinvar_simple"] == "B/LB"]
print(f"\nBenign variants called benign by the BA1 frequency rule: "
      f"{b['codes'].str.contains('BA1').sum()} of {len(b)}")

print("\n===== Pathogenic variants by type (how our tool called each) =====")
p = df[df["clinvar_simple"] == "P/LP"]
print(pd.crosstab(p["type"], p["pred"]).to_string())
print("\n===== Pathogenic variants by gene =====")
print(pd.crosstab(p["gene"], p["pred"]).to_string())
print("\nSaved:", RES_OUT)
