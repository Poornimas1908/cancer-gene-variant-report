import math

import pandas as pd

IN = "results/variants_annotated.tsv"
OUT = "results/acmg_lite.tsv"

PANEL = {"BRCA1", "TP53", "NF1", "RAD51C", "RAD51D", "BRIP1", "ERBB2"}
LOF_GENES = PANEL - {"ERBB2"}
LOF_TERMS = {"stop_gained", "frameshift_variant", "splice_acceptor_variant",
             "splice_donor_variant", "start_lost"}
AM_PATH, AM_BENIGN = "likely_pathogenic", "likely_benign"


def classify_points(p):
    if p >= 10:
        return "Pathogenic"
    if p >= 6:
        return "Likely pathogenic"
    if p >= 0:
        return "Uncertain significance"
    if p >= -6:
        return "Likely benign"
    return "Benign"


def acmg_lite(r):
    """Return (codes, points, class) for one variant row."""
    if r["impact"] == "MODIFIER" or not r["impact"]:
        return "", 0, "Not assessed (non-coding)"
    codes, pts = [], 0
    terms = set(str(r["consequence"]).split(","))

    af = r["gnomad_max_af"]
    if math.isnan(af):
        af = max([x for x in (r["gnomade_af"], r["gnomadg_af"]) if not math.isnan(x)],
                 default=float("nan"))

    if not math.isnan(af) and af > 0.05:
        return "BA1", 0, "Benign"
    if not math.isnan(af) and af > 0.01:
        codes.append("BS1")
        pts -= 4
    if math.isnan(af) or af < 0.0001:
        codes.append("PM2_Supporting")
        pts += 1

    if r["gene"] in LOF_GENES and terms & LOF_TERMS:
        codes.append("PVS1")
        pts += 8

    if "missense_variant" in terms:
        rv, am = r["revel"], str(r["am_class"])
        if not math.isnan(rv):
            if rv >= 0.644:
                codes.append("PP3")
                pts += 1
            elif rv <= 0.290:
                codes.append("BP4")
                pts -= 1
        elif am == AM_PATH:
            codes.append("PP3")
            pts += 1
        elif am == AM_BENIGN:
            codes.append("BP4")
            pts -= 1

    if terms == {"synonymous_variant"}:
        codes.append("BP7")
        pts -= 1

    return ",".join(codes), pts, classify_points(pts)


def simplify_clinvar(s):
    s = str(s)
    if "Conflicting" in s:
        return "Conflicting"
    if s.startswith(("Pathogenic", "Likely_pathogenic")):
        return "P/LP"
    if s.startswith(("Benign", "Likely_benign")):
        return "B/LB"
    if "Uncertain" in s:
        return "VUS"
    return "none/other"


def load_and_classify(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for c in ["am_score", "revel", "gnomade_af", "gnomadg_af", "gnomad_max_af"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    res = df.apply(acmg_lite, axis=1, result_type="expand")
    df["codes"], df["points"], df["acmg_class"] = res[0], res[1], res[2]
    df["in_panel"] = df["gene"].isin(PANEL)
    df["clinvar_simple"] = df["clnsig"].apply(simplify_clinvar)
    return df


if __name__ == "__main__":
    df = load_and_classify(IN)
    df.to_csv(OUT, sep="\t", index=False)
    print("--- Classes (all variants) ---")
    print(df["acmg_class"].value_counts().to_string())
    cols = ["pos", "ref", "alt", "gene", "consequence", "gnomad_max_af",
            "codes", "acmg_class", "clinvar_simple"]
    print("\nVariants in the seven panel genes:", int(df["in_panel"].sum()))
    print(df[df["in_panel"]][cols].to_string(index=False))
    print("\nSaved:", OUT)
