import datetime
import gzip
from xml.sax.saxutils import escape

import pandas as pd
import requests
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

import acmg_lite as rules

VAL = "results/validation_results.tsv"
OUT = "results/HG003_chr17_cancer_gene_report.pdf"


def clinvar_date():
    try:
        with gzip.open("data/clinvar/clinvar_chr17.vcf.gz", "rt") as fh:
            for line in fh:
                if line.startswith("##fileDate="):
                    return line.strip().split("=", 1)[1]
                if not line.startswith("#"):
                    break
    except OSError:
        pass
    return "unknown"


def ensembl_release():
    try:
        r = requests.get("https://rest.ensembl.org/info/data",
                         headers={"Content-Type": "application/json"}, timeout=30)
        return str(r.json()["releases"][0])
    except Exception:
        return "unknown"


def short(x):
    x = str(x)
    return x.split(":", 1)[1] if ":" in x else x


def af_text(x):
    return "absent" if pd.isna(x) else f"{x:.3g}"


ss = getSampleStyleSheet()
H1 = ParagraphStyle("H1", parent=ss["Title"], fontSize=17, spaceAfter=4)
H2 = ParagraphStyle("H2", parent=ss["Heading2"], fontSize=11.5, spaceBefore=9, spaceAfter=3)
BODY = ParagraphStyle("B", parent=ss["BodyText"], fontSize=9, leading=12)
SMALL = ParagraphStyle("S", parent=BODY, fontSize=7.5, leading=9.5)
CELL = ParagraphStyle("C", parent=BODY, fontSize=7.5, leading=9)


def P(text, style=BODY):
    return Paragraph(text, style)


def pc(text):
    return Paragraph(escape(str(text)), CELL)


df = rules.load_and_classify(rules.IN)
assessed = df[df["acmg_class"] != "Not assessed (non-coding)"]
panel = df[df["in_panel"]].copy()
panel["pos_n"] = pd.to_numeric(panel["pos"])
panel = panel.sort_values(["gene", "pos_n"])
n_plp = int(panel["acmg_class"].isin(["Pathogenic", "Likely pathogenic"]).sum())
n_vus = int((panel["acmg_class"] == "Uncertain significance").sum())

story = [P("Hereditary Cancer Gene Review: chromosome 17", H1),
         P("Sample: HG003 (GIAB reference sample), exome data restricted to chr17. "
           "Genes: BRCA1, TP53, NF1, RAD51C, RAD51D, BRIP1, ERBB2.", BODY),
         Spacer(1, 6)]

warn = Table([[P("<b>Educational and research demonstration only.</b> Not a clinical test and not for "
                 "medical decisions. The sample is a public reference individual, not a patient. "
                 "Classification uses a simplified ACMG/AMP-style points system (see Methods).", SMALL)]],
             colWidths=[17.4 * cm])
warn.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#fff3cd")),
                          ("BOX", (0, 0), (-1, -1), 0.6, colors.HexColor("#c9a227")),
                          ("LEFTPADDING", (0, 0), (-1, -1), 6), ("TOPPADDING", (0, 0), (-1, -1), 4),
                          ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]))
story.append(warn)

story.append(P("Result", H2))
if n_plp == 0:
    story.append(P(f"<b>No pathogenic or likely pathogenic variants were identified</b> among the "
                   f"{len(panel)} variants found in the seven panel genes "
                   f"({n_vus} classified as uncertain significance).", BODY))
else:
    story.append(P(f"<b>{n_plp} pathogenic or likely pathogenic variant(s)</b> were identified among "
                   f"{len(panel)} variants in the seven panel genes.", BODY))
story.append(P(f"Overall, {len(df)} variants on chr17 were annotated. {len(assessed)} could be assessed by "
               f"the rules; {len(df) - len(assessed)} were non-coding and are reported as not assessed.", BODY))

counts = df["acmg_class"].value_counts()
rows = [["Class (ACMG-lite)", "Variants"]] + [[k, str(v)] for k, v in counts.items()]
t = Table(rows, colWidths=[7 * cm, 3 * cm])
t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dde6f0")),
                       ("FONTSIZE", (0, 0), (-1, -1), 8), ("GRID", (0, 0), (-1, -1), 0.3, colors.grey),
                       ("ALIGN", (1, 0), (1, -1), "RIGHT")]))
story += [Spacer(1, 4), t]

story.append(P("Variants in the panel genes", H2))
rows = [["Gene", "Variant (chr17)", "Effect", "Protein", "Max AF", "ACMG-lite", "ClinVar"]]
for _, r in panel.iterrows():
    change = f"{r['pos']} {r['ref'][:6]}>{r['alt'][:6]}"
    rows.append([pc(r["gene"]), pc(change), pc(str(r["consequence"]).replace("_variant", "")),
                 pc(short(r["hgvsp"]) or "-"), pc(af_text(r["gnomad_max_af"])),
                 pc(r["acmg_class"]), pc(r["clinvar_simple"])])
pt = Table(rows, colWidths=[1.6 * cm, 3.6 * cm, 2.6 * cm, 3.0 * cm, 1.6 * cm, 2.8 * cm, 2.2 * cm],
           repeatRows=1)
pt.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dde6f0")),
                        ("FONTSIZE", (0, 0), (-1, 0), 8), ("GRID", (0, 0), (-1, -1), 0.3, colors.grey),
                        ("VALIGN", (0, 0), (-1, -1), "TOP")]))
story.append(pt)
story.append(P("Max AF = highest gnomAD population allele frequency. ClinVar is shown for comparison only "
               "and is not used by the rules.", SMALL))

try:
    v = pd.read_csv(VAL, sep="\t", dtype=str, keep_default_na=False)
    p = v[v["clinvar_simple"] == "P/LP"]
    b = v[v["clinvar_simple"] == "B/LB"]
    lof = p[p["consequence"].apply(lambda c: bool(set(str(c).split(",")) & rules.LOF_TERMS))]
    wrong = int((p["pred"] == "B/LB").sum() + (b["pred"] == "P/LP").sum())
    story.append(P("Validation against ClinVar", H2))
    story.append(P(
        f"Tested on {len(v)} well-reviewed ClinVar variants in the same genes ({len(p)} pathogenic, "
        f"{len(b)} benign), with ClinVar excluded from the rules. Pathogenic variants called "
        f"pathogenic or likely pathogenic: {(p['pred'] == 'P/LP').sum()} of {len(p)} "
        f"(loss-of-function: {(lof['pred'] == 'P/LP').sum()} of {len(lof)}). Benign variants called "
        f"benign: {(b['pred'] == 'B/LB').sum()} of {len(b)}; most others stayed uncertain. "
        f"Variants called in the wrong direction: {wrong}. "
        f"Agreement is probably optimistic (see Limitations).", BODY))
except OSError:
    pass

story.append(P("Methods and data versions", H2))
story.append(P(
    f"Variants: GATK HaplotypeCaller calls, QUAL 30 or higher, normalized with bcftools. "
    f"Annotation: Ensembl VEP REST (release {ensembl_release()}), panel-gene transcript first, then "
    f"canonical; gnomAD allele frequencies; AlphaMissense and REVEL for missense variants. "
    f"ClinVar file date: {clinvar_date()}. Genome build GRCh38. "
    f"Rules (points): BA1 (AF above 5%, benign); BS1 (AF above 1%, -4); PM2 supporting (absent or "
    f"AF below 0.0001, +1); PVS1 (loss of function in BRCA1, TP53, NF1, RAD51C, RAD51D, BRIP1, +8); "
    f"PP3 and BP4 (REVEL at least 0.644 or at most 0.290, plus or minus 1); BP7 (synonymous, -1). "
    f"10 or more points is pathogenic, 6 to 9 likely pathogenic, 0 to 5 uncertain, -1 to -6 likely "
    f"benign, -7 or less benign. AlphaMissense: CC-BY 4.0 (DeepMind). REVEL: non-commercial use only. "
    f"Report generated {datetime.date.today().isoformat()}.", SMALL))

story.append(P("Limitations", H2))
story.append(P(
    "Simplified rules only: PVS1 does not check nonsense-mediated decay or last-exon position; no "
    "functional, segregation or case-level evidence. Non-coding and splice-region variants are not "
    "assessed. Only one transcript per variant is used. Copy-number changes and large rearrangements "
    "(important in BRCA1) are not detected. BRCA2 and PALB2 are on other chromosomes and are outside "
    "this panel. ClinVar validation is probably optimistic, because pathogenic labels often rely on the "
    "same evidence types and on predictors trained on similar data.", SMALL))

doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=1.8 * cm, rightMargin=1.8 * cm,
                        topMargin=1.5 * cm, bottomMargin=1.5 * cm,
                        title="HG003 chr17 hereditary cancer gene review")
doc.build(story)
print("Saved:", OUT)
