# Hereditary Cancer Gene Variant Interpretation (chr17)k

A Python tool that takes germline variants (VCF), annotates them, applies a simplified
ACMG/AMP-style points system, validates the rules against ClinVar, and writes a one-page PDF report.

**Genes:** BRCA1, TP53, NF1, RAD51C, RAD51D, BRIP1, ERBB2 (all on chromosome 17, GRCh38)
**Sample:** HG003 (GIAB reference individual), ex6T6TZX66XCX6X6ls from my earlier
[germline pipeline project](https://github.com/Poornimas1908/hg003-chr17-germline-pipeline)

> **Educational and research demonstration only. Not a clinical test.**

## Example output

See [`docs/example_report.pdf`](docs/example_report.pdf).

## Results

| Item | Result |
|---|---|
| Variants annotated | 1,748 (1,743 GATK calls, QUAL 30 or higher; 1,750 after normalization) |
| Variants with a ClinVar record | 561 |
| Variants in the seven panel genes | 19 |
| Pathogenic or likely pathogenic in HG003 | 0 (expected for a healthy reference individual) |

### Validation on 500 well-reviewed ClinVar variants (250 pathogenic, 250 benign)

ClinVar is **not** used by the rules, so the test is not circular in that respect.

| ClinVar label | Called correctly | Called uncertain | Not assessed | **Wrong direction** |
|---|---|---|---|---|
| Pathogenic or likely pathogenic (250) | 212 (85%) | 37 | 1 | **0** |
| Benign or likely benign (250) | 23 (9%) | 173 | 54 | **0** |

- All 212 loss-of-function variants were called pathogenic or likely pathogenic.
- None of the 23 pathogenic missense variants was recognised (all called uncertain).
- Most ClinVar benign variants are very rare, and rare variants stay "uncertain" under these rules.
- The tool never called a pathogenic variant benign or the reverse.

## How it works

1. **Prepare**: filter by QUAL, normalize with `bcftools norm`, attach ClinVar labels (`bcftools annotate`).
2. **Annotate** (`src/annotate_vep.py`): Ensembl VEP REST API for gene, consequence and HGVS names;
   gnomAD allele frequencies; AlphaMissense and REVEL scores for missense variants.
3. **Classify** (`src/acmg_lite.py`): a points system.

| Evidence | Rule | Points |
|---|---|---|
| Allele frequency above 5% | BA1 | Benign |
| Allele frequency above 1% | BS1 | -4 |
| Absent or below 0.01% in gnomAD | PM2 (supporting) | +1 |
| Loss of function in BRCA1, TP53, NF1, RAD51C, RAD51D, BRIP1 | PVS1 | +8 |
| Missense, REVEL 0.644 or higher | PP3 | +1 |
| Missense, REVEL 0.290 or lower | BP4 | -1 |
| Synonymous | BP7 | -1 |

10 or more points: Pathogenic. 6 to 9: Likely pathogenic. 0 to 5: Uncertain. -1 to -6: Likely benign. -7 or less: Benign.
Non-coding variants are reported as "not assessed". ERBB2 never gets PVS1, because it is an oncogene.

4. **Validate** (`src/build_testset.py`, `src/validate.py`).
5. **Report** (`src/make_report.py`).

## Run it

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python src/annotate_vep.py          # needs internet (Ensembl REST API)
python src/acmg_lite.py
python src/build_testset.py
python src/validate.py
python src/make_report.py
```

Input files are not stored in this repository. Download ClinVar (GRCh38 VCF) from NCBI, keep chromosome 17,
rename `17` to `chr17`, and subset to the seven genes (see `src/` and the notes above)
## Data and software versions

- ClinVar file date: **2026-12-21** (downloaded 2026-12-28), GRCh38
- Ensembl VEP REST release: **116**
- gnomAD exomes and genomes allele frequencies (via Ensembl)
- Python 3, pandas, requests, reportlab; bcftools and tabix

## Limitations

- Simplified rules: PVS1 does not check nonsense-mediated decay or last-exon position.
- No functional, segregation or case-level evidence.
- Non-coding and splice-region variants are not assessed; SpliceAI is not used.
- One transcript per variant. Copy-number changes and large rearrangements are not detected.
- BRCA2 and PALB2 are on other chromosomes and are not included.
- The ClinVar validation is probably optimistic: pathogenic labels often rely on similar evidence
  and on predictors trained on similar data.
- Online annotation depends on the Ensembl release at the time of the run.

## Future work

- Add SpliceAI so benign calls for synonymous and intronic variants can be made safely.
- Gene-specific frequency thresholds from ClinGen expert specifications.
- Evaluate on a fresh held-out test set.
- Extend to the whole genome and add BRCA2 and PALB2.

## Attribution

- ClinVar (NCBI), gnomAD, Ensembl VEP
- AlphaMissense (DeepMind), licensed CC-BY 4.0
- REVEL, for non-commercial use only
