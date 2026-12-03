# NQO2 in human blood after traumatic brain injury

Data and analysis code for the figure reporting NQO2 (quinone reductase 2, UniProt P16083) in human
blood after traumatic brain injury and repetitive head impact, across seven public datasets.

Everything here exists to let a reader recompute the published numbers from the original deposits.
The code that draws the figure and typesets the document is deliberately **not** included.

## Reproduce

```bash
pip install -r requirements.txt
bash src/download.sh ./raw            # ~150 MB from GEO, figshare and Zenodo
python3 src/preprocess.py --raw ./raw # deposits  -> data/nqo2_*.tsv
python3 src/analyse.py                # data/     -> results/figure_values.tsv
python3 src/verify.py                 # checks all 36 published values; exits non-zero on mismatch
```

`src/verify.py` compares the recomputed values against `results/published_values.tsv`, which holds the
fold change and 95% interval of every point plotted in the figure. All 36 match to four significant
figures.

If you do not want to download anything, `data/` already contains the extracted per-sample values, so
`analyse.py` and `verify.py` run on their own.

## Layout

| Path | What it is |
|---|---|
| `data/nqo2_*.tsv` | per-sample NQO2 values and group labels, one file per dataset (~48 KB total) |
| `data/README.md` | source file for every table, SHA-256 checksums, licences, column meanings |
| `src/download.sh` | fetches the deposits from the public archives |
| `src/preprocess.py` | deposits → `data/*.tsv`; one function per dataset |
| `src/analyse.py` | `data/*.tsv` → `results/figure_values.tsv` |
| `src/verify.py` | checks the recomputation against the published values |
| `results/figure_values.tsv` | every contrast: fold, 95% CI, P, n, test |
| `results/published_values.tsv` | the values as published, for the regression check |

## Datasets

| Dataset | Matrix | Design | n | Accession |
|---|---|---|---|---|
| SWAT | plasma, SomaScan | major trauma at 0, 4, 24 h; donor plasma | 134 patients, 20 donors | Zenodo [10.5281/zenodo.14757173](https://doi.org/10.5281/zenodo.14757173) |
| GSE69063 | whole blood, microarray | adult head trauma, T0–T2, own healthy controls | 9–11 v 12 | [GSE69063](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69063) |
| Hussain 2025 | whole blood, RNA-seq | children, severe TBI at days 0, 2, 9 | 17, 17, 9 v 10 | figshare [28303880](https://doi.org/10.6084/m9.figshare.28303880) |
| GSE223245 | blood, microarray | TBI < 24 h, three severity strata | 12 v 4 | [GSE223245](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223245) |
| GSE193952 | whole blood, RNA-seq | career breachers v unexposed | 15 v 14 | [GSE193952](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193952) |
| GSE319802 | PBMC, RNA-seq | retired contact-sport athletes v controls | 57 v 8 | [GSE319802](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319802) |
| GSE171718 | whole blood, RNA-seq | fracture with TBI v fracture alone | 3 v 3 | [GSE171718](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171718) |

Please cite the original studies for any use of these data:

1. Moheimani H, et al. *Cell Rep Med.* 2025;6:102022. PMID 40107243 — SWAT
2. McGrath FM, et al. *Clin Exp Allergy.* 2021;51:1310–1321. PMID 34228845 — GSE69063
3. Hussain E, et al. *Crit Care.* 2025;30:23. PMID 41361486 — pediatric severe TBI
4. Zheng P, et al. *Front Immunol.* 2022;13:1095657. PMID 36846021 — GSE223245
5. Vorn R, et al. *Biomedicines.* 2022;10:690. PMID 35327492 — GSE193952
6. Guo G, et al. *Front Surg.* 2021;8:663377. PMID 34150839 — GSE171718

GSE319802 has no associated publication; cite the accession.

## Analysis conventions

- All tests are on the log2 scale; fold change = 2 raised to the difference in log2 group means.
- 95% intervals are on the log2 scale, back-transformed: t-based for Welch and paired tests,
  normal-based for the HC3 models (statsmodels' default for a robust covariance), which is how
  the published panel f intervals were computed.
- Independent groups: Welch's t-test. Paired samples: paired t-test on log2 differences.
- SWAT patients versus donors: Mann–Whitney U, the declared test for that comparison; the interval
  beside it is the t-based one.
- Cell composition: ordinary least squares on log2 NQO2 with the case indicator and either the mean
  z-score of five neutrophil marker genes (CSF3R, FCGR3B, CXCR2, CXCR1, FFAR2) or the deposit's own
  deconvolved neutrophil fraction, with HC3 standard errors. The two adjustments disagree in the
  pediatric series; both are reported.
- Count datasets: log2(CPM + 1), with library totals over annotated genes only.
- P values are nominal and uncorrected for multiple comparisons.

The figure shows only contrasts in which NQO2 moved upward, so it is a selected set, not a
meta-analysis, and no pooled estimate is computed. `results/figure_values.tsv` additionally contains
the contrasts that did not rise (the mild and moderate severity strata), so the selection is visible.

## Licence

Code in `src/`: MIT (see `LICENSE`). The tables in `data/` are single-gene extracts of public,
openly licensed deposits (CC BY 4.0, or freely available in NCBI GEO); see `data/README.md` for the
source file and licence of each, and cite the original studies listed above.
