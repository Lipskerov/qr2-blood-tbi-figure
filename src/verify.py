#!/usr/bin/env python3
"""Check that src/analyse.py reproduces every value shown in the published figure.

    python3 src/verify.py        # exit 0 if all 36 values match, 1 otherwise

results/published_values.tsv holds the fold change and 95% interval of every point plotted in
panels e, f and g, as published. This script maps each of them onto a row of
results/figure_values.tsv and compares to 4 significant figures.
"""
import sys
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"

# published contrast label -> (dataset, contrast) in results/figure_values.tsv
MAP = {
    "SWAT, 24 h v own 0 h, paired": ("SWAT plasma (Zenodo 14757173)", "24 h v own 0 h, paired"),
    "SWAT, 4 h v own 0 h, paired": ("SWAT plasma (Zenodo 14757173)", "4 h v own 0 h, paired"),
    "SWAT, 0 h v donors": ("SWAT plasma (Zenodo 14757173)", "0 h v donors"),
    "SWAT, 4 h v donors": ("SWAT plasma (Zenodo 14757173)", "4 h v donors"),
    "SWAT, 24 h v donors": ("SWAT plasma (Zenodo 14757173)", "24 h v donors"),
    "Adult head trauma T0 (GSE69063)": ("GSE69063 adult head trauma", "T0 v healthy"),
    "Adult head trauma T1 (GSE69063)": ("GSE69063 adult head trauma", "T1 v healthy"),
    "Adult head trauma T2 (GSE69063)": ("GSE69063 adult head trauma", "T2 v healthy"),
    "Children, severe TBI day 0": ("Hussain 2025 pediatric severe TBI", "day 0 v control"),
    "Children, severe TBI day 2": ("Hussain 2025 pediatric severe TBI", "day 2 v control"),
    "Children, severe TBI day 9": ("Hussain 2025 pediatric severe TBI", "day 9 v control"),
    "TBI < 24 h, probe 1 (GSE223245)": ("GSE223245 TBI < 24 h", "all severities v healthy, probe 1"),
    "TBI < 24 h, probe 2 (GSE223245)": ("GSE223245 TBI < 24 h", "all severities v healthy, probe 2"),
    "Severe TBI, probe 1 (GSE223245)": ("GSE223245 TBI < 24 h", "Severe v healthy, probe 1"),
    "Severe TBI, probe 2 (GSE223245)": ("GSE223245 TBI < 24 h", "Severe v healthy, probe 2"),
    "Fracture + TBI v fracture (GSE171718)": ("GSE171718 fracture with TBI",
                                              "fracture + TBI v fracture alone"),
    "Career breachers (GSE193952)": ("GSE193952 career breachers", "breachers v unexposed"),
    "Retired contact athletes (GSE319802)": ("GSE319802 retired athletes",
                                             "retired contact-sport athletes v controls"),
    "Mild TBI < 24 h, probe 1": ("GSE223245 TBI < 24 h", "Mild v healthy, probe 1"),
    "Moderate TBI < 24 h, probe 1": ("GSE223245 TBI < 24 h", "Moderate v healthy, probe 1"),
    "Severe TBI < 24 h, probe 1": ("GSE223245 TBI < 24 h", "Severe v healthy, probe 1"),
    "Mild TBI < 24 h, probe 2": ("GSE223245 TBI < 24 h", "Mild v healthy, probe 2"),
    "Moderate TBI < 24 h, probe 2": ("GSE223245 TBI < 24 h", "Moderate v healthy, probe 2"),
    "Severe TBI < 24 h, probe 2": ("GSE223245 TBI < 24 h", "Severe v healthy, probe 2"),
    "Adult T0, unadjusted": ("GSE69063 adult head trauma", "T0 v healthy, unadjusted (HC3)"),
    "Adult T1, unadjusted": ("GSE69063 adult head trauma", "T1 v healthy, unadjusted (HC3)"),
    "Adult T2, unadjusted": ("GSE69063 adult head trauma", "T2 v healthy, unadjusted (HC3)"),
    "Adult T0, neutrophil-score adjusted": ("GSE69063 adult head trauma",
                                            "T0 v healthy, neutrophil-score adjusted"),
    "Adult T1, neutrophil-score adjusted": ("GSE69063 adult head trauma",
                                            "T1 v healthy, neutrophil-score adjusted"),
    "Adult T2, neutrophil-score adjusted": ("GSE69063 adult head trauma",
                                            "T2 v healthy, neutrophil-score adjusted"),
    "Child d0, unadjusted": ("Hussain 2025 pediatric severe TBI", "day 0 v control, unadjusted (HC3)"),
    "Child d2, unadjusted": ("Hussain 2025 pediatric severe TBI", "day 2 v control, unadjusted (HC3)"),
    "Child d9, unadjusted": ("Hussain 2025 pediatric severe TBI", "day 9 v control, unadjusted (HC3)"),
    "Child d0, neutrophil-score adjusted": ("Hussain 2025 pediatric severe TBI",
                                            "day 0 v control, neutrophil-score adjusted"),
    "Child d2, neutrophil-score adjusted": ("Hussain 2025 pediatric severe TBI",
                                            "day 2 v control, neutrophil-score adjusted"),
    "Child d9, neutrophil-score adjusted": ("Hussain 2025 pediatric severe TBI",
                                            "day 9 v control, neutrophil-score adjusted"),
}

pub = pd.read_csv(RES / "published_values.tsv", sep="\t")
got = pd.read_csv(RES / "figure_values.tsv", sep="\t")
bad = []
for _, r in pub.iterrows():
    key = r.contrast_as_published
    if key not in MAP:
        bad.append((key, "no mapping")); continue
    ds, con = MAP[key]
    m = got[(got.dataset == ds) & (got.contrast == con)]
    if len(m) != 1:
        bad.append((key, f"{len(m)} matching rows for {ds} / {con}")); continue
    m = m.iloc[0]
    for field in ("fold", "ci_lo", "ci_hi"):
        a, b = float(m[field]), float(r[field])
        if abs(a - b) > 5e-4 * max(abs(b), 1e-9) + 5e-4:
            bad.append((f"{key} [{field}]", f"recomputed {a:.6g} vs published {b:.6g}"))

print(f"compared {len(pub)} published values against results/figure_values.tsv")
for k, why in bad:
    print(f"  MISMATCH  {k}: {why}")
print(f"\n{'ALL MATCH' if not bad else f'{len(bad)} MISMATCHES'}")
sys.exit(1 if bad else 0)
