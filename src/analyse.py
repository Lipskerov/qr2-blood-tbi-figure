#!/usr/bin/env python3
"""Every value reported for the figure, computed from data/nqo2_*.tsv.

    python3 src/analyse.py            # writes results/figure_values.tsv and prints it

Conventions used throughout, matching the published analysis:
  * all tests are on the log2 scale; fold = 2 ** (difference in log2 means)
  * 95% confidence intervals are t-based on the log2 scale, back-transformed
  * independent groups: Welch's t-test (unequal variance)
  * SWAT patients vs donors: Mann-Whitney U, which is the declared test for that comparison;
    the interval beside it remains the t-based one
  * the neutrophil adjustment is ordinary least squares on log2 NQO2 with the case indicator and
    the marker score (or the deposited cell fraction), using HC3 standard errors
"""
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

REPO = Path(__file__).resolve().parents[1]
DATA, RES = REPO / "data", REPO / "results"
MARKERS = ["CSF3R", "FCGR3B", "CXCR2", "CXCR1", "FFAR2"]
rows = []


def add(dataset, contrast, fold, lo, hi, p, n_case, n_control, test, note=""):
    rows.append(dict(dataset=dataset, contrast=contrast, n_case=n_case, n_control=n_control,
                     fold=fold, ci_lo=lo, ci_hi=hi, p=p, test=test, note=note))


def welch(case, ctrl):
    """fold, 95% CI, Welch P - all on log2 values."""
    case, ctrl = np.asarray(case, float), np.asarray(ctrl, float)
    d = case.mean() - ctrl.mean()
    se = np.sqrt(case.var(ddof=1) / len(case) + ctrl.var(ddof=1) / len(ctrl))
    df = se ** 4 / ((case.var(ddof=1) / len(case)) ** 2 / (len(case) - 1)
                    + (ctrl.var(ddof=1) / len(ctrl)) ** 2 / (len(ctrl) - 1))
    t = stats.t.ppf(.975, df)
    return 2 ** d, 2 ** (d - t * se), 2 ** (d + t * se), stats.ttest_ind(case, ctrl, equal_var=False).pvalue


def paired(a, b):
    """fold, 95% CI, paired-t P, and how many rose - on log2 values."""
    d = np.asarray(a, float) - np.asarray(b, float)
    ci = stats.t.interval(.95, len(d) - 1, d.mean(), stats.sem(d))
    return 2 ** d.mean(), 2 ** ci[0], 2 ** ci[1], stats.ttest_rel(a, b).pvalue, int((d > 0).sum())


def unadjusted_hc3(y, case):
    """fold, 95% CI, P for the case term in OLS(y ~ case) with HC3 errors.

    Same point estimate as Welch, a slightly different interval. Panel f of the figure plots the
    unadjusted rows this way so that they sit on the same model family as the adjusted ones.
    """
    X = sm.add_constant(np.asarray(case, float))
    fit = sm.OLS(np.asarray(y, float), X).fit(cov_type="HC3")
    b, se = fit.params[1], fit.bse[1]
    t = stats.norm.ppf(.975)
    return 2 ** b, 2 ** (b - t * se), 2 ** (b + t * se), fit.pvalues[1]


def adjusted(y, case, covariate):
    """fold, 95% CI, P for the case term in OLS(y ~ case + covariate) with HC3 errors."""
    X = sm.add_constant(np.column_stack([np.asarray(case, float), np.asarray(covariate, float)]))
    fit = sm.OLS(np.asarray(y, float), X).fit(cov_type="HC3")
    b, se = fit.params[1], fit.bse[1]
    t = stats.norm.ppf(.975)
    return 2 ** b, 2 ** (b - t * se), 2 ** (b + t * se), fit.pvalues[1]


def marker_score(df, already_log2):
    """Mean z-score of the five neutrophil marker genes, computed on the log2 scale."""
    M = df[MARKERS].astype(float)
    L = M if already_log2 else np.log2(M + 1)
    assert L.notna().all().all(), "a neutrophil marker is missing for some samples"
    return ((L - L.mean()) / L.std(ddof=1)).mean(axis=1).values


# ------------------------------------------------------------------ 1. SWAT plasma
sw = pd.read_csv(DATA / "nqo2_swat_plasma.tsv", sep="\t")
don = np.log2(sw.loc[sw.group == "donor", "nqo2_rfu"].values)
_p = sw[sw.group == "patient"]
assert not _p.duplicated(["sample_id", "timepoint_h"]).any(), \
    "duplicate patient x timepoint rows would be averaged on the linear scale"
pat = _p.pivot_table(index="sample_id", columns="timepoint_h", values="nqo2_rfu")
assert set(pat.columns) == {0, 4, 24}, f"unexpected SWAT timepoints: {list(pat.columns)}"
_before = len(pat)
pat = pat.dropna()
assert len(pat) == _before, f"{_before - len(pat)} patients dropped for an incomplete time course"
L = {t: np.log2(pat[t].values) for t in (0, 4, 24)}
for t in (4, 24):
    f, lo, hi, p, rose = paired(L[t], L[0])
    add("SWAT plasma (Zenodo 14757173)", f"{t} h v own 0 h, paired", f, lo, hi, p,
        len(pat), len(pat), "paired t", f"{rose} of {len(pat)} rose")
for t in (0, 4, 24):
    f, lo, hi, _ = welch(L[t], don)
    p = stats.mannwhitneyu(L[t], don, alternative="two-sided").pvalue
    add("SWAT plasma (Zenodo 14757173)", f"{t} h v donors", f, lo, hi, p,
        len(pat), len(don), "Mann-Whitney U", "interval is t-based")

# ------------------------------------------------------------------ 2. GSE69063 adult head trauma
g = pd.read_csv(DATA / "nqo2_gse69063.tsv", sep="\t")
# the marker score is z-scored across the whole series (all three arms), then the trauma arm is taken
g["score"] = marker_score(g, already_log2=True)
g = g[g.characteristics.str.contains("Trauma study", na=False)].copy()
g["tp"] = g.characteristics.str.extract(r"time point: (T\d+)\b")[0]
assert g.tp.notna().all(), "a GSE69063 sample has no parsable time point"
assert set(g.tp) == {"T0", "T1", "T2"}, f"unexpected time points: {sorted(set(g.tp))}"
g["case"] = (~g.characteristics.str.contains("Healthy control", case=False, na=False)).astype(int)
hc = g[g.case == 0]
for tp in ("T0", "T1", "T2"):
    cs = g[(g.case == 1) & (g.tp == tp)]
    add("GSE69063 adult head trauma", f"{tp} v healthy", *welch(cs.nqo2_log2_intensity, hc.nqo2_log2_intensity),
        len(cs), len(hc), "Welch t")
    sub = pd.concat([cs, hc])
    add("GSE69063 adult head trauma", f"{tp} v healthy, unadjusted (HC3)",
        *unadjusted_hc3(sub.nqo2_log2_intensity, sub.case), len(cs), len(hc), "OLS, HC3")
    add("GSE69063 adult head trauma", f"{tp} v healthy, neutrophil-score adjusted",
        *adjusted(sub.nqo2_log2_intensity, sub.case, sub.score), len(cs), len(hc), "OLS, HC3")

# ------------------------------------------------------------------ 3. pediatric severe TBI
pz = pd.read_csv(DATA / "nqo2_peds_tbi.tsv", sep="\t")
pz["y"] = np.log2(pz.nqo2_tpm + 1)
pz["score"] = marker_score(pz, already_log2=False)
ctrl = pz[pz.group == "Control"]  # score already assigned above
for tp, lab in (("1st", "day 0"), ("2nd", "day 2"), ("3rd", "day 9")):
    cs = pz[(pz.group == "Study") & (pz.timepoint == tp)]
    add("Hussain 2025 pediatric severe TBI", f"{lab} v control", *welch(cs.y, ctrl.y),
        len(cs), len(ctrl), "Welch t")
    sub = pd.concat([cs, ctrl]); case = (sub.group == "Study").astype(int)
    add("Hussain 2025 pediatric severe TBI", f"{lab} v control, unadjusted (HC3)",
        *unadjusted_hc3(sub.y, case), len(cs), len(ctrl), "OLS, HC3")
    add("Hussain 2025 pediatric severe TBI", f"{lab} v control, neutrophil-score adjusted",
        *adjusted(sub.y, case, sub.score), len(cs), len(ctrl), "OLS, HC3")
    add("Hussain 2025 pediatric severe TBI", f"{lab} v control, deconvolved-fraction adjusted",
        *adjusted(sub.y, case, sub.neutrophil_fraction), len(cs), len(ctrl), "OLS, HC3")

# ------------------------------------------------------------------ 4. GSE223245 severity
gs = pd.read_csv(DATA / "nqo2_gse223245.tsv", sep="\t")
probes = [c for c in gs.columns if c.startswith("nqo2_")]
gs["sev"] = gs.title.str.extract(r"_(Mild|Moderate|Severe|Control)\b", flags=0)[0]
assert gs.sev.notna().all(), f"unparsed GSE223245 titles: {gs.loc[gs.sev.isna(), 'title'].tolist()}"
assert (gs[probes].min().min() > 0) and (gs[probes].max().max() < 25), \
    "GSE223245 probe values are not on a log2 scale"
co = gs[gs.sev == "Control"]
for i, pr in enumerate(probes, 1):
    tbi = gs[gs.sev.isin(["Mild", "Moderate", "Severe"])]   # never "!= Control", which keeps NaN
    add("GSE223245 TBI < 24 h", f"all severities v healthy, probe {i}",
        *welch(tbi[pr], co[pr]), len(tbi), len(co), "Welch t", pr)
    for sev in ("Mild", "Moderate", "Severe"):
        s = gs[gs.sev == sev]
        add("GSE223245 TBI < 24 h", f"{sev} v healthy, probe {i}",
            *welch(s[pr], co[pr]), len(s), len(co), "Welch t", pr)

# ------------------------------------------------------------------ 5-7. the three count datasets
br = pd.read_csv(DATA / "nqo2_gse193952.tsv", sep="\t")
bc = br[br.characteristics.str.contains("states: Blast", na=False)]
bk = br[br.characteristics.str.contains("states: Control", na=False)]
assert len(br) >= 6, "GSE193952: too few samples"
add("GSE193952 career breachers", "breachers v unexposed", *welch(bc.nqo2_log2_cpm, bk.nqo2_log2_cpm),
    len(bc), len(bk), "Welch t")

at = pd.read_csv(DATA / "nqo2_gse319802.tsv", sep="\t")
ac = at[at.title.str.startswith("Retired", na=False)]
ak = at[at.title.str.startswith("Control", na=False)]
add("GSE319802 retired athletes", "retired contact-sport athletes v controls",
    *welch(ac.nqo2_log2_cpm, ak.nqo2_log2_cpm), len(ac), len(ak), "Welch t")

fr = pd.read_csv(DATA / "nqo2_gse171718.tsv", sep="\t")
fc = fr[fr.characteristics.str.contains("concomitated", na=False)]
fk = fr[fr.characteristics.str.contains("fracture only", na=False)]
assert len(fr) >= 6, "GSE171718: too few samples"
add("GSE171718 fracture with TBI", "fracture + TBI v fracture alone",
    *welch(fc.nqo2_log2_cpm, fk.nqo2_log2_cpm), len(fc), len(fk), "Welch t")

# ------------------------------------------------------------------ output
RES.mkdir(exist_ok=True)
t = pd.DataFrame(rows)
t.to_csv(RES / "figure_values.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 200, "display.max_rows", 100, "display.max_colwidth", 46)
print(t.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
print(f"\nwrote {(RES / 'figure_values.tsv').relative_to(REPO)}  ({len(t)} rows)")
