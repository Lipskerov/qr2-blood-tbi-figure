#!/usr/bin/env python3
"""Extract per-sample NQO2 values from the seven public deposits into tidy tables.

One function per dataset. Each reads the deposit exactly as the archive serves it, pulls the NQO2
feature, attaches the group labels from the series matrix (or the deposit's own sample sheet), and
writes data/nqo2_<dataset>.tsv. Nothing else from the deposits is retained.

    python3 src/preprocess.py --raw /path/to/deposits      # writes data/*.tsv

Set --raw to the directory holding the downloaded deposits (see src/download.sh for the layout).
"""
import argparse, csv, gzip, io, re, sys, tarfile
from pathlib import Path
import numpy as np
import pandas as pd

NQO2_SYMBOL = "NQO2"
NEUTROPHIL_MARKERS = ["CSF3R", "FCGR3B", "CXCR2", "CXCR1", "FFAR2"]
NQO2_ENSEMBL = "ENSG00000124588"
REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data"


# ----------------------------------------------------------------- helpers
def series_matrix_meta(path):
    """GSM id -> dict of the !Sample_* lines, from a GEO series matrix."""
    op = gzip.open if str(path).endswith(".gz") else open
    rows = {}
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key, vals = parts[0], parts[1:]
            rows.setdefault(key, []).append(vals)
    gsms = rows["!Sample_geo_accession"][0]
    meta = {g: {} for g in gsms}
    for key, blocks in rows.items():
        for bi, vals in enumerate(blocks):
            for g, v in zip(gsms, vals):
                meta[g][f"{key}#{bi}"] = v
    return meta


def series_matrix_table(path):
    """The expression block of a GEO series matrix, as a DataFrame indexed by probe."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        text = fh.read()
    body = text.split("!series_matrix_table_begin\n", 1)[1].split("!series_matrix_table_end", 1)[0]
    df = pd.read_csv(io.StringIO(body), sep="\t", index_col=0)
    df.index = [str(i).strip('"') for i in df.index]
    df.columns = [str(c).strip('"') for c in df.columns]
    return df.apply(pd.to_numeric, errors="coerce")


def drop_special(counts):
    """Remove htseq/STAR summary rows (__no_feature, N_ambiguous, ...).

    These are not genes. At GSE193952 they are 26% of the raw column total, so leaving them in
    deflates every CPM and changes the fold change.
    """
    bad = [i for i in counts.index if str(i).startswith(("__", "N_"))]
    return counts.drop(index=bad), bad


def cpm_log2(counts):
    """log2 counts per million + 1, with library totals over annotated genes only."""
    counts, dropped = drop_special(counts)
    if dropped:
        print(f"    dropped {len(dropped)} non-gene summary rows: {', '.join(dropped[:5])}")
    lib = counts.sum(axis=0)
    return np.log2(counts / lib * 1e6 + 1)


def write(df, name, value_col, unit, note=""):
    OUT.mkdir(exist_ok=True)
    p = OUT / f"nqo2_{name}.tsv"
    df.to_csv(p, sep="\t", index=False)
    print(f"  wrote {p.relative_to(REPO)}  {len(df)} rows  [{value_col}: {unit}] {note}")
    return p


# ----------------------------------------------------------------- 1. SWAT plasma (Zenodo)
def swat(raw):
    """SomaScan plasma. The deposit's CSV carries one column per analyte, named in words."""
    f = raw / "Zenodo14757173_SWAT" / "SWAT_proteomics_study.csv"
    rows = list(csv.reader(open(f, newline="", encoding="utf-8-sig")))
    head, body = rows[0], rows[1:]
    col = head.index("ribosyldihydronicotinamide dehydrogenase [quinone]")
    out = []
    for x in body:
        out.append(dict(sample_id=x[0], group=("donor" if x[1] == "Donor" else "patient"),
                        timepoint_h=("" if x[1] == "Donor" else x[2]), nqo2_rfu=float(x[col])))
    df = pd.DataFrame(out)
    assert len(df) == 422 and (df.group == "donor").sum() == 20, len(df)
    return write(df, "swat_plasma", "nqo2_rfu", "linear SomaScan RFU",
                 "- take log2 before analysis")


# ----------------------------------------------------------------- 2. GSE69063 (adult head trauma)
def gse69063(raw):
    """Affymetrix whole blood. The annotated matrix gives probe 4835_at = NQO2 directly."""
    d = raw / "GSE69063"
    with gzip.open(d / "GSE69063_Normalized_data_with_annotation.txt.gz", "rt", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        nqo2, marks = None, {}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            sym = p[1].strip()
            if sym == NQO2_SYMBOL:
                assert nqo2 is None, "more than one NQO2 probe"
                nqo2 = p
            elif sym in NEUTROPHIL_MARKERS:
                marks.setdefault(sym, []).append([float(v) for v in p[2:]])
    assert nqo2 is not None and nqo2[0] == "4835_at", nqo2[:2] if nqo2 else None
    cel_vals = dict(zip(header[2:], [float(v) for v in nqo2[2:]]))
    mark_vals = {g: dict(zip(header[2:], np.mean(v, axis=0))) for g, v in marks.items()}

    meta = series_matrix_meta(d / "GSE69063_series_matrix.txt.gz")
    out = []
    for gsm, m in meta.items():
        title = m.get("!Sample_title#0", "")
        ch = " | ".join(v for k, v in m.items() if k.startswith("!Sample_characteristics"))
        cel = next((c for c in cel_vals if c.split(".")[0] in title.replace(" ", "_")), None)
        sup = m.get("!Sample_supplementary_file#0", "")
        if cel is None:
            cel = next((c for c in cel_vals if c.split(".")[0] in sup), None)
        if cel is None:
            continue
        study = ("Trauma" if cel.startswith("T") else "Sepsis" if cel.startswith("S")
                 else "Anaphylaxis" if cel.startswith("AS") else "")
        row = dict(gsm=gsm, cel=cel, title=title, characteristics=ch,
                   nqo2_log2_intensity=cel_vals[cel])
        for g in NEUTROPHIL_MARKERS:
            row[g] = mark_vals.get(g, {}).get(cel, np.nan)
        out.append(row)
    df = pd.DataFrame(out)
    assert len(df) == len(meta), f"{len(df)} of {len(meta)} samples matched a CEL column"
    assert df.cel.nunique() == len(df), "a CEL column was matched to more than one GSM"
    assert df.gsm.nunique() == len(df), "a GSM appears twice"
    for _, r in df.iterrows():   # cross-check against the deposit's own GSM -> file link
        sup = meta[r.gsm].get("!Sample_supplementary_file#0", "")
        assert not sup or r.cel.split(".")[0] in sup, f"{r.gsm} matched {r.cel}, deposit says {sup}"
    return write(df, "gse69063", "nqo2_log2_intensity", "log2 normalised intensity (as deposited)")


# ----------------------------------------------------------------- 3. pediatric severe TBI (figshare)
def peds(raw):
    """Salmon transcript TPM (sheet Gencode45 of the deposited workbook), summed per gene via t2g.

    Also keeps the deposit's own CIBERSORTx cell fractions, which the neutrophil adjustment uses.
    """
    from openpyxl import load_workbook
    d = raw / "figshare28303880_pedsTBI"
    t2g = {r[0]: (r[2] or r[1]) for r in csv.reader(open(d / "t2g.tsv"), delimiter="\t") if len(r) >= 3}
    wb = load_workbook(d / "d.xlsx", read_only=True, data_only=True)
    it = wb["Gencode45"].iter_rows(values_only=True)
    head = [c for c in next(it)]
    n = len([c for c in head[1:] if c])
    samples = head[1:n + 1]
    total = np.zeros(n)
    marks = {}
    n_tx = 0
    for r in it:
        if not r or not r[0]:
            continue
        sym = t2g.get(str(r[0]).split(".")[0])
        if sym == NQO2_SYMBOL:
            total += np.array([float(x or 0) for x in r[1:n + 1]])
            n_tx += 1
        elif sym in NEUTROPHIL_MARKERS:
            marks[sym] = marks.get(sym, np.zeros(n)) + np.array([float(x or 0) for x in r[1:n + 1]])
    assert n_tx > 0, "no NQO2 transcript found in sheet Gencode45"

    cib = [r for r in wb["CIBERSORTx"].iter_rows(values_only=True) if r and r[0]]
    chead = [str(c) for c in cib[0]]
    def frac(label):
        j = next((i for i, c in enumerate(chead) if label.lower() in c.lower()), None)
        return {str(r[0]): float(r[j] or 0) for r in cib[1:]} if j is not None else {}
    neu, mono = frac("Neutrophil"), frac("Monocyte")

    stats_rows = [r[:7] for r in wb["Stats"].iter_rows(values_only=True, max_row=80)
                  if r and r[0] and str(r[0]).startswith("TBI")]
    smeta = {str(r[0]): r for r in stats_rows}
    df = pd.DataFrame(dict(sample_id=list(samples), nqo2_tpm=total,
                           patient=[(smeta.get(str(s)) or [None]*3)[1] for s in samples],
                           group=[(smeta.get(str(s)) or [None]*3)[2] for s in samples],
                           timepoint=[(smeta.get(str(s)) or [None]*4)[3] for s in samples],
                           neutrophil_fraction=[neu.get(str(s), np.nan) for s in samples],
                           monocyte_fraction=[mono.get(str(s), np.nan) for s in samples]))
    for g in NEUTROPHIL_MARKERS:
        df[g] = marks.get(g, np.full(n, np.nan))
    assert df.group.notna().all(), "some samples have no group in sheet Stats"
    return write(df, "peds_tbi", "nqo2_tpm", f"gene-summed TPM over {n_tx} NQO2 transcripts",
                 "- take log2(TPM + 1) before analysis")


# ----------------------------------------------------------------- 4. GSE223245 (severity)
def gse223245(raw):
    """Two probes map to NQO2 on GPL33038; both are kept and reported separately."""
    d = raw / "GSE223245"
    gtxt = (d / "GPL33038_full.txt").read_text(errors="replace")
    gbody = gtxt.split("!platform_table_begin\n", 1)[1].split("!platform_table_end", 1)[0]
    gpl = pd.read_csv(io.StringIO(gbody), sep="\t", low_memory=False)
    idcol = gpl.columns[0]
    symcol = next(c for c in gpl.columns
                  if gpl[c].astype(str).str.fullmatch(NQO2_SYMBOL, case=False).any())
    probes = gpl.loc[gpl[symcol].astype(str).str.upper() == NQO2_SYMBOL, idcol].astype(str).tolist()
    mat = series_matrix_table(d / "GSE223245_series_matrix.txt.gz")
    probes = [p for p in probes if p in mat.index]
    assert probes, f"no NQO2 probe of {probes} present in the matrix"
    meta = series_matrix_meta(d / "GSE223245_series_matrix.txt.gz")
    out = []
    for gsm in mat.columns:
        m = meta.get(gsm, {})
        ch = " | ".join(v for k, v in m.items() if k.startswith("!Sample_characteristics"))
        row = dict(gsm=gsm, title=m.get("!Sample_title#0", ""), characteristics=ch)
        for p in probes:
            row[f"nqo2_{p}"] = float(mat.at[p, gsm])
        out.append(row)
    df = pd.DataFrame(out)
    return write(df, "gse223245", "nqo2_<probe>", "deposited value (as submitted)",
                 f"- probes: {', '.join(probes)}")


# ----------------------------------------------------------------- 5-7. count matrices
def _counts_dataset(raw, name, counts_path, reader, id_match):
    d = raw / name
    counts = reader(d / counts_path)
    hits = [i for i in counts.index if id_match(str(i))]
    assert hits, f"{name}: NQO2 not found among {len(counts)} features"
    num = counts.apply(pd.to_numeric, errors="coerce")
    assert num.notna().all().all(), f"{name}: non-numeric counts present"
    # sum RAW counts across features, then normalise. Summing log2(CPM + 1) would multiply the
    # linear values and add a pseudocount per feature.
    lcpm = cpm_log2(pd.concat([num.drop(index=hits), num.loc[hits].sum(axis=0).to_frame("NQO2").T]))
    v = lcpm.loc["NQO2"]
    sm = next(d.glob("*series_matrix*"), None)
    meta = series_matrix_meta(sm) if sm else {}
    out = []
    for s in counts.columns:
        gsm = next((g for g, m in meta.items()
                    if s == g or s in str(m.get("!Sample_title#0", ""))
                    or any(s in str(v) for k, v in m.items()
                           if k.startswith(("!Sample_description", "!Sample_supplementary_file")))), "")
        m = meta.get(gsm, {})
        out.append(dict(sample_id=s, gsm=gsm, title=m.get("!Sample_title#0", ""),
                        characteristics=" | ".join(val for k, val in m.items()
                                                   if k.startswith("!Sample_characteristics")),
                        nqo2_log2_cpm=float(v[s])))
    df = pd.DataFrame(out)
    if meta:
        assert (df.gsm != "").all(), f"{name}: {(df.gsm == '').sum()} columns matched no GSM"
        assert df.gsm.nunique() == len(df), f"{name}: a GSM was matched to more than one column"
    return write(df, name.lower(), "nqo2_log2_cpm", "log2(CPM + 1) from deposited counts",
                 f"- feature(s): {', '.join(map(str, hits))}")


def gse171718(raw):
    rd = lambda p: pd.read_csv(p, sep="\t", index_col=0)
    return _counts_dataset(raw, "GSE171718", "GSE171718_Raw_gene_counts_matrix.txt.gz", rd,
                           lambda i: i.split(".")[0] == NQO2_ENSEMBL)


def gse319802(raw):
    rd = lambda p: pd.read_csv(p, index_col=0)
    return _counts_dataset(raw, "GSE319802", "GSE319802_counts.csv.gz", rd,
                           lambda i: i.split(".")[0] == NQO2_ENSEMBL or i.endswith("_" + NQO2_SYMBOL))


def gse193952(raw):
    """Counts arrive as one file per sample inside GSE193952_RAW.tar."""
    d = raw / "GSE193952"
    cols = {}
    with tarfile.open(d / "GSE193952_RAW.tar") as tf:
        for mem in tf.getmembers():
            if not mem.isfile():
                continue
            fh = tf.extractfile(mem)
            data = gzip.decompress(fh.read()) if mem.name.endswith(".gz") else fh.read()
            # htseq count files are headerless: "<gene>\t<count>". Never infer a header here,
            # or the first gene row is silently consumed as one.
            s = pd.read_csv(io.BytesIO(data), sep="\t", index_col=0, header=None)
            name = mem.name.split("_")[0]
            cols[name] = s.iloc[:, 0]
    counts = pd.DataFrame(cols)
    hits = [i for i in counts.index if str(i).split(".")[0] == NQO2_ENSEMBL
            or str(i).upper() == NQO2_SYMBOL]
    assert hits, f"NQO2 not found among {len(counts)} features in GSE193952_RAW.tar"
    assert counts.notna().all().all(), "GSE193952: missing counts"
    lcpm = cpm_log2(pd.concat([counts.drop(index=hits),
                               counts.loc[hits].sum(axis=0).to_frame("NQO2").T]))
    v = lcpm.loc["NQO2"]
    sm = next(d.glob("*series_matrix*"))
    meta = series_matrix_meta(sm)
    out = []
    for s in counts.columns:
        gsm = s if s in meta else next(
            (g for g, m in meta.items() if s in str(m.get("!Sample_title#0", ""))), "")
        m = meta.get(gsm, {})
        out.append(dict(sample_id=s, gsm=gsm, title=m.get("!Sample_title#0", ""),
                        characteristics=" | ".join(val for k, val in m.items()
                                                   if k.startswith("!Sample_characteristics")),
                        nqo2_log2_cpm=float(v[s])))
    dfo = pd.DataFrame(out)
    assert (dfo.gsm != "").all() and dfo.gsm.nunique() == len(dfo), "GSE193952: GSM matching is not 1:1"
    return write(dfo, "gse193952", "nqo2_log2_cpm",
                 "log2(CPM + 1) from deposited counts", f"- feature(s): {', '.join(map(str, hits))}")


DATASETS = dict(swat_plasma=swat, gse69063=gse69063, peds_tbi=peds, gse223245=gse223245,
                gse193952=gse193952, gse319802=gse319802, gse171718=gse171718)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True, type=Path, help="directory holding the deposits")
    ap.add_argument("--only", nargs="*", default=list(DATASETS))
    a = ap.parse_args()
    fail = 0
    for k in a.only:
        print(f"{k}:")
        try:
            DATASETS[k](a.raw)
        except Exception as e:
            fail += 1
            print(f"  FAILED {type(e).__name__}: {e}")
    sys.exit(1 if fail else 0)
