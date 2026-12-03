# Data provenance

The tables in this directory are **single-gene extracts**: for each deposit, the NQO2 feature (plus,
where the published analysis needs them, five neutrophil marker genes and the deposit's own cell-fraction
estimates) and the sample group labels. Nothing else from any deposit is retained here. Every table is
produced by `src/preprocess.py` from the files listed below; none of it is edited by hand.

Re-create them with:

```bash
bash src/download.sh  ./raw          # fetch the deposits from the public archives
python3 src/preprocess.py --raw ./raw
```

## Source files and checksums

The SHA-256 of each file as downloaded, so you can confirm you have the same bytes we did.

| Dataset | File | Size | SHA-256 |
|---|---|---|---|
| SWAT (Zenodo 10.5281/zenodo.14757173) | `SWAT_proteomics_study.csv` | 20 MB | `acc9dd96eea87710e697736b0d894d574c8cdbe7286c9a9d4b50f1baa45b0dfb` |
| GSE69063 | `GSE69063_Normalized_data_with_annotation.txt.gz` | 21 MB | `e83faed3cda02d2569cb59a7a7beb041af6fc1dc285b7222d0f7f06ff91f28d8` |
| GSE69063 | `GSE69063_series_matrix.txt.gz` | 20 MB | `3b51ce78715d801e52859f9f31b505918cd37c886ed1fe60bc695713b570a161` |
| figshare 28303880 | `d.xlsx` (RNAseq supplement) | 92 MB | `5182e588e1a6c8adfcdcd6ca2eb50dc7950bbcd5fb118208af226b19a6d66db4` |
| figshare 28303880 | `t2g.tsv` (transcript→gene map) | 5.5 MB | `f0ffefa4b2399680f81bfc834d1ec0ae8c1a6e189feafdd2cd948e673fe0a072` |
| GSE223245 | `GSE223245_series_matrix.txt.gz` | 2.4 MB | `cb38add27f0e469f23bc4629300160f9a71ed1ae60b6a45e05670830d2a114cc` |
| GSE223245 | `GPL33038_full.txt` (platform) | 1.1 MB | `564f7369bb904dca7ac2bb2cd81e4662fa1081523ae8c73208d9f28fdcba15af` |
| GSE193952 | `GSE193952_RAW.tar` | 5.5 MB | `36919b5fe3537740e364ffd4f8e1cd7644d339e7282451817ce4d2748ab3581e` |
| GSE193952 | `GSE193952_series_matrix.txt.gz` | 4 KB | `bc40b2f27234153a508250faef0fecec927d28046d2a2fe2213a2d36fe226f61` |
| GSE319802 | `GSE319802_counts.csv.gz` | 2.6 MB | `1efdba7ec37645024c47657b2d48ca4857233eb54c96fe02952e247539f9aa3e` |
| GSE319802 | `GSE319802_series_matrix.txt.gz` | 8 KB | `3280dc8d7c1708e6af997704172d46e3b8a02a42baa71b675b64e462f929d2d1` |
| GSE171718 | `GSE171718_Raw_gene_counts_matrix.txt.gz` | 284 KB | `032c6b30d498fa96627c1c70b76e238a748d07102de8578db7f17b4c1445ca2a` |
| GSE171718 | `GSE171718_series_matrix.txt.gz` | 4 KB | `b13744088c424c7be38ca33905af1f7fab3c3793323f65a650581efe9541de44` |

## Licence and availability of the source deposits

All seven deposits are public and openly available.

| Deposit | Access |
|---|---|
| Zenodo 10.5281/zenodo.14757173 (SWAT) | open access, **CC BY 4.0** |
| figshare 28303880 (pediatric severe TBI) | open access, **CC BY 4.0** |
| GSE69063, GSE223245, GSE193952, GSE319802, GSE171718 | public in NCBI GEO, freely available without restriction |

Please cite the original studies, listed in the top-level README, for any use of these data.

## What each column means

| File | Column | Meaning |
|---|---|---|
| `nqo2_swat_plasma.tsv` | `nqo2_rfu` | linear SomaScan relative fluorescence units — **take log2 before analysis** |
| | `group`, `timepoint_h` | `patient` or `donor`; hours after admission (blank for donors) |
| `nqo2_gse69063.tsv` | `nqo2_log2_intensity` | deposited normalised log2 intensity, probe `4835_at` |
| | `CSF3R` … `FFAR2` | the five neutrophil marker genes, same scale |
| | `characteristics` | the deposit's own sample annotation; the arm and time point are parsed from it |
| `nqo2_peds_tbi.tsv` | `nqo2_tpm` | TPM summed over the 9 NQO2 transcripts — **take log2(TPM + 1)** |
| | `neutrophil_fraction`, `monocyte_fraction` | the deposit's own CIBERSORTx estimates |
| | `group`, `timepoint`, `patient` | from the deposit's `Stats` sheet |
| `nqo2_gse223245.tsv` | `nqo2_clstr_…` | the two NQO2 probes on GPL33038, reported separately throughout |
| `nqo2_gse193952.tsv`, `nqo2_gse319802.tsv`, `nqo2_gse171718.tsv` | `nqo2_log2_cpm` | log2(CPM + 1); library totals use annotated genes only (htseq `__no_feature` and friends are dropped, 26% of the raw column total at GSE193952) |
