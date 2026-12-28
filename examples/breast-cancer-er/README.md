# Breast cancer · Estrogen receptor binding across tumors

Across 18 primary breast tumor ChIP-seq profiles, the median overlap at 1 kb was 8.16% for three pairs sharing a tumor code and 5.77% for 150 other pairs. The two distributions overlap substantially.

[Ross-Innes et al., Nature](https://doi.org/10.1038/nature10730) · [GSE32222](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32222)

## Reproduce the study

From the repository root on macOS or Linux, run the following in a shell with Python 3.12 available.

```bash
cd examples/breast-cancer-er
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The verifier checks SHA-256 digests, rebuilds in a temporary directory without downloads, compares every result table with numeric tolerance and checks that PNG and SVG files render. To regenerate the working files in this directory, run `python run.py`.

## Inputs and provenance

[Data](data/) · [Input digests](inputs.json) · [Sources and usage terms](sources.json)

18 primary ER-positive tumor assays. MACS tables only. hg18. Integer midpoint floor((start+end)/2) divided into fixed width bins. No raw reads or genomic intervals deposited here. To repeat the extraction, save each download under the key listed in sources.json in a separate cache. Check each SHA-256 against that manifest and run `python prepare.py /path/to/cache /path/to/new-folder`. Compare with the frozen data before updating. Source annotations can change.

## 1. Do similar peak totals mean the same sites?

ChIP-seq marks regions enriched for estrogen receptor (ER) binding. Two tumors can have similar numbers of peaks at different genomic sites. Use the authors’ hg18 MACS peak tables for primary ER-positive tumors only. Eighteen assays represent 15 tissue codes. Keep each assay distinct.

Take the integer midpoint of each reported interval, divide by bin width and round down. Count each chromosome and bin combination once. Jaccard similarity equals shared bins divided by the union. For each row of overlaps.tsv the union is n_first + n_second − shared. Check the diagonal against one and compare off-diagonal cells. Overlap measures positional agreement. It cannot identify a target gene or establish a transcriptional response.

![Do similar peak totals mean the same sites?](results/figures/overlap.png)

[Open scalable figure](results/figures/overlap.svg)

## 2. How sensitive is agreement to resolution?

Repeat all 153 comparisons at 500, 1,000 and 2,000 bases. The same-code median rises from 7.85% to 8.42%. Wider bins can merge nearby sites, while a boundary can split nearby peaks. At 1 kb, same-code values span 3.47–18.21% and different-code values span 0.64–31.46%.

**Try it.** Inspect all three same-code pairs in jaccard.tsv. Every assay contributes to several pairs, so treating 153 values as independent would overstate precision. Differences could reflect tissue heterogeneity, enrichment or peak detection. These comparisons do not test clinical response.

![How sensitive is agreement to resolution?](results/figures/bin_width.png)

[Open scalable figure](results/figures/bin_width.svg)

## Result tables

[jaccard](results/tables/jaccard.tsv) · [matrix](results/tables/matrix.tsv) · [sensitivity](results/tables/sensitivity.tsv)

This educational reanalysis addresses a specific question using public data. It is separate from the original authors’ full analyses and is unsuitable for clinical decisions.
