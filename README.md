# ChIP-Seq Data Analysis in Cancer

## Breast cancer · Estrogen receptor binding across tumors

Across 18 primary breast tumor ChIP-seq profiles, the median overlap at 1 kb was 8.16% for three pairs sharing a tumor code and 5.77% for 150 other pairs. The two distributions overlap substantially.

[Study walkthrough and reproduction instructions](medical/README.md) · [Data](medical/data/) · [Results](medical/results/tables/)

![Do similar peak totals mean the same sites?](medical/results/figures/overlap.png)

---

## Additional teaching material

## Do equal peak counts mean equal agreement?

Two simulated pairs of reports contain six peak labels per replicate. Labels here are already matched across reports. The calculation only compares membership in sets.

![Do equal peak counts mean equal agreement?](results/figures/overlap.png)

**Read the figure.** Pair A shares five of seven distinct labels (71.4%). Pair B shares two of ten (20%). Identical list lengths can hide different membership. The comparison does not test differential binding or identify a cancer mechanism.

**Try it.** Remove a label found only in one replicate. The intersection stays fixed while the union shrinks. Why can the overlap score rise even though the shared evidence did not increase?

Run the example with base R 4.5 from the repository root. No network access is required.

```bash
Rscript --vanilla example.R
Rscript --vanilla tests/example.R
```

[Example data](data/example/) · [Result table](results/tables/overlap.tsv) · [Code](example.R) · [Checks](tests/example.R)

The automated checks cover this example only. The original workflow below has separate dependencies and has not been run end to end.

## Overview
This project focuses on analyzing ChIP-Seq data to identify protein-DNA interactions within cancer cells. By understanding where transcription factors and other DNA-binding proteins bind across the genome, we can gain insights into the regulatory mechanisms that may be disrupted in cancer. The analysis includes peak calling, differential binding analysis, and peak annotation, as a conceptual overview of a larger study.

## Biological Context
ChIP-Seq (Chromatin Immunoprecipitation Sequencing) is a powerful technique used to identify the binding sites of DNA-associated proteins across the genome. In cancer, abnormal binding patterns of transcription factors can lead to dysregulated gene expression, contributing to uncontrolled cell growth, metastasis, and tumor progression. This project aims to identify these aberrant binding events in cancer cells to uncover potential therapeutic targets and biomarkers.

## Installation

### R Environment
Ensure R is installed on your system. You can install the required packages using Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("DiffBind", "csaw", "ChIPseeker"))
```

### Python Environment (Optional)
If you need additional analysis or visualization, you might require `pybedtools` in Python:

```bash
pip install pybedtools
```

## Usage

1. **Data Preparation:**
   - Prepare a sample sheet (`samplesheet.csv`) that includes the paths to your ChIP-Seq data files (e.g., BAM files) and metadata such as the condition (e.g., cancer vs. normal).

2. **Load and Analyze Data:**
   - Load your ChIP-Seq data into R using the provided script. This will count reads in peaks, set up contrasts for differential binding analysis, and perform the analysis.

3. **Peak Annotation:**
   - Use `ChIPseeker` to annotate the identified peaks with genomic features, providing context on the functional impact of these binding events.

4. **Visualization:**
   - Visualize the distribution of peaks relative to genomic features such as promoters, enhancers, and gene bodies. This helps in understanding the potential regulatory roles of the identified peaks.

5. **Save Results:**
   - Save the annotated peaks and differential binding results for further analysis or integration with other datasets.

### Example Commands

Here’s a quick walkthrough using the R script:

```r
# Load and analyze ChIP-Seq data
samples <- dba(sampleSheet="samplesheet.csv")
samples <- dba.count(samples)
samples <- dba.contrast(samples, categories=DBA_CONDITION)
samples <- dba.analyze(samples)

# Annotate peaks with genomic features
peakAnno <- annotatePeak(dba.peakset(samples), TxDb=txdb)

# Visualize the peak annotations
plotPeakAnnotation(peakAnno)

# Save the annotated peaks
write.csv(as.data.frame(peakAnno), file = "Annotated_Peaks.csv")
```

## Future Directions

1. **Integration with RNA-Seq Data:**
   - Integrate the ChIP-Seq data with RNA-Seq data to correlate transcription factor binding events with gene expression changes in cancer. This could help identify regulatory networks that are disrupted in cancer.

2. **Differential Binding Analysis Across Conditions:**
   - Extend the differential binding analysis to include comparisons across multiple conditions, such as different cancer subtypes or treated versus untreated samples. This can reveal how treatment or genetic background affects protein-DNA interactions.

3. **Chromatin Accessibility and Histone Modification:**
   - Combine ChIP-Seq data with chromatin accessibility data (e.g., ATAC-Seq) and histone modification profiles to provide a more comprehensive view of the epigenetic landscape in cancer.

4. **Functional Validation:**
   - Use the results from the ChIP-Seq analysis to guide experimental validation, such as CRISPR-based knockout or overexpression studies, to assess the functional impact of the identified binding events on cancer cell behavior.

## Notes

- **Data Quality:** Ensure your ChIP-Seq data is pre-processed and aligned to a reference genome before running the analysis. Quality control steps such as removing duplicates and filtering low-quality reads are crucial for accurate results.
- **Customization:** The provided scripts can be customized to focus on specific genomic regions, transcription factors, or histone marks of interest, depending on the research question.

## Conclusion

The bundled exercise measures agreement between reported sets. It cannot establish differential binding or clinical relevance. The original [Rcode.R](Rcode.R) requires separate inputs.
