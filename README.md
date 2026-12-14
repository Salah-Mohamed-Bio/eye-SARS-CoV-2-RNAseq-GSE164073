# Transcriptional Response of Human Eye Tissues to SARS-CoV-2 (GSE164073)

**Differential expression of SARS-CoV-2 vs mock infection in donor cornea, limbus and sclera with DESeq2 (R)**

A reproducible bulk RNA-seq reanalysis of public data (GEO [GSE164073](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164073)): quality checks of the count matrix, a model that accounts for tissue, a global infection-vs-mock contrast, per-tissue contrasts, and a look at inflammatory (NF-κB) and interferon marker genes.

---

## Key findings

- **17,925 genes tested; 102 differentially expressed** in infected vs mock tissue (adjusted p < 0.01, |log2 fold change| > 1, mean normalised count > 20): **43 up and 59 down**.
- **Up in infection: an inflammatory / NF-κB-type response.** Top genes by significance include *SOD2* (log2FC ≈ 3.0), *TNFAIP3*, *C3*, *RELB*, *IL6*, the chemokines *CXCL1, CXCL2, CXCL3, CXCL5, CXCL6, CXCL8*, *CCL2*, and the TNF-induced genes *TNFAIP2, TNFAIP3, TNFAIP6*.
- **Down in infection:** mainly epithelial and extracellular-matrix genes (e.g. *ACAN*, *KRT13*, *KRT18*, *KRT19*, *AQP5*, *TRIM29*, several *CEACAM* genes).
- **The response differs between tissues.** Analysed separately: cornea 127 DE genes (66 up / 61 down), limbus 143 (43 / 100), sclera 112 (63 / 49); **22 genes are DE in all three** (mostly NF-κB / inflammatory genes such as *SOD2, TNFAIP3, RELB, IL6, CXCL1, CXCL6*). The limbus has by far the most down-regulated genes, and chemokine induction is strongest in limbus and sclera (e.g. *CXCL8*: log2FC 3.15 in limbus, 1.53 in sclera, -0.53 and not significant in cornea). **220 genes** show a significantly different infection effect between cornea and sclera.
- **Tissue identity dominates the data.** The first two principal components (71% and 25% of the variance) separate cornea, limbus and sclera; the infection effect is much smaller.
- **Classic interferon-stimulated genes show small changes in all three tissues:** *ISG15*, *IFIT1*, *MX1*, *OAS1* have |log2FC| ≤ 1.0 in every tissue (largest: *MX1* 1.0 in limbus).

---

## Dataset and study design

| | |
|---|---|
| Source | GEO GSE164073, *Homo sapiens*, bulk RNA-seq (polyA-selected, stranded mRNA libraries per the source study) |
| Samples | 18 = 3 tissues (cornea, limbus, sclera) × 2 conditions (mock, SARS-CoV-2) × 3 replicates |
| Input used here | Gene-level count matrix provided by the authors on GEO (`GSE164073_Eye_count_matrix.csv`, 27,945 genes × 18 samples) |
| Sample table | [`counts/samples.tsv`](counts/samples.tsv) (GEO/SRA accessions, 4 sequencing runs per sample, raw reads and counted reads) |

| Tissue | Mock | SARS-CoV-2 |
|---|---|---|
| Cornea | MW1–MW3 | MW4–MW6 |
| Limbus | MW7–MW9 | MW10–MW12 |
| Sclera | MW13–MW15 | MW16–MW18 |

The tissues come from post-mortem donor eyes that were infected for 24 hours (source study: Eriksen et al., see credits). The count matrix was used as published; reads were **not** re-aligned here.

---

## Analysis

```
GEO count matrix (27,945 genes × 18 samples)
  → keep genes with ≥ 10 total reads (17,925 genes)
  → DESeq2, design ~ tissue + infection
  → quality checks: size factors, normalisation boxplots, dispersion plot, p-value histogram
  → contrast CoV2 vs mock → PCA / MA / volcano
  → DESeq2 with a combined tissue_infection group → one contrast per tissue
  → difference between tissues in the infection effect (cornea vs sclera)
  → NF-κB and interferon marker genes
```

| Step | Settings |
|---|---|
| Filtering | genes with total count ≥ 10 across all samples |
| Model | `~ tissue + infection` (Wald test, Benjamini–Hochberg) |
| DE call | adjusted p < 0.01, \|log2FC\| > 1, baseMean > 20 |
| Quality checks | size factors, boxplots of raw vs normalised counts, dispersion plot, p-value histogram (`results/qc_*.png`, `results/size_factors.csv`) |
| Visualisation | variance-stabilising transformation (`vst`, blind = FALSE) for the PCA |
| Per-tissue contrasts | model `~ 0 + group` (group = tissue_infection), contrast CoV2 vs mock within each tissue |
| Interaction | (cornea CoV2 − cornea mock) − (sclera CoV2 − sclera mock) |

The script stops if the count matrix does not have 18 samples, contains missing or negative values, or if the sample order or labels do not match `counts/samples.tsv`.

---

## Results

### PCA

![PCA](results/pca_pc1_pc2.png)

Samples cluster by **tissue** (PC1 71%, PC2 25%). Infected and mock samples of the same tissue sit close together, with a visible shift in limbus and sclera.

### Volcano plot (CoV2 vs mock, all tissues)

![Volcano plot](results/volcano_infection.png)

The y-axis shows −log10 of the **adjusted** p-value (the axis label is the plotting package's default). Red points pass both thresholds (adjusted p < 0.01 and |log2FC| > 1); the table counts of 102 genes also require mean normalised count > 20.

### MA plot

![MA plot](results/ma_plot.png)

### Top differentially expressed genes

| Gene | log2FC | Adjusted p |
|---|---|---|
| *SOD2* | 2.99 | 1.0e-288 |
| *TNFAIP3* | 1.84 | 5.1e-142 |
| *C3* | 2.09 | 1.3e-97 |
| *ACAN* | -1.98 | 1.4e-94 |
| *RIPOR3* | 1.81 | 5.6e-56 |
| *ACTC1* | -1.98 | 5.4e-53 |
| *TNFAIP2* | 1.48 | 5.1e-47 |
| *PTGFR* | 1.10 | 7.3e-46 |
| *RELB* | 1.43 | 6.8e-39 |
| *ZC3H12A* | 1.12 | 9.7e-33 |

Full tables: `results/DE_genes_infection.csv` (the 102 DE genes) and `results/all_genes_infection.csv` (all 17,925 tested genes).

### Per-tissue infection effects

| Tissue | DE genes | Up | Down |
|---|---|---|---|
| Cornea | 127 | 66 | 61 |
| Limbus | 143 | 43 | 100 |
| Sclera | 112 | 63 | 49 |

- **22 genes are DE in all three tissues:** *ACAN, ACTC1, C3, CGNL1, CH25H, CTSS, CXCL1, CXCL6, IL32, IL6, IRAK2, KRT18, RELB, RIPOR3, SAMD11, SLC39A8, SOD2, ST8SIA1, TNFAIP2, TNFAIP3, TNFAIP6, WFDC1*.
- **220 genes** have a different infection effect in cornea than in sclera (interaction contrast, adjusted p < 0.01; `results/interaction_cornea_vs_sclera.csv`).

Tables: `results/all_genes_cornea.csv`, `all_genes_limbus.csv`, `all_genes_sclera.csv`, `per_tissue_summary.txt`.

### Inflammatory vs interferon marker genes (log2 fold change, CoV2 vs mock)

| Gene | Group | All tissues | Cornea | Limbus | Sclera |
|---|---|---|---|---|---|
| *SOD2* | NF-κB target | 2.99 | 3.06 | 2.64 | 3.26 |
| *TNFAIP3* | NF-κB target | 1.84 | 2.02 | 1.64 | 1.86 |
| *RELB* | NF-κB target | 1.43 | 1.74 | 1.29 | 1.28 |
| *IL6* | NF-κB target | 1.46 | 1.72 | 1.60 | 1.01 |
| *CXCL8* | NF-κB target | 1.38 | -0.53 | 3.15 | 1.53 |
| *ISG15* | interferon-stimulated | 0.01 | 0.19 | -0.12 | -0.04 |
| *IFIT1* | interferon-stimulated | 0.18 | 0.07 | 0.22 | 0.23 |
| *MX1* | interferon-stimulated | 0.68 | 0.38 | 1.00 | 0.72 |
| *OAS1* | interferon-stimulated | -0.17 | 0.24 | -0.07 | -0.53 |

Table: `results/marker_genes_log2FC.csv`.

### Quality checks

| Check | Result |
|---|---|
| Size factors (`results/size_factors.csv`) | 0.84 – 1.23 across the 18 samples |
| Normalisation | raw log2 counts already have similar medians; after normalisation they are aligned across all samples |
| Dispersion | falls smoothly with mean expression, with the fitted trend followed by the final estimates; the row of points at the bottom are genes whose estimate was shrunk to the trend, as expected with few replicates |
| P-value histogram | strong peak near zero on a flat background, as expected when many genes respond |

| Normalisation | Dispersion | P-value histogram |
|---|---|---|
| ![Boxplots](results/qc_normalization_boxplots.png) | ![Dispersion](results/qc_dispersion.png) | ![P-values](results/qc_pvalue_histogram.png) |

---

## Interpretation and limitations

- **A broad inflammatory response is consistent with the biology of viral infection of epithelial tissue:** NF-κB-regulated chemokines, TNF-induced genes and *IL6* are strongly induced. This agrees with the response described by the source study.
- **The weak interferon-stimulated-gene signal should not be over-read.** Only four marker genes were examined in detail, expression is bulk, and the 24-hour time point is a single snapshot. Some ISGs (*MX1*, *IFIT2*, *STAT1*) reach statistical significance in the global model with small fold changes, below the |log2FC| > 1 threshold used here.
- **Tissue differences are descriptive.** The stronger chemokine response in limbus and sclera and the many down-regulated genes in limbus are observed with 3 replicates per group; they may partly reflect differences in how much virus infected each tissue, which was not measured here.
- **Down-regulated epithelial genes may reflect cell composition, not regulation inside cells.** Bulk RNA-seq of whole tissue pieces mixes cell types, and cell death or loss after infection would lower epithelial transcripts.
- **Sample pairing is not modelled.** Replicates are treated as independent. If replicates of the same number come from the same donor, a donor term (`~ donor + tissue + infection`) would be more appropriate; donor identity is not given in the sample table.
- **Small sample size:** 3 replicates per condition and tissue.
- **Analysis starts from the authors' count matrix.** Mapping and counting were not repeated here, so quality of alignment is not assessed.
- This is an independent reanalysis for learning and demonstration, not a replication of the published results.

---

## Repository structure

```
.
├── README.md
├── environment.yml                  # R / Bioconductor packages (conda)
├── counts/
│   ├── GSE164073_Eye_count_matrix.csv   # gene × sample counts (from GEO)
│   └── samples.tsv                      # sample metadata and accessions
├── scripts/
│   └── 01_deseq2_infection.R            # full analysis
└── results/                         # figures, DE tables, sessionInfo.txt
```

---

## Reproducing the analysis

Run from the project root.

```bash
conda env create -f environment.yml
conda activate eye_rnaseq
Rscript scripts/01_deseq2_infection.R
```

The R session information used for the results is saved in `results/sessionInfo.txt` (R 4.5.2, DESeq2 1.50.2).

---

## Data and credits

- Data: GEO GSE164073 (public). Sample table includes the GEO and SRA accessions for each sample.
- Source study: Eriksen AZ, Møller R, Makovoz B, Uhl SA, tenOever BR, Blenkinsop TA. *SARS-CoV-2 infects human adult donor eyes and hESC-derived ocular epithelium.* Cell Stem Cell 2021;28(7):1205–1220. doi:[10.1016/j.stem.2021.04.028](https://doi.org/10.1016/j.stem.2021.04.028)
- Tools: R, DESeq2, ggplot2, EnhancedVolcano.

## License

MIT, see [`LICENSE`](LICENSE).

## Author

**Salah Mohamed**: bioinformatics · GitHub: [Salah-Mohamed-Bio](https://github.com/Salah-Mohamed-Bio)
