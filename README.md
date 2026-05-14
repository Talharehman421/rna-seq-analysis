# RNA-seq Differential Expression Analysis: BRCA Tumor vs Normal

A comprehensive bioinformatics pipeline for identifying differentially expressed genes in breast cancer tissue using DESeq2 and TCGA data.

![Status](https://img.shields.io/badge/status-complete-brightgreen)
![License](https://img.shields.io/badge/license-MIT-blue)
![Language](https://img.shields.io/badge/language-R%2FPython-orange)
![Samples](https://img.shields.io/badge/samples-1%2C232-blue)
![Genes](https://img.shields.io/badge/genes-20%2C697-blue)

---

## 📋 Project Overview

This project performs differential expression analysis on breast cancer (BRCA) RNA-seq data from The Cancer Genome Atlas (TCGA). The analysis identifies genes that are significantly upregulated or downregulated in tumor tissue compared to normal breast tissue.

### Key Findings

**✅ 16,528 significantly differentially expressed genes identified (padj < 0.05)**

- **10,166 upregulated** in tumor tissue
- **6,362 downregulated** in tumor tissue

### Key Features
- ✅ **1,232 TCGA breast cancer samples** (1,119 tumor + 113 normal)
- ✅ **20,697 genes** analyzed (after quality filtering)
- ✅ **Publication-quality visualizations** (volcano plots, heatmaps, MA plots, PCA)
- ✅ **Rigorous statistical testing** using DESeq2
- ✅ **Complete reproducible pipeline**

---

## 🔬 Biological Background

### What is RNA-seq?
RNA-sequencing (RNA-seq) measures the abundance of RNA molecules (transcripts) in cells or tissues. These measurements tell us which genes are "turned on" (highly expressed) and which are "turned off" (lowly expressed) in different conditions.

### Differential Expression Analysis
This project compares gene expression between:
- **Tumor samples** — breast cancer tissue
- **Normal samples** — healthy breast tissue

We identify genes that show statistically significant differences between these two conditions. These genes may:
- Be therapeutic targets for cancer drugs
- Serve as biomarkers for diagnosis or prognosis
- Reveal biological pathways involved in cancer development

---

## 📊 Dataset

**Source:** [GEO GSE62944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62944)

**Publication:** TCGA (The Cancer Genome Atlas) — Multiple publications

**Samples:**
- **1,119 tumor samples** — primary breast cancer tissue (TCGA-XX-XXXX-01)
- **113 normal samples** — adjacent normal breast tissue (TCGA-XX-XXXX-11)

**Genes:** 
- Raw: 23,368 genes
- After filtering: 20,697 genes (removed lowly expressed genes)

**Data format:** Pre-processed read counts (FeatureCounts from Rsubread)

---

## 📈 Key Results

### Top Upregulated Genes in Breast Cancer Tumor

| Gene | log2FC | padj | Description |
|------|--------|------|-------------|
| COL10A1 | 7.10 | <10⁻⁴⁶ | Collagen type X - involved in bone development |
| MMP11 | 6.26 | <10⁻⁴⁶ | Matrix metalloproteinase - cancer progression |
| NEK2 | 4.29 | 1.93×10⁻³¹⁷ | Cell cycle regulation - tumor growth |
| MIR4508 | 6.87 | 5.79×10⁻³⁰¹ | MicroRNA - cancer marker |
| COL11A1 | 6.16 | 2.35×10⁻²⁶⁴ | Collagen type XI - tumor invasion |

### Top Downregulated Genes in Breast Cancer Tumor

| Gene | log2FC | padj | Description |
|------|--------|------|-------------|
| GPAM | -4.43 | <10⁻⁴⁶ | Lipid metabolism - tumor suppression |
| MYOM1 | -4.74 | <10⁻⁴⁶ | Myomesin - muscle protein |
| FHL1 | -5.03 | 1.86×10⁻²⁸³ | Four-and-a-half LIM - tumor suppressor |
| TNS1 | -3.13 | 3.98×10⁻²⁷⁶ | Tensin - cell adhesion |
| LOC100128164 | -4.90 | 1.11×10⁻²⁶⁴ | Uncharacterized protein |

---

## 🛠️ Methodology

### Pipeline Overview

```
Raw Counts Matrix (23,368 genes × 1,232 samples)
        ↓
    Pre-filtering (remove low-count genes)
        ↓
    DESeq2 Normalization (median-of-ratios)
        ↓
    Statistical Testing (Negative Binomial GLM)
        ↓
    Multiple Testing Correction (Benjamini-Hochberg)
        ↓
    Results & Visualizations
```

### Data Processing
1. **Load** tumor and normal expression matrices
2. **Filter** BRCA samples using cancer-type labels
3. **Combine** into single counts matrix (genes × samples)
4. **Create** metadata file (sample → condition mapping)

### Differential Expression Analysis
1. **Pre-filtering:** Retain genes with ≥10 counts in ≥10 samples → 2,671 genes removed
2. **Normalization:** DESeq2 median-of-ratios normalization
3. **Statistical Model:** Negative Binomial GLM with condition effect
4. **Testing:** Wald test for log2 fold-change significance
5. **Multiple Testing Correction:** Benjamini-Hochberg FDR correction
6. **Significance:** padj < 0.05, |log2FC| > 1

### Quality Control
- **Dispersion estimates** — assess data variability
- **PCA plot** — check sample clustering and batch effects
- **MA plot** — verify normalized expression and fold-change distribution
- **Heatmap** — visualize top DE genes across samples

---

## 📁 Project Structure

```
rna-seq-analysis/
├── README.md                          # This file
├── LICENSE                            # MIT License
├── .gitignore                         # Git ignore rules
├── environment.yml                    # Conda environment
├── METHODS.md                         # Detailed methodology
│
├── scripts/
│   ├── prepare_brca.py                # Data preparation (Python)
│   └── deseq2_analysis.R              # Differential expression (R)
│
├── data/
│   ├── processed/                     # Processed data files
│   │   └── brca_counts.csv            # Final counts matrix
│   └── metadata/
│       └── brca_metadata.csv          # Sample condition labels
│
└── results/
    ├── deseq2_all_genes.csv           # All genes tested
    ├── deseq2_significant_genes.csv   # Sig genes (padj < 0.05)
    ├── deseq2_top20_upregulated.csv   # Top upregulated
    ├── deseq2_top20_downregulated.csv # Top downregulated
    └── plots/
        ├── 01_ma_plot.png             # MA plot
        ├── 02_volcano_plot.png        # Volcano plot
        ├── 03_heatmap_top50_de_genes.png
        ├── 04_pca_plot.png            # PCA plot
        └── 05_dispersion_plot.png     # Dispersion plot
```

---

## 🚀 Quick Start

### Prerequisites
- Python 3.10+
- R 4.0+
- Conda (Anaconda or Miniconda)
- Git

### Installation

```bash
# Clone the repository
git clone https://github.com/yourusername/rna-seq-analysis.git
cd rna-seq-analysis

# Create conda environment
conda env create -f environment.yml

# Activate environment
conda activate rnaseq
```

### Running the Analysis

#### Step 1: Download and Prepare Data
```bash
# Download GSE62944 dataset manually from:
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62944
# Place files in: data/raw/

# Run data preparation script
python scripts/prepare_brca.py
```

#### Step 2: Run Differential Expression Analysis
```bash
# Using RStudio (recommended):
# 1. Open scripts/deseq2_analysis.R in RStudio
# 2. Set working directory to project folder
# 3. Source the entire script (Ctrl+Shift+S)

# Or via command line:
Rscript scripts/deseq2_analysis.R
```

#### Step 3: Check Results
```bash
# View significant genes
head results/deseq2_significant_genes.csv

# View plots
ls -lh results/plots/
```

---

## 📊 Visualizations

### Volcano Plot
- Shows log2(Fold Change) vs -log10(padj)
- Red points = significant genes
- Top-left: downregulated; Top-right: upregulated

### MA Plot
- Shows mean expression vs fold-change
- Verifies normalization removed systematic biases
- Red points = significant genes

### Heatmap
- Top 50 significantly DE genes
- Rows = genes, Columns = samples
- Color: log2-transformed expression (blue=low, red=high)
- Clustering shows co-expression patterns

### PCA Plot
- Sample clustering visualization
- Shows clear separation between tumor and normal
- Validates strong biological signal
- No obvious batch effects

### Dispersion Plot
- Shows mean-variance relationship
- Validates negative binomial model assumptions
- Points should cluster along trend line

---

## 📚 Technologies Used

### Data Processing
- **Python 3.10**
- **pandas** — data manipulation
- **NumPy** — numerical computing

### Statistical Analysis
- **R 4.3+**
- **DESeq2** — differential expression testing
- **ggplot2** — visualization
- **pheatmap** — heatmap creation
- **EnhancedVolcano** — volcano plot

### Version Control
- **Git** — repository management
- **GitHub** — code hosting

---

## 📖 How to Use This Repository

### For Learning
This project is excellent for learning:
- RNA-seq analysis pipeline design
- DESeq2 differential expression analysis
- Statistical testing in bioinformatics
- Data visualization for genomics
- Reproducible research practices

### For Research
You can adapt this pipeline for:
- Different TCGA cancer types
- Other GEO datasets
- Custom RNA-seq experiments
- Single-cell RNA-seq data (with modifications)

### For Portfolio/Resume
This project demonstrates:
- Advanced statistical analysis
- Bioinformatics pipeline design
- Large dataset handling (1,200+ samples)
- Publication-quality visualizations
- Reproducible research methodology
- Documentation and version control

---

## 📄 License

This project is licensed under the MIT License — see LICENSE file for details.

---

## 🤝 Contributing

Contributions, issues, and feature requests are welcome!

To contribute:
1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit changes (`git commit -m 'Add amazing feature'`)
4. Push to branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

---

## 📞 Contact

For questions or suggestions about this project:
- **Email:** talha@example.com
- **GitHub:** [@yourusername](https://github.com/yourusername)
- **LinkedIn:** [Your LinkedIn Profile](https://linkedin.com/in/yourprofile)

---

## 🙏 Acknowledgments

- **TCGA Project** — for providing the cancer genomics data
- **GEO (Gene Expression Omnibus)** — for data repository
- **DESeq2 Authors** — for the statistical method
- **Bioconductor** — for R bioinformatics tools

---

## 📚 References

1. Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12):550. doi:10.1186/s13059-014-0550-8

2. The Cancer Genome Atlas Project (TCGA). https://www.cancer.gov/tcga

3. Barrett T, et al. (2013). NCBI GEO: archive for functional genomics data sets. *Nucleic Acids Research*, 41:D991-D995.

4. Anders S, Huber W (2010). Differential expression analysis for sequence count data. *Genome Biology*, 11:R106.

5. Soneson C, Love MI, Robinson MD (2016). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*, 4:1521.

---

## 📈 Analysis Summary Statistics

- **Total genes analyzed:** 20,697
- **Significantly DE genes:** 16,528 (80%)
- **Upregulated in tumor:** 10,166 (61%)
- **Downregulated in tumor:** 6,362 (39%)
- **Analysis date:** May 2026
- **Execution time:** ~10 minutes

---

**Last Updated:** May 14, 2026  
**Maintained by:** Talha  
**Status:** ✅ Complete and tested
