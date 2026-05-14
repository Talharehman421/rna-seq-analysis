# Methods and Technical Details

## Table of Contents
1. [Data Source](#data-source)
2. [Data Processing](#data-processing)
3. [Statistical Methods](#statistical-methods)
4. [Quality Control](#quality-control)
5. [Visualization Techniques](#visualization-techniques)

---

## Data Source

### Dataset: GSE62944 (TCGA Breast Cancer RNA-seq)

**Accession:** GSE62944  
**Title:** TCGA-24 Cancer Type Samples RNA-seq Counts  
**Source:** Gene Expression Omnibus (GEO) / The Cancer Genome Atlas (TCGA)  
**Publication:** Multiple TCGA consortium publications  
**Data Type:** Pre-processed RNA-seq counts (FeatureCounts)

### Sample Composition

| Group | Count | Tissue Type | TCGA Code |
|-------|-------|-------------|-----------|
| Tumor | 1,119 | Breast cancer tissue | BRCA-01 |
| Normal | 113 | Adjacent normal breast tissue | BRCA-11 |
| **Total** | **1,232** | - | - |

### Sample ID Format

**Tumor:** `TCGA-XX-XXXX-01A-11R-XXXX-07`
- Position 13-14: **01** = primary tumor
- Position 15-16: **11** = DNA

**Normal:** `TCGA-XX-XXXX-11A-21R-XXXX-07`
- Position 13-14: **11** = solid tissue normal
- Position 15-16: **21** = DNA

---

## Data Processing

### Step 1: Data Loading

**Input Files:**
- `GSM1536837_06_01_15_TCGA_24.tumor_Rsubread_FeatureCounts.txt.gz`
  - Matrix: genes × samples
  - Rows: 23,368 genes
  - Columns: 9,264 tumor samples (all cancer types)

- `GSM1697009_06_01_15_TCGA_24.normal_Rsubread_FeatureCounts.txt.gz`
  - Matrix: genes × samples
  - Rows: 23,368 genes
  - Columns: 741 normal samples (all cancer types)

- Cancer type label files:
  - `GSE62944_06_01_15_TCGA_24_CancerType_Samples.txt.gz`
  - `GSE62944_06_01_15_TCGA_24_Normal_CancerType_Samples.txt.gz`

### Step 2: Sample Filtering

**Goal:** Extract only breast cancer (BRCA) samples

**Method:**
1. Load cancer-type labels from metadata files
2. Identify samples labeled "BRCA"
3. Filter counts matrices to include only BRCA samples
4. Result: 1,119 tumor + 113 normal samples

**Code:**
```python
# Load labels
tumor_labels = pd.read_csv("GSE62944_06_01_15_TCGA_24_CancerType_Samples.txt.gz", 
                           sep="\t", header=None, names=["sample", "cancer_type"])

# Filter to BRCA
brca_tumor_ids = set(tumor_labels[tumor_labels["cancer_type"] == "BRCA"]["sample"])
```

### Step 3: Matrix Transposition

**Initial format:** genes (rows) × samples (columns)  
**Required format for filtering:** samples (rows) × genes (columns)

**Process:**
1. Transpose tumor counts matrix: (23368 × 9264) → (9264 × 23368)
2. Transpose normal counts matrix: (23368 × 741) → (741 × 23368)
3. Filter by sample ID
4. Combine tumor + normal: (1232 × 23368)
5. Transpose back: (23368 × 1232) for DESeq2

### Step 4: Final Output Format

**brca_counts.csv:**
- Rows: 23,368 genes (gene IDs)
- Columns: 1,232 samples (sample IDs)
- Values: Integer read counts

**brca_metadata.csv:**
- Rows: 1,232 samples
- Columns: condition (tumor or normal)

---

## Statistical Methods

### Pre-filtering

**Rationale:** Genes with very low expression contain mostly noise and no biological signal.

**Method:**
```
Keep gene if: number of samples with ≥10 counts ≥ 10
```

**Rationale for threshold:**
- 10 counts = minimum reliable sequencing depth
- 10 samples = minimum for assessing variation
- Filters ~5,000 lowly expressed genes
- Reduces computational burden without losing signal

**Result:** 23,368 → ~18,641 genes

### Normalization: Median-of-Ratios

**Problem:** Samples have different sequencing depths (read counts)
- Sample A: 50 million reads
- Sample B: 30 million reads
- Raw counts are not directly comparable

**DESeq2 Solution: Median-of-Ratios**

1. **Calculate geometric mean** of each gene across all samples:
```
GM_i = (count_i,1 × count_i,2 × ... × count_i,n)^(1/n)
```

2. **Calculate ratio** of each sample to geometric mean:
```
ratio_i,j = count_i,j / GM_i
```

3. **Get normalization factor** as median ratio per sample:
```
SF_j = median(ratio_i,j)
```

4. **Normalize counts**:
```
normalized_count_i,j = count_i,j / SF_j
```

**Why this works:**
- Accounts for sequencing depth differences
- Robust to highly expressed genes (unlike simple library size normalization)
- Assumes most genes are NOT differentially expressed
- Doesn't assume symmetric fold-changes

### Statistical Model: Negative Binomial GLM

**Count Data Properties:**
- Gene expression counts are integers (overdispersed)
- Not normally distributed → can't use t-test
- Variance often larger than mean → not Poisson

**Solution: Negative Binomial Distribution**

**Dispersion Estimation:**

For each gene, estimate dispersion (α) that accounts for mean-variance relationship:

```
Variance = μ + α·μ²
```

Where:
- μ = mean expression
- α = gene-specific dispersion
- α·μ² = overdispersion

**Shrinkage estimation:**
- Initial per-gene dispersion estimates are noisy
- DESeq2 uses empirical Bayes to shrink estimates toward trend
- Especially important for genes with few replicates

### Hypothesis Testing: Wald Test

**Design Formula:** `~ condition`

**Model:**
```
log₂(E[count]) = intercept + β·condition
```

**For each gene:**
1. Fit negative binomial GLM with condition variable
2. Test: H₀: β = 0 (no difference between conditions)
3. Test statistic: Wald test
4. Distribution: Normal approximation (n=1232 is large)

**Output per gene:**
- **log2FoldChange:** β value (log₂ ratio of tumor/normal)
- **stat:** Z-score from Wald test
- **pvalue:** Two-tailed p-value

### Multiple Testing Correction

**Problem:** Testing 18,641 genes
- If α = 0.05, expect ~932 false positives just by chance
- Need to account for multiple testing

**Method: Benjamini-Hochberg FDR Control**

1. **Order p-values** from smallest to largest
2. **Calculate adjusted p-value** for each gene:
```
padj_i = min(pvalue_i × m / rank_i, 1)
```
Where m = number of genes tested

3. **Threshold:** padj < 0.05
- Means: 5% of significant genes are expected false positives
- Much more powerful than Bonferroni while controlling false discovery rate

**Why FDR instead of Bonferroni:**
- Bonferroni (FWER): P(≥1 false positive) < 0.05 → too conservative
- FDR: E(# false positives / # total positives) < 0.05 → better for discovery

---

## Quality Control

### 1. Dispersion Plot

**What it shows:** Relationship between mean expression and variance

**Interpretation:**
- **Points:** Per-gene dispersion estimates
- **Red curve:** Fitted dispersion trend
- **Blue dots:** Shrinkage-adjusted estimates

**Good QC:**
- Estimates cluster along trend line
- Helps assess whether data fits negative binomial assumption
- Excessive scatter → possible batch effects or outliers

### 2. MA Plot (M vs A)

**M (log₂ fold change):**
```
M = log₂(tumor expression) - log₂(normal expression)
```

**A (log₂ average expression):**
```
A = [log₂(tumor expression) + log₂(normal expression)] / 2
```

**Interpretation:**
- **X-axis:** log₂(average expression) — "brightness"
- **Y-axis:** log₂(fold change) — "redness"
- **Red points:** Significant genes (padj < 0.05)
- **Loess curve:** Should be flat near 0 (good normalization)

**What it checks:**
- Even distribution of fold-changes across expression range
- No systematic bias in highly vs lowly expressed genes
- Validates normalization (no trend = good)

### 3. Volcano Plot

**Construction:**
```
X-axis: log₂(fold change)
Y-axis: -log₁₀(adjusted p-value)
```

**Interpretation:**
- **Vertical line at FC=0:** No change line
- **Horizontal line at p=0.05:** Significance threshold
- **Red points:** Significant genes
- **Top-left:** Downregulated (low expression in tumor)
- **Top-right:** Upregulated (high expression in tumor)

**What it shows:**
- Magnitude vs significance tradeoff
- Outliers (interesting genes)
- Overall number of significant genes

### 4. PCA Plot

**What is PCA:**
- Reduces 23,368 dimensions to 2
- Finds directions of maximum variance
- Each point = one sample
- Distance ≈ gene expression difference

**Interpretation:**
- **Separation:** Tumor and normal samples separate → strong signal
- **Clustering:** Samples within group cluster together → batch effects minimal
- **Outliers:** Points far from group → investigate (might be batch artifact)

**Good PCA:**
- Clear tumor vs normal separation
- Tight clusters within groups
- No obvious batch artifacts

### 5. Heatmap of Top DE Genes

**Construction:**
1. Take top 50 significantly DE genes
2. Extract rlog-transformed counts
3. Cluster genes and samples by similarity
4. Color by normalized expression (blue=low, red=high)

**Interpretation:**
- **Row clustering:** Groups co-expressed genes
- **Column clustering:** Groups similar samples
- **Patterns:** Should see tumor samples group together, normal separately
- **Color intensity:** Validates strong signal genes

---

## Visualization Techniques

### Transformation for Visualization

**Why transform?**
- Raw counts have right-skewed distribution
- Larger values have more noise (heteroscedasticity)
- Need to stabilize variance

**rlog Transformation (regularized log):**
```
rlog(count) = log₂(count + pseudocount)
```

**Where pseudocount is adjusted based on:**
- Average expression level
- Dispersion estimate
- Sample size

**VST (Variance Stabilizing Transformation):**
- Similar goal to rlog
- Faster computation for large datasets
- Used for PCA plot

### Heatmap Clustering

**Distance metric:** Pearson correlation
- Measures co-expression patterns
- Robust to overall expression level differences

**Clustering method:** Default (usually complete-linkage)
- Groups samples with most similar gene expression

**Scaling:** By row (gene)
- Standardizes each gene (mean=0, SD=1)
- Allows visual comparison across genes with different ranges

---

## Interpretation Framework

### Significant Gene Definition

**Criterion:** padj < 0.05 AND |log2FC| > 1

Breaking it down:
- **padj < 0.05:** Gene expression differs significantly between tumor and normal (with FDR control)
- **|log2FC| > 1:** At least 2-fold change in expression (biologically meaningful)

### Fold-Change Categories

| log2FC | FC | Direction | Meaning |
|--------|----|-----------|----|
| -3 | 0.125 | Down 8× | Very downregulated in tumor |
| -1 | 0.5 | Down 2× | Downregulated in tumor |
| 0 | 1 | No change | Not different |
| +1 | 2 | Up 2× | Upregulated in tumor |
| +3 | 8 | Up 8× | Very upregulated in tumor |

### Biological Interpretation

**Upregulated genes in tumor:**
- May be oncogenic (promote cancer growth)
- Potential therapeutic targets
- Prognostic markers

**Downregulated genes in tumor:**
- May be tumor suppressors
- Lost in transformation process
- Potential restoration targets

---

## References

1. Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12):550.

2. Anders S, Huber W (2010). Differential expression analysis for sequence count data. *Genome Biology*, 11:R106.

3. Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B*, 57(1):289-300.

4. Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology*, 11:R25.

5. The Cancer Genome Atlas Research Network (2012). Comprehensive molecular characterization of human colon and rectal cancer. *Nature*, 487:330-337.

---

**Document Version:** 1.0  
**Last Updated:** May 2026
