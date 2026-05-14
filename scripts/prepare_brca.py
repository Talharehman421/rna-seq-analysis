import pandas as pd
import gzip

RAW = "/mnt/c/Users/talha/Desktop/rna-seq-analysis/data/raw"
OUT_COUNTS = "/mnt/c/Users/talha/Desktop/rna-seq-analysis/data/processed/brca_counts.csv"
OUT_META   = "/mnt/c/Users/talha/Desktop/rna-seq-analysis/data/metadata/brca_metadata.csv"

# ── 1. Load cancer-type label files ──────────────────────────────────────────
print("Loading cancer type labels...")
tumor_labels = pd.read_csv(f"{RAW}/GSE62944_06_01_15_TCGA_24_CancerType_Samples.txt.gz",
                           sep="\t", header=None, names=["sample", "cancer_type"])
normal_labels = pd.read_csv(f"{RAW}/GSE62944_06_01_15_TCGA_24_Normal_CancerType_Samples.txt.gz",
                            sep="\t", header=None, names=["sample", "cancer_type"])

# ── 2. Filter BRCA samples ────────────────────────────────────────────────────
brca_tumor_ids  = set(tumor_labels[tumor_labels["cancer_type"] == "BRCA"]["sample"])
brca_normal_ids = set(normal_labels[normal_labels["cancer_type"] == "BRCA"]["sample"])

print(f"BRCA tumor samples:  {len(brca_tumor_ids)}")
print(f"BRCA normal samples: {len(brca_normal_ids)}")

# ── 3. Load counts matrices (samples as rows, genes as columns) ───────────────
print("Loading tumor counts (this may take a minute)...")
tumor_counts = pd.read_csv(
    f"{RAW}/GSE62944_RAW/GSM1536837_06_01_15_TCGA_24.tumor_Rsubread_FeatureCounts.txt.gz",
    sep="\t", index_col=0
)
# Current shape: genes x samples — transpose so samples are rows
tumor_counts = tumor_counts.T
print(f"Tumor matrix shape: {tumor_counts.shape}")

print("Loading normal counts...")
normal_counts = pd.read_csv(
    f"{RAW}/GSE62944_RAW/GSM1697009_06_01_15_TCGA_24.normal_Rsubread_FeatureCounts.txt.gz",
    sep="\t", index_col=0
)
normal_counts = normal_counts.T
print(f"Normal matrix shape: {normal_counts.shape}")

# ── 4. Filter to BRCA only ────────────────────────────────────────────────────
brca_tumor  = tumor_counts[tumor_counts.index.isin(brca_tumor_ids)]
brca_normal = normal_counts[normal_counts.index.isin(brca_normal_ids)]

print(f"BRCA tumor samples found in counts:  {len(brca_tumor)}")
print(f"BRCA normal samples found in counts: {len(brca_normal)}")

# ── 5. Combine and transpose back (genes x samples for DESeq2) ───────────────
combined = pd.concat([brca_tumor, brca_normal])
combined = combined.T  # back to genes x samples
print(f"Final counts matrix: {combined.shape[0]} genes x {combined.shape[1]} samples")

# ── 6. Build metadata ─────────────────────────────────────────────────────────
meta = pd.DataFrame({
    "sample":    combined.columns,
    "condition": ["tumor"  if s in brca_tumor_ids else "normal" for s in combined.columns]
})
meta = meta.set_index("sample")

# ── 7. Save ───────────────────────────────────────────────────────────────────
combined.to_csv(OUT_COUNTS)
meta.to_csv(OUT_META)

print(f"\nDone!")
print(f"Counts saved to: {OUT_COUNTS}")
print(f"Metadata saved to: {OUT_META}")
print(f"\nMetadata summary:")
print(meta["condition"].value_counts())
