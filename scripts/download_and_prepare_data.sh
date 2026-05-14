#!/bin/bash
# Download TCGA data from GEO

echo "Downloading TCGA breast cancer data..."
cd data/raw

# Download the files
wget https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE62944&format=file -O GSE62944_RAW.tar.gz

# Extract
tar -xzf GSE62944_RAW.tar.gz

echo "Data downloaded! Now run: python scripts/prepare_brca.py"
