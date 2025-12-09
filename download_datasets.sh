#!/bin/bash

# Base data directory
DATA_DIR="/Users/simonbaumgart/Antigravity/single_cell/data"
mkdir -p "$DATA_DIR"

# Function to download files
download_file() {
    url="$1"
    dir="$2"
    mkdir -p "$dir"
    echo "Downloading $url to $dir"
    cd "$dir" && curl -O "$url"
}

# 1. Ascic E, et al. Science 2024 (GSE255385 - Mouse)
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255385/suppl/GSE255385_cd4.data.counts.txt.gz" "$DATA_DIR/GSE255385"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255385/suppl/GSE255385_cd8.data.counts.txt.gz" "$DATA_DIR/GSE255385"

# 2. Ascic E, et al. Science 2024 (GSE255536 - Human Spheroid)
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255536/suppl/GSE255536_2d.data.counts.txt.gz" "$DATA_DIR/GSE255536"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255536/suppl/GSE255536_3d.data.counts.txt.gz" "$DATA_DIR/GSE255536"

# 3. Zimmermannova O, et al. Science Immunology 2023 (GSE224941 - Human scRNA-seq)
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224941/suppl/GSE224941_Bladder.carcinoma.cnt.txt.gz" "$DATA_DIR/GSE224941"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224941/suppl/GSE224941_Breast.carcinoma.cnt.txt.gz" "$DATA_DIR/GSE224941"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224941/suppl/GSE224941_Lung.carcinoma.cnt.txt.gz" "$DATA_DIR/GSE224941"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224941/suppl/GSE224941_Melanoma.cnt.txt.gz" "$DATA_DIR/GSE224941"

# 4. Rosa FF, et al. Science Immunology 2022 (GSE162650)
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162650/suppl/GSE162650_hdf_idc_cdc1_counts.txt.gz" "$DATA_DIR/GSE162650"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162650/suppl/GSE162650_hef_all_counts.txt.gz" "$DATA_DIR/GSE162650"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162650/suppl/GSE162650_hef_idc_cdc1_counts.txt.gz" "$DATA_DIR/GSE162650"

# 5. Rosa F & Pires CF et al. Science Immunology 2018 (GSE103618)
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE103nnn/GSE103618/suppl/GSE103618_SC_iDC_census.counts.txt.gz" "$DATA_DIR/GSE103618"
download_file "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE103nnn/GSE103618/suppl/GSE103618_bulk_iDC_elysium.genes.txt.gz" "$DATA_DIR/GSE103618"

echo "All downloads complete."
