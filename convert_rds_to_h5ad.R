# Helper script to convert .rds (Seurat/SCE) to .h5ad (AnnData) using scEasy
# Usage: Rscript convert_rds_to_h5ad.R

# Install necessary packages if missing
options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("leiden", quietly = TRUE)) install.packages("leiden") # often needed by Seurat
if (!requireNamespace("reticulate", quietly = TRUE)) install.packages("reticulate")

# Install sceasy if missing
if (!requireNamespace("sceasy", quietly = TRUE)) {
  remotes::install_github("cellgeni/sceasy")
}

library(sceasy)
library(reticulate)
library(Seurat) # Load Seurat to handle the object

# Ensure python with anndata is available.
# We try to use the system python or install miniconda if needed.
# If reticulate doesn't find anndata, it might try to install it.
if (!py_module_available("anndata")) {
  message("Installing anndata python package...")
  py_install("anndata")
}

# Paths
input_file <- "data/mulder_et_al2025_natureimmun/Reference_mDC_Verse.rds"
output_file <- "data/mulder_et_al2025_natureimmun/DC_VERSE.h5ad"

message("Reading RDS file from: ", input_file)
obj <- readRDS(input_file)

message("Converting to AnnData using sceasy...")

# Determine format and convert
if (inherits(obj, "Seurat")) {
  convertFormat(obj, from="seurat", to="anndata", outFile=output_file)
} else if (inherits(obj, "SingleCellExperiment")) {
  convertFormat(obj, from="sce", to="anndata", outFile=output_file)
} else {
  stop("Unknown object class: ", class(obj))
}

message("Conversion complete: ", output_file)
