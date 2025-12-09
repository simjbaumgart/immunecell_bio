# Immune Cell Reprogramming Analysis

This project performs single-cell RNA-seq analysis on datasets related to dendritic cell (DC) reprogramming and cancer immunotherapy. The goal was to reproduce findings from key publications and optimize clustering/annotation pipelines for identifying immune cell populations in melanoma.

## Publications Analyzed
1.  **Zimmermannova O, et al.** (Science Immunology 2023) - *Restoring Tumor Immunogenicity with Dendritic Cell Reprogramming.*
    *   **GSE224941**: Analyzed Melanoma, Lung, Breast, and Bladder carcinoma datasets.
2.  **Rosa FF, et al.** (Science Immunology 2022) - *Single cell transcriptional profiling...*
    *   **GSE162650**: Analyzed reprogrammed HDF and HEF cells.

## Key Results: Melanoma Analysis

We focused on optimizing the analysis of the Zimmermannova **Melanoma** dataset to identify distinct immune cell clusters.

### 1. Clustering Optimization
We performed a resolution sweep and identified **Resolution 0.4** as optimal, yielding 17 distinct clusters that align well with visual separation in UMAP space.

![Leiden Clusters](assets/umap_Melanoma_res_0.4.png)

### 2. Automated Cell Type Annotation
> [!NOTE]
> **Work in Progress**: Automated cell type annotation needs improvement to call clusters more granularly. Currently, we use a consensus approach.

We used **CellTypist** (Immune_All_Low model) to annotate cell types. To ensure robust cluster definitions, we applied a **Majority Voting** strategy:
*   Predicted cell type for every individual cell.
*   Assigned the most frequent label to the entire Leiden cluster.

**Annotated UMAP (Cluster-Level Consensus):**
![Annotated Clusters](assets/umap_Melanoma_res_0.4_annotated.png)

**Per-Cell Predictions (Raw):**
![Per Cell Predictions](assets/umap_Melanoma_celltypist_res_0.4_per_cell.png)

### 3. Marker Genes
We identified marker genes for each cluster using the Wilcoxon rank-sum test. The dotplot below shows the top 5 markers for the annotated clusters.

![Marker Genes](assets/dotplot__Melanoma_res_0.4_dotplot.png)

## Repository Structure

*   `analyze_sc_data.py`: Main script for standard QC, normalization, and clustering of all datasets. Includes "Genes vs Cells" axes correction logic.
*   `optimize_melanoma.py`: Specialized script for the Melanoma dataset. Performs resolution sweeping and Cluster-Based CellTypist annotation.
*   `download_datasets.sh`: Utility to fetch data from GEO.
*   `assets/`: Figures used in this README.
*   `results/`: (Not tracked) Contains full output plots and CSVs.

## Usage

1.  **Install dependencies**: `scanpy`, `celltypist`, `leidenalg`, `pandas`, `matplotlib`.
2.  **Download Data**: Run `./download_datasets.sh`.
3.  **Run Analysis**:
    *   General analysis: `python analyze_sc_data.py`
    *   Melanoma deep-dive: `python optimize_melanoma.py`

## Author
Analyzed by **Antigravity** (Google DeepMind) in collaboration with **Simon Baumgart**.
