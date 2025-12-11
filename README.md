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

### 3. LLM-Based Annotation (Gemini Experiment)

We explored using Google's **Gemini** models to annotate clusters based on their top marker genes. We compared the performance of `gemini-1.5-flash` against the newer `gemini-3-pro-preview`.

*   **Gemini 3 Pro** demonstrated superior biological reasoning, particularly for ambiguous or state-specific clusters.
*   **Example Comparison (Cluster 1)**:
    *   *Markers*: `SPP1`, `FABP4`, `AP1S1`
    *   **Gemini 1.5 Flash**: Annotated as "Plastic Melanoma Cells".
    *   **Gemini 3 Pro**: Correctly identified as **SPP1+ Tumor-Associated Macrophages (TAMs)**, aligning with the known role of *SPP1* and *FABP4* in macrophages.

**Annotation Datasets**:
*   [Gemini 3 Pro Annotations (CSV)](results/gemini_annotation_gemini_3_pro.csv)
*   [Gemini 1.5 Flash Annotations (CSV)](results/gemini_annotation_1.5_flash.csv)

### 4. Marker Genes
We identified marker genes for each cluster using the Wilcoxon rank-sum test. The dotplot below shows the top 5 markers for the annotated clusters.

![Marker Genes](assets/dotplot__Melanoma_res_0.4_dotplot.png)

### 5. DC-VERSE vs iDC2 Transcriptomic Analysis

We investigated whether **Asgard's engineered iDC2s** transcriptomically resemble the tumor-associated **CD207+ Dendritic Cell** state identified in the DC-VERSE dataset (Mulder et al. 2025). This was critical to determine if the engineered cells might be prone to corruption by the tumor microenvironment.

*   **Dataset:** Converted `Reference_mDC_Verse.rds` (Mulder et al.) to `.h5ad`, verifying recovery of all key signature genes (including *CD207* and *IRF4*).
*   **Signatures:**
    *   **iDC2:** Defined by Asgard/Pereira Lab (e.g., *IRF4*, *PRDM1*, *SPI1*).
    *   **CD207+ DC:** Derived from the "CD207 DC" cluster markers in the DC-VERSE dataset.
*   **Result**: The signatures showed a **Low Correlation (0.14)** across the dataset.

**Conclusion:** Asgard's iDC2s are transcriptomically **DISTINCT** from the CD207+ DC state, supporting the hypothesis that they resist tumor-induced corruption.

![iDC2 vs CD207 Signature UMAP](figures/umap_signatures.png)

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
