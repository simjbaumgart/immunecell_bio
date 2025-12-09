import os
import scanpy as sc
import pandas as pd
import gzip
import matplotlib.pyplot as plt

DATA_DIR = "/Users/simonbaumgart/Antigravity/single_cell/data"
RESULTS_DIR = "/Users/simonbaumgart/Antigravity/single_cell/results"
PLOTS_DIR = os.path.join(RESULTS_DIR, "plots")

os.makedirs(PLOTS_DIR, exist_ok=True)

# Scanpy settings
sc.settings.figdir = PLOTS_DIR
sc.settings.verbosity = 3

def load_and_preprocess(filepath, sample_name):
    print(f"\nProcessing: {sample_name}")
    
    # 1. Load Data
    try:
        delimiter = ','
        with gzip.open(filepath, 'rt') as f:
            header = f.readline().strip()
        
        if '\t' in header:
            delimiter = '\t'
        elif ' ' in header and len(header.split(' ')) > len(header.split(',')):
             delimiter = ' '
        
        print(f"Loading {filepath} with delimiter '{delimiter}'...")
        adata = sc.read_text(filepath, delimiter=delimiter, first_column_names=True)
        
        # Robust Transposition Logic
        # Check if rows are genes by looking for common gene symbols
        common_genes = {'GAPDH', 'ACTB', 'MALAT1', 'MT-CO1', 'TP53', 'TNF', 'IL6'}
        # Check intersection with first 100 indices to be fast (or all if small)
        row_names = set(adata.obs_names)
        matches = common_genes.intersection(row_names)
        
        should_transpose = False
        
        if len(matches) >= 1:
             print(f"Detected common genes in rows ({matches}). Transposing to Cells x Genes...")
             should_transpose = True
        elif adata.n_obs > 10000 and adata.n_vars < 1000: 
             print("Too few variables, likely Genes x Cells. Transposing...")
             should_transpose = True
        elif adata.n_obs > adata.n_vars and adata.n_obs < 60000 and adata.n_vars > 100:
             print("Heuristic (Rows > Cols & Rows ~GeneCount). Transposing...")
             should_transpose = True
             
        if should_transpose:
             adata = adata.T

             
        # Ensure gene names are unique
        adata.var_names_make_unique()
        
    except Exception as e:
        print(f"Error loading {sample_name}: {e}")
        return None

    print(f"Initial shape: {adata.shape}")

    # 2. QC Calculation
    # Mitochondrial genes often start with "MT-" or "mt-"
    adata.var['mt'] = adata.var_names.str.startswith(('MT-', 'mt-'))
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

    # 3. Filtering
    print("Filtering...")
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    
    # Flexible MT filter (20% to be safe for cancer cells)
    msg = f"Cells before MT filter: {adata.n_obs}"
    adata = adata[adata.obs.pct_counts_mt < 20, :]
    print(f"{msg} -> After MT filter (<20%): {adata.n_obs}")

    if adata.n_obs == 0:
        print(f"Skipping {sample_name}: No cells passed QC.")
        return None

    # Plot QC (Optional - saving to file)
    sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts', 'pct_counts_mt'], 
                 jitter=0.4, multi_panel=True, show=False, save=f"_{sample_name}_qc.png")

    # 4. Normalization & Log Transformation
    print("Normalizing...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # 5. Feature Selection
    print("Identifying highly variable genes...")
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    
    # 6. Dimensionality Reduction
    print("Running PCA...")
    sc.tl.pca(adata, svd_solver='arpack')
    
    print("Computing Neighbors & UMAP...")
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    sc.tl.umap(adata)
    
    # 7. Clustering
    print("Clustering (Leiden)...")
    try:
        sc.tl.leiden(adata)
    except ImportError:
        print("Leiden not installed, trying Louvain...")
        try:
            sc.tl.louvain(adata)
        except:
             print("Clustering failed (missing libraries?), skipping clustering color.")
             adata.obs['leiden'] = '1'

    # 8. Plotting
    print("Saving UMAP...")
    color_group = ['leiden'] if 'leiden' in adata.obs else []
    if 'louvain' in adata.obs: color_group = ['louvain']
    
    sc.pl.umap(adata, color=color_group, show=False, save=f"_{sample_name}.png")
    
    # 9. Marker Genes
    print(f"Finding marker genes for {sample_name}...")
    cluster_key = 'leiden' if 'leiden' in adata.obs else 'louvain'
    
    if cluster_key in adata.obs:
        sc.tl.rank_genes_groups(adata, cluster_key, method='wilcoxon')
        sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False, show=False, save=f"_{sample_name}_markers.png")
        
        # Save top markers to CSV (Top 50)
        result = adata.uns['rank_genes_groups']
        groups = result['names'].dtype.names
        
        # Create a clearer DataFrame for CSV
        markers_df = pd.DataFrame()
        for group in groups:
             markers_df[f"Cluster_{group}_Gene"] = result['names'][group]
             markers_df[f"Cluster_{group}_LogFC"] = result['logfoldchanges'][group]
             markers_df[f"Cluster_{group}_padj"] = result['pvals_adj'][group]
             
        markers_csv = os.path.join(RESULTS_DIR, f"{sample_name}_markers.csv")
        markers_df.head(50).to_csv(markers_csv, index=False)
        print(f"Saved top 50 markers to {markers_csv}")
        
        # Dotplot for top 5 genes per cluster (easier to visualize)
        sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, show=False, save=f"_{sample_name}_dotplot.png")
    
    # 10. CellTypist Annotation
    print(f"Annotating cell types with CellTypist for {sample_name}...")
    try:
        import celltypist
        from celltypist import models
        
        # Use a model suitable for immune cells since these are DC reprogramming papers
        # "Immune_All_Low.pkl" is specific and comprehensive
        model = models.Model.load(model = 'Immune_All_Low.pkl')
        
        # celltypist requires raw counts if possible, or normalized.
        # Ideally we use raw counts. We logged data in adata.X.
        # Scanpy's raw attribute might be empty unless we set it.
        # But celltypist can handle normalized data if told so, or we can just pass adata.
        # "CellTypist requires the input data to be logarithmized" (from docs)
        # We already did log1p in step 4.
        
        predictions = celltypist.annotate(adata, model = model, majority_voting = True)
        
        # Convert to AnnData to easily plot (celltypist returns a result object)
        # We can integrate the result back into our adata
        adata.obs['cell_type'] = predictions.predicted_labels['majority_voting']
        
        print("Saving CellTypist UMAP...")
        sc.pl.umap(adata, color=['cell_type'], show=False, save=f"_{sample_name}_celltypist.png")
        
        # Also save cell counts per type
        counts_csv = os.path.join(RESULTS_DIR, f"{sample_name}_cell_counts.csv")
        adata.obs['cell_type'].value_counts().to_csv(counts_csv)

    except Exception as e:
        print(f"CellTypist failed for {sample_name}: {e}")

    return adata.shape

def main():
    datasets = [
        # Zimmermannova 2023
        ("Zimmermannova_Melanoma", os.path.join(DATA_DIR, "GSE224941/GSE224941_Melanoma.cnt.txt.gz")),
        ("Zimmermannova_Lung", os.path.join(DATA_DIR, "GSE224941/GSE224941_Lung.carcinoma.cnt.txt.gz")),
        ("Zimmermannova_Breast", os.path.join(DATA_DIR, "GSE224941/GSE224941_Breast.carcinoma.cnt.txt.gz")),
        ("Zimmermannova_Bladder", os.path.join(DATA_DIR, "GSE224941/GSE224941_Bladder.carcinoma.cnt.txt.gz")),
        
        # Rosa 2022
        ("Rosa2022_hdf", os.path.join(DATA_DIR, "GSE162650/GSE162650_hdf_idc_cdc1_counts.txt.gz")),
        ("Rosa2022_hef", os.path.join(DATA_DIR, "GSE162650/GSE162650_hef_idc_cdc1_counts.txt.gz")),
    ]

    summary = []
    
    for name, path in datasets:
        if os.path.exists(path):
            shape = load_and_preprocess(path, name)
            if shape:
                summary.append(f"{name}: {shape[0]} cells, {shape[1]} genes")
            else:
                summary.append(f"{name}: Processing Failed")
        else:
            print(f"File not found: {path}")
            summary.append(f"{name}: File Not Found")
            
    print("\n\nAnalysis Summary:")
    for line in summary:
        print(line)

if __name__ == "__main__":
    main()
