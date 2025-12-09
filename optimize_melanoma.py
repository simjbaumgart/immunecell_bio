import os
import scanpy as sc
import pandas as pd
import gzip
import matplotlib.pyplot as plt

DATA_DIR = "/Users/simonbaumgart/Antigravity/single_cell/data"
RESULTS_DIR = "/Users/simonbaumgart/Antigravity/single_cell/results"
PLOTS_DIR = os.path.join(RESULTS_DIR, "plots")

os.makedirs(PLOTS_DIR, exist_ok=True)
sc.settings.figdir = PLOTS_DIR
sc.settings.verbosity = 3

def load_and_preprocess_melanoma():
    filepath = os.path.join(DATA_DIR, "GSE224941/GSE224941_Melanoma.cnt.txt.gz")
    print(f"Loading {filepath}...")
    
    # Detecting delimiter
    try:
        delimiter = ','
        with gzip.open(filepath, 'rt') as f:
            header = f.readline().strip()
            
        if '\t' in header:
            delimiter = '\t'
        elif ' ' in header and len(header.split(' ')) > len(header.split(',')):
             delimiter = ' '
             
        delimiter_name = 'tab' if delimiter == '\t' else 'comma' if delimiter == ',' else 'space'
        print(f"Detected delimiter: '{delimiter_name}'")
        adata = sc.read_text(filepath, delimiter=delimiter, first_column_names=True)
    except Exception as e:
        print(f"Error reading file: {e}")
        return None
    
    # Transposition check
    common_genes = {'GAPDH', 'ACTB', 'MALAT1', 'MT-CO1', 'TP53', 'TNF', 'IL6'}
    row_names = set(adata.obs_names)
    matches = common_genes.intersection(row_names)
    
    if len(matches) >= 1:
         print(f"Detected common genes in rows ({matches}). Transposing...")
         adata = adata.T
         
    adata.var_names_make_unique()
    
    # Preprocessing
    adata.var['mt'] = adata.var_names.str.startswith(('MT-', 'mt-'))
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    adata = adata[adata.obs.pct_counts_mt < 20, :]
    
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    sc.tl.pca(adata, svd_solver='arpack', n_comps=50)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    sc.tl.umap(adata)
    
    return adata

def run_resolutions(adata, resolutions=[0.3, 0.5, 0.7, 1.0]):
    print("Running Leiden resolution sweep...")
    for res in resolutions:
        key = f"leiden_{res}"
        print(f"Clustering with resolution={res}")
        try:
            sc.tl.leiden(adata, resolution=res, key_added=key)
            sc.pl.umap(adata, color=[key], title=f"Leiden Res {res}", show=False, save=f"_Melanoma_res_{res}.png") 
            n_clusters = adata.obs[key].nunique()
            print(f"Resolution {res} -> {n_clusters} clusters")
        except Exception as e:
            print(f"Failed res {res}: {e}")
            
    return adata

def run_downstream_analysis(adata, resolution=0.5):
    print(f"\nRunning downstream analysis for selected resolution: {resolution}")
    cluster_key = f"leiden_{resolution}"
    
    # 1. Markers
    sc.tl.rank_genes_groups(adata, cluster_key, method='wilcoxon')
    sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, show=False, save=f"_Melanoma_res_{resolution}_dotplot.png")
    
    # Save CSV
    result = adata.uns['rank_genes_groups']
    groups = result['names'].dtype.names
    markers_df = pd.DataFrame()
    for group in groups:
         markers_df[f"Cluster_{group}_Gene"] = result['names'][group]
         markers_df[f"Cluster_{group}_LogFC"] = result['logfoldchanges'][group]
         markers_df[f"Cluster_{group}_padj"] = result['pvals_adj'][group]
    
    csv_path = os.path.join(RESULTS_DIR, f"Melanoma_res_{resolution}_markers.csv")
    markers_df.head(50).to_csv(csv_path, index=False)
    print(f"Saved markers to {csv_path}")

    # 2. CellTypist
    try:
        import celltypist
        from celltypist import models
        model = models.Model.load(model = 'Immune_All_Low.pkl')
        predictions = celltypist.annotate(adata, model = model, majority_voting = True)
        adata.obs['cell_type_per_cell'] = predictions.predicted_labels['majority_voting']
        
        sc.pl.umap(adata, color=['cell_type_per_cell'], show=False, save=f"_Melanoma_celltypist_res_{resolution}_per_cell.png")
        
        # --- Cluster-Level Annotation (Majority Vote) ---
        # For each cluster in leiden_{resolution}, find the most common cell_type_per_cell
        cluster_map = {}
        for cluster in adata.obs[cluster_key].unique():
             subset = adata.obs[adata.obs[cluster_key] == cluster]
             # Get top label
             top_label = subset['cell_type_per_cell'].mode()[0]
             # Calculate confidence (fraction of cells with this label)
             conf = (subset['cell_type_per_cell'] == top_label).mean()
             cluster_map[cluster] = f"{top_label}" # ({conf:.0%}) can simplify plots if removed
             print(f"Cluster {cluster} -> {top_label} ({conf:.1%})")
             
        # Map back to create a new observation column
        adata.obs['cluster_annotation'] = adata.obs[cluster_key].map(cluster_map)
        
        sc.pl.umap(adata, color=['cluster_annotation'], title=f"Melanoma Clusters (Res {resolution}) Annotated", show=False, save=f"_Melanoma_res_{resolution}_annotated.png")

        # Save cluster identities CSV
        identities_df = pd.DataFrame.from_dict(cluster_map, orient='index', columns=['Predicted_Cell_Type'])
        identities_df.index.name = 'Cluster'
        identities_path = os.path.join(RESULTS_DIR, f"Melanoma_res_{resolution}_cluster_annotation_map.csv")
        identities_df.to_csv(identities_path)
        print(f"Saved cluster annotation map to {identities_path}")
        
    except Exception as e:
        print(f"CellTypist failed: {e}")

    # Save processed AnnData
    h5ad_path = os.path.join(RESULTS_DIR, "Melanoma_processed.h5ad")
    adata.write(h5ad_path)
    print(f"Saved processed data to {h5ad_path}")

def main():
    adata = load_and_preprocess_melanoma()
    
    # Run sweep
    resolutions = [0.2, 0.4, 0.6, 0.8, 1.0]
    adata = run_resolutions(adata, resolutions)
    
    # Pick 0.4 as best candidate for "one color per blob" (typically < 1.0 for these datasets)
    best_res = 0.4
    run_downstream_analysis(adata, resolution=best_res)

if __name__ == "__main__":
    main()
