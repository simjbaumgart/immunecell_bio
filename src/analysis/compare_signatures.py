import scanpy as sc
import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt
import seaborn as sns
from load_dc_verse import load_dc_verse_data

def get_idc2_signature():
    """
    Returns the list of genes defining the Asgard iDC2 signature.
    Source: Asgard/Pereira Lab, Immunity 2025.
    """
    signature_path = os.path.join(os.path.dirname(__file__), 'iDC2_signature.txt')
    if not os.path.exists(signature_path):
        print(f"WARNING: Signature file not found at {signature_path}")
        return []
        
    with open(signature_path, 'r') as f:
        # Read lines, strip whitespace, ignore comments
        idc2_genes = [line.strip() for line in f if line.strip() and not line.startswith('#')]
    
    if "GENE_A" in idc2_genes:
        print("WARNING: Using placeholder iDC2 signature. Results will be meaningless.")
        
    return idc2_genes

def get_cd207_signature(adata):
    """
    Returns the CD207+ DC signature derived from the 'CD207 DC' cluster.
    """
    # Identify the correct cluster column
    cluster_col = None
    target_cluster = 'CD207 DC'
    
    # Check likely columns
    candidates = ['ident', 'Mega.Clusters', 'DC.Phenograph.Clusters', 'CellType']
    for col in adata.obs.columns:
        if col in candidates or 'cluster' in col.lower() or 'type' in col.lower():
            if target_cluster in adata.obs[col].astype(str).values:
                cluster_col = col
                break
                
    if cluster_col:
        print(f"Deriving CD207+ DC signature from '{target_cluster}' in column '{cluster_col}'...")
        try:
            # Rank genes
            sc.tl.rank_genes_groups(adata, cluster_col, groups=[target_cluster], method='t-test', use_raw=False)
            # Get top 30 genes
            top_genes = sc.get.rank_genes_groups_df(adata, group=target_cluster).head(30)['names'].tolist()
            print(f"Top 5 CD207 DC markers: {top_genes[:5]}")
            return top_genes
        except Exception as e:
            print(f"Error deriving signature: {e}")
            return ["CD207", "CD1C"] # Fallback
    else:
        print(f"WARNING: Cluster '{target_cluster}' not found in any likely column. Using fallback.")
        return ["CD207", "CD1C"]

def compare_signatures():
    # 1. Load Data
    adata = load_dc_verse_data()
    if adata is None:
        return

    # 2. Get Signatures
    idc2_sig = get_idc2_signature()
    cd207_sig = get_cd207_signature(adata)
    
    # 3. Score Cells
    print("Scoring cells for iDC2 signature...")
    sc.tl.score_genes(adata, idc2_sig, score_name='score_iDC2')
    
    print("Scoring cells for CD207+ DC signature...")
    sc.tl.score_genes(adata, cd207_sig, score_name='score_CD207')
    
    # 4. Correlation Analysis
    scores = adata.obs[['score_iDC2', 'score_CD207']]
    correlation = scores.corr().iloc[0, 1]
    
    print(f"\nCorrelation between iDC2 and CD207+ signatures: {correlation:.4f}")
    
    # 5. Visualizations
    output_dir = "results/dc_verse_comparison"
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    # Scatter plot
    plt.figure(figsize=(6, 6))
    sns.scatterplot(data=scores, x='score_iDC2', y='score_CD207', s=10, alpha=0.5)
    plt.title(f"Signature Correlation: {correlation:.2f}")
    plt.xlabel("iDC2 Signature Score")
    plt.ylabel("CD207+ DC Signature Score")
    plt.savefig(f"{output_dir}/signature_correlation.png")
    plt.close()
    
    # UMAP (if embeddings exist)
    if 'X_umap' in adata.obsm:
        sc.pl.umap(adata, color=['score_iDC2', 'score_CD207'], save="_signatures.png", show=False)
        # Scanpy saves to 'figures/' by default usually, handle path if needed
        
    # 6. Conclusion
    print("\n--- CONCLUSION ---")
    if correlation > 0.5:
        print("RESULT: High positive correlation.")
        print("INTERPRETATION: Asgard's iDC2s likely overlap with the tumor-associated CD207+ state.")
        print("RISK: High. The engineered cells might mimic the 'bad' corrupted state.")
    elif correlation < 0.2:
        print("RESULT: Low/No correlation.")
        print("INTERPRETATION: Asgard's iDC2s are transcriptomically distinct from the CD207+ state.")
        print("BENEFIT: High. Supports claim that engineered DCs resist tumor-induced corruption.")
    else:
        print("RESULT: Moderate correlation.")
        print("INTERPRETATION: Ambiguous. Further sub-clustering or pathway analysis required.")

if __name__ == "__main__":
    compare_signatures()
