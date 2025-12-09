import os
import scanpy as sc
import pandas as pd
import gzip

DATA_DIR = "/Users/simonbaumgart/Antigravity/single_cell/data"

def inspect_file(filepath):
    print(f"\nScanning: {filepath}")
    file_size = os.path.getsize(filepath) / (1024 * 1024)
    print(f"Size: {file_size:.2f} MB")
    
    try:
        # peek at the first line to guess delimiter
        delimiter = ','
        with gzip.open(filepath, 'rt') as f:
            header = f.readline().strip()
            # first_line = f.readline().strip()
        
        if '\t' in header:
            delimiter = '\t'
        elif ' ' in header: 
             # fallback check if comma doesn't look right (simple heuristic)
             if len(header.split(' ')) > len(header.split(',')):
                 delimiter = ' '
        
        delimiter_name = 'tab' if delimiter == '\t' else 'comma'
        print(f"Detected delimiter: '{delimiter_name}'")
        
        # Try loading as AnnData (expecting genes x cells or cells x genes)
        # Using scanpy read_text is usually safest for these text matrices
        try:
            sample_adata = sc.read_text(filepath, delimiter=delimiter, first_column_names=True)
            adata = sample_adata
            print(f"Loaded as AnnData: {adata.shape} (n_obs x n_vars)")
            
            # Check if we need to transpose (usually genes are rows in GEO count matrices, cells are cols)
            # Standard AnnData is cells x genes.
            # If n_obs (rows) is much larger than n_vars (cols) and n_vars is typical gene count (20k-30k), it's probably correct.
            # If n_obs is 20k-60k (genes) and n_vars is small/large (cells), we might need transpose.
            # But wait, sc.read_text reads rows as observations.
            # If file is Genes x Cells, then n_obs = Genes.
            
            if adata.n_obs > 10000 and adata.n_obs < 60000 and adata.n_vars > 100:
                # Likely genes x cells, transpose
                print("Likely genes x cells (Genes in rows). Transposing to Cells x Genes...")
                adata = adata.T
                print(f"New shape: {adata.shape}")
                
            print(f"n_obs (Cells): {adata.n_obs}")
            print(f"n_vars (Genes): {adata.n_vars}")
            
        except Exception as e:
            print(f"Could not load as AnnData: {e}")
            print("Attempting to load as pandas DataFrame...")
            df = pd.read_csv(filepath, sep=delimiter, index_col=0)
            print(f"Loaded as DataFrame: {df.shape}")
            
    except Exception as e:
        print(f"Error inspecting file: {e}")

def main():
    if not os.path.exists(DATA_DIR):
        print("Data directory not found.")
        return

    for root, dirs, files in os.walk(DATA_DIR):
        for file in files:
            if file.endswith("txt.gz") or file.endswith("csv.gz") or file.endswith("tsv.gz"):
                inspect_file(os.path.join(root, file))

if __name__ == "__main__":
    main()
