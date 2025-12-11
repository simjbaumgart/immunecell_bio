import scanpy as sc
import anndata as ad
import os
import sys

def load_dc_verse_data(file_path: str = None):
    """
    Loads the DC-VERSE dataset. 
    
    Args:
        file_path: Path to the .h5ad file containing the DC-VERSE data. 
                   If None, looks for a default path or raises an error.
                   
    Returns:
        AnnData object containing the dataset.
    """
    
    # Placeholder for default path if user drops file in 'data/'
    default_path = "data/mulder_et_al2025_natureimmun/DC_VERSE.h5ad" 
    
    target_path = file_path if file_path else default_path
    
    if not os.path.exists(target_path):
        print(f"ERROR: Dataset not found at {target_path}")
        print("Please ensure the .rds file has been converted to .h5ad using 'convert_rds_to_h5ad.R'.")
        return None

    print(f"Loading DC-VERSE dataset from {target_path}...")
    try:
        adata = sc.read_h5ad(target_path)
    except Exception as e:
        print(f"Error reading .h5ad file: {e}")
        return None
        
    # Basic Preprocessing / Quality Check
    # Ensure raw counts are available if needed, or normalized layers
    print("Dataset loaded successfully.")
    print(adata)
    
    # Check for expected annotations (e.g., 'cell_type' or 'cluster')
    # This might need adjustment based on the actual metadata columns in the published object
    if 'cell_type' not in adata.obs.columns:
        print("WARNING: 'cell_type' column not found in adata.obs. Check metadata.")
        
    return adata

if __name__ == "__main__":
    # Example usage
    # You can run this script to test loading the data once it is available.
    adata = load_dc_verse_data()
