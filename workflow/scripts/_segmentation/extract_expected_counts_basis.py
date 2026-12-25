"""Write the expected counts (cells x genes) of a BASIS result as a table: python extract_expected_counts_basis.py SEG.zarr OUT.parquet"""

import sys

from basis.pp import load_zarr

adata = load_zarr(sys.argv[1])["probabilistic_adata"]
counts = adata.to_df().reset_index(drop=True)
counts["cell_id"] = adata.obs_names
counts.to_parquet(sys.argv[2])
