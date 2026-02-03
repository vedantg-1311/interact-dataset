# scripts/test_load.py
# this script is used to test the io_pdb loading functionality
from interaction_dataset.io_pdb import load_atoms_table, LoadOptions # this import is poosible after adding __init__.py files to src and src/interaction_dataset.

atoms_df, meta = load_atoms_table(
    "/home/michael/storage/Vedant/Interact/pdb_complexes/15C8.cif",
    options=LoadOptions(model_index=0, keep_hydrogens=True, altloc_policy="occupancy"),
)

print(meta)
print(atoms_df.head())
print("n_atoms:", len(atoms_df))
print("chains:", sorted(atoms_df["chain_id"].unique().tolist()))
print("elements:", atoms_df["element"].value_counts().head(10)) 