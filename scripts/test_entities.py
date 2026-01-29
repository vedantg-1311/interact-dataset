# scripts/test_entities.py
from interaction_dataset.io_pdb import load_atoms_table, LoadOptions
from interaction_dataset.entities import EntitySpec, assign_entities, summarize_entities

atoms_df, meta = load_atoms_table(
    "/home/michael/storage/Vedant/Interact/pdb_complexes/15C8.cif",
    options=LoadOptions(model_index=0, keep_hydrogens=True, altloc_policy="occupancy"),
)

# Replace with the chains you want for A and B
spec = EntitySpec(chains_a=("H",), chains_b=("L",))

atoms_df2 = assign_entities(atoms_df, spec)
print(meta)
print(summarize_entities(atoms_df2))
print(atoms_df2.head())