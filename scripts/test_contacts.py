# scripts/test_contacts.py
from interaction_dataset.io_pdb import load_atoms_table, LoadOptions
from interaction_dataset.entities import EntitySpec, assign_entities, summarize_entities
from interaction_dataset.contacts import ContactOptions, compute_contacts, summarize_contacts

STRUCT = "/home/michael/storage/Vedant/Interact/pdb_complexes/12E8.cif"   # change this
CHAINS_A = ("H",)                      # change this
CHAINS_B = ("L",)                      # change this (based on your earlier output)

atoms_df, meta = load_atoms_table(
    STRUCT,
    options=LoadOptions(model_index=0, keep_hydrogens=True, altloc_policy="occupancy"),
)

atoms_df = assign_entities(atoms_df, EntitySpec(chains_a=CHAINS_A, chains_b=CHAINS_B))

print("meta:", meta)
print("entity summary:", summarize_entities(atoms_df))

contacts_df = compute_contacts(
    atoms_df,
    ContactOptions(cutoff=4.5, include_elements=True, include_mapping=True),
)

print("contacts summary:", summarize_contacts(contacts_df))
print(contacts_df.head(10))
print("n_contacts:", len(contacts_df))