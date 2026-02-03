
from interaction_dataset.convert import cif_to_pdb

# scripts/test_getcontacts.py
from pathlib import Path
import pandas as pd

from interaction_dataset.typers_getcontacts import (
    GetContactsOptions,
    run_getcontacts,
    parse_getcontacts_tsv,
)

# IMPORTANT: getcontacts expects PDB most reliably.
# Use the same PDB for topology + trajectory for a single frame case.
# STRUCT= Path("/home/michael/storage/Vedant/Interact/pdb_complexes/15C8.pdb")  # make sure this exists
STRUCT = cif_to_pdb("/home/michael/storage/Vedant/Interact/pdb_complexes/15C8.cif", "data/processed/TEST1/tmp.pdb")
OUT = Path("data/processed/TEST1/getcontacts")
OUT.mkdir(parents=True, exist_ok=True)

opts = GetContactsOptions(
    executable="get_dynamic_contacts.py",
    itypes=("hb", "sb", "vdw", "ps", "pc", "ts"),
    cores=6,
    distout=True,
    verbose=True,
)

# chain H vs chain L proteins
sele = "(chain H) and protein"
sele2 = "(chain L) and protein"

tsv = run_getcontacts(
    topology_path=STRUCT,
    trajectory_path=STRUCT,
    out_file=OUT / "getcontacts.tsv",
    sele=sele,
    sele2=sele2,
    options=opts,
)

typed = parse_getcontacts_tsv(tsv)

print("TSV:", tsv)
print("typed edges:", typed.shape)
print(typed["label"].value_counts(dropna=False).head(20))
print(typed.head(20))

typed.to_parquet("data/processed/TEST1/typed_edges_getcontacts.parquet", index=False)


from interaction_dataset.map_ids import add_atom_ids_to_typed_edges

atoms = pd.read_parquet("data/processed/TEST1/atoms.parquet")

typed2 = add_atom_ids_to_typed_edges(atoms, typed, require_full_match=True)

print("Mapped typed edges:", typed2.shape)
print(typed2[["atom_i","atom_j","label","source_detail","dist"]].head(10))

typed2.to_parquet("data/processed/TEST1/typed_edges_getcontacts_atomids.parquet", index=False)
