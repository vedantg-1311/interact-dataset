# scripts/qc_single.py
from __future__ import annotations

from pathlib import Path
import pandas as pd

from interaction_dataset.validate import validate_contacts, ValidationOptions


OUT_DIR = Path("data/processed/TEST1")  # change to your output folder


atoms = pd.read_parquet(OUT_DIR / "atoms.parquet")
contacts = pd.read_parquet(OUT_DIR / "contacts.parquet")

# If you used a different cutoff, set it here
cutoff = 4.5

print("== VALIDATION ==")
summary = validate_contacts(atoms, contacts, ValidationOptions(cutoff=cutoff))
print(summary)

print("\n== BASIC STATS ==")
print("Atoms by entity_id:")
print(atoms["entity_id"].value_counts(dropna=False).sort_index())

print("\nContacts distance quantiles:")
print(contacts["dist"].quantile([0.0, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0]))

if "elem_i" in contacts.columns and "elem_j" in contacts.columns:
    print("\nTop element pairs:")
    pairs = (contacts["elem_i"].astype(str) + "-" + contacts["elem_j"].astype(str)).value_counts().head(15)
    print(pairs)

if "resname_i" in contacts.columns and "resname_j" in contacts.columns:
    print("\nTop residue-residue pairs (by contact count):")
    rr = (contacts["resname_i"].astype(str) + "-" + contacts["resname_j"].astype(str)).value_counts().head(15)
    print(rr)

# Per-residue contact counts (which residues participate most at the interface)
if {"chain_id_i", "resseq_i", "resname_i"}.issubset(contacts.columns):
    print("\nTop interface residues in A (by atom-atom contact count):")
    a_res = contacts.groupby(["chain_id_i", "resseq_i", "resname_i"]).size().sort_values(ascending=False).head(15)
    print(a_res)

if {"chain_id_j", "resseq_j", "resname_j"}.issubset(contacts.columns):
    print("\nTop interface residues in B (by atom-atom contact count):")
    b_res = contacts.groupby(["chain_id_j", "resseq_j", "resname_j"]).size().sort_values(ascending=False).head(15)
    print(b_res)