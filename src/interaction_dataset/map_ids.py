# src/interaction_dataset/map_ids.py
from __future__ import annotations

import pandas as pd


def add_atom_ids_to_typed_edges(
    atoms_df: pd.DataFrame,
    typed_df: pd.DataFrame,
    *,
    require_full_match: bool = True,
) -> pd.DataFrame:
    required_atoms = {"atom_id", "chain_id", "resseq", "icode", "atom_name"}
    missing_atoms = required_atoms - set(atoms_df.columns)
    if missing_atoms:
        raise ValueError(f"atoms_df missing required columns: {sorted(missing_atoms)}")

    required_typed = {"chain_i","resseq_i","icode_i","atom_name_i","chain_j","resseq_j","icode_j","atom_name_j"}
    missing_typed = required_typed - set(typed_df.columns)
    if missing_typed:
        raise ValueError(f"typed_df missing required columns: {sorted(missing_typed)}")

    # --- Normalize mapping keys (critical for PDB atom-name padding) ---
    a = atoms_df.copy()
    a["_chain"] = a["chain_id"].astype(str).str.strip()
    a["_icode"] = a["icode"].astype(str).fillna("").str.strip()
    a["_atom"] = a["atom_name"].astype(str).str.strip()

    t = typed_df.copy()
    t["_chain_i"] = t["chain_i"].astype(str).str.strip()
    t["_icode_i"] = t["icode_i"].astype(str).fillna("").str.strip()
    t["_atom_i"] = t["atom_name_i"].astype(str).str.strip()

    t["_chain_j"] = t["chain_j"].astype(str).str.strip()
    t["_icode_j"] = t["icode_j"].astype(str).fillna("").str.strip()
    t["_atom_j"] = t["atom_name_j"].astype(str).str.strip()

    # Build unique atom map with normalized keys
    key_cols = ["_chain", "resseq", "_icode", "_atom"]
    amap = (
        a[key_cols + ["atom_id"]]
        .sort_values("atom_id")
        .drop_duplicates(subset=key_cols, keep="first")
    )

    # --- Merge for i: rename BOTH normalized cols and resseq ---
    amap_i = amap.rename(
        columns={
            "_chain": "_chain_i",
            "resseq": "resseq_i",
            "_icode": "_icode_i",
            "_atom": "_atom_i",
            "atom_id": "atom_i",
        }
    )
    t = t.merge(
        amap_i,
        on=["_chain_i", "resseq_i", "_icode_i", "_atom_i"],
        how="left",
    )

    # --- Merge for j: rename BOTH normalized cols and resseq ---
    amap_j = amap.rename(
        columns={
            "_chain": "_chain_j",
            "resseq": "resseq_j",
            "_icode": "_icode_j",
            "_atom": "_atom_j",
            "atom_id": "atom_j",
        }
    )
    t = t.merge(
        amap_j,
        on=["_chain_j", "resseq_j", "_icode_j", "_atom_j"],
        how="left",
    )

    n_miss_i = int(t["atom_i"].isna().sum())
    n_miss_j = int(t["atom_j"].isna().sum())
    if (n_miss_i or n_miss_j) and require_full_match:
        bad = t.loc[
            t["atom_i"].isna() | t["atom_j"].isna(),
            ["chain_i","resname_i","resseq_i","icode_i","atom_name_i",
             "chain_j","resname_j","resseq_j","icode_j","atom_name_j"]
        ].head(10)
        raise ValueError(
            f"Failed to map typed edges to atom_id: missing atom_i={n_miss_i}, missing atom_j={n_miss_j}\n"
            f"Examples:\n{bad.to_string(index=False)}"
        )

    t["atom_i"] = t["atom_i"].astype("Int64")
    t["atom_j"] = t["atom_j"].astype("Int64")

    # Drop helper cols
    t = t.drop(columns=[c for c in t.columns if c.startswith("_")], errors="ignore")

    return t