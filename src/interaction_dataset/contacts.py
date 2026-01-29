# src/interaction_dataset/contacts.py
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


@dataclass(frozen=True)
class ContactOptions:
    cutoff: float = 4.5               # angstroms
    include_elements: bool = True     # add elem_i, elem_j columns
    include_mapping: bool = True      # add residue/chain mapping columns
    max_neighbors_per_atom: Optional[int] = None  # optional cap (rarely needed)


def compute_contacts(atoms_df: pd.DataFrame, options: ContactOptions = ContactOptions()) -> pd.DataFrame:
    """
    Compute A–B atom contacts using KDTree within cutoff.

    Requires atoms_df columns:
      atom_id, x, y, z, entity_id  (entity_id: 0 for A, 1 for B)
    Optional columns used if include_elements/include_mapping:
      element, chain_id, resseq, icode, resname, atom_name
    """
    required = {"atom_id", "x", "y", "z", "entity_id"}
    missing = required - set(atoms_df.columns)
    if missing:
        raise ValueError(f"atoms_df missing required columns for contacts: {sorted(missing)}")

    # Split A and B
    df_a = atoms_df.loc[atoms_df["entity_id"] == 0].copy()
    df_b = atoms_df.loc[atoms_df["entity_id"] == 1].copy()

    if len(df_a) == 0 or len(df_b) == 0:
        raise ValueError(f"Need non-empty A and B atoms. Found |A|={len(df_a)} |B|={len(df_b)}")

    # Coordinates
    Xa = df_a[["x", "y", "z"]].to_numpy(dtype=np.float32, copy=False)
    Xb = df_b[["x", "y", "z"]].to_numpy(dtype=np.float32, copy=False)

    # Build KDTree on B, query neighbors for each A within cutoff
    tree_b = cKDTree(Xb)
    neigh_lists = tree_b.query_ball_point(Xa, r=float(options.cutoff))

    # Build edge rows (atom_i from A, atom_j from B)
    # Also compute distances exactly for stored edges.
    rows = []
    # For speed, keep local arrays
    atom_id_a = df_a["atom_id"].to_numpy(dtype=np.int64, copy=False)
    atom_id_b = df_b["atom_id"].to_numpy(dtype=np.int64, copy=False)

    for idx_a, neigh_idx_b in enumerate(neigh_lists):
        if not neigh_idx_b:
            continue

        if options.max_neighbors_per_atom is not None and len(neigh_idx_b) > options.max_neighbors_per_atom:
            neigh_idx_b = neigh_idx_b[: options.max_neighbors_per_atom]

        ai = atom_id_a[idx_a]
        pa = Xa[idx_a]

        # Vectorized distance to all neighbors for this A atom
        pb = Xb[neigh_idx_b]
        d = np.linalg.norm(pb - pa, axis=1)

        for j_local, dist in zip(neigh_idx_b, d):
            rows.append((ai, atom_id_b[j_local], float(dist)))

    if not rows:
        # No contacts within cutoff
        return pd.DataFrame(columns=["atom_i", "atom_j", "dist"]).astype(
            {"atom_i": "int64", "atom_j": "int64", "dist": "float32"}
        )

    contacts = pd.DataFrame(rows, columns=["atom_i", "atom_j", "dist"])
    contacts["atom_i"] = contacts["atom_i"].astype(np.int64)
    contacts["atom_j"] = contacts["atom_j"].astype(np.int64)
    contacts["dist"] = contacts["dist"].astype(np.float32)

    # Optional enrichment
    if options.include_elements:
        if "element" not in atoms_df.columns:
            raise ValueError("include_elements=True but atoms_df lacks 'element'")
        el_map = atoms_df.set_index("atom_id")["element"]
        contacts["elem_i"] = contacts["atom_i"].map(el_map).astype(str)
        contacts["elem_j"] = contacts["atom_j"].map(el_map).astype(str)

    if options.include_mapping:
        needed = {"chain_id", "resseq", "icode", "resname", "atom_name"}
        missing2 = needed - set(atoms_df.columns)
        if missing2:
            raise ValueError(f"include_mapping=True but atoms_df lacks: {sorted(missing2)}")
        map_df = atoms_df.set_index("atom_id")[["chain_id", "resseq", "icode", "resname", "atom_name"]]
        left = map_df.add_suffix("_i")
        right = map_df.add_suffix("_j")

        contacts = contacts.join(left, on="atom_i")
        contacts = contacts.join(right, on="atom_j")

    # Ensure deterministic order (useful for diffs/repro)
    contacts = contacts.sort_values(["atom_i", "atom_j"], kind="mergesort").reset_index(drop=True)

    return contacts


def summarize_contacts(contacts_df: pd.DataFrame) -> dict:
    if len(contacts_df) == 0:
        return {"n_contacts": 0}
    return {
        "n_contacts": int(len(contacts_df)),
        "min_dist": float(contacts_df["dist"].min()),
        "mean_dist": float(contacts_df["dist"].mean()),
        "max_dist": float(contacts_df["dist"].max()),
    }