# src/interaction_dataset/validate.py
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class ValidationOptions:
    cutoff: float
    tol: float = 1e-3  # numerical tolerance for distances


def validate_contacts(
    atoms_df: pd.DataFrame,
    contacts_df: pd.DataFrame,
    options: ValidationOptions,
) -> Dict:
    """
    Validates contacts_df against atoms_df.
    Raises ValueError on hard failures; returns summary dict otherwise.
    """

    # Required columns
    for col in ["atom_id", "entity_id", "x", "y", "z"]:
        if col not in atoms_df.columns:
            raise ValueError(f"atoms_df missing required column: {col}")
    for col in ["atom_i", "atom_j", "dist"]:
        if col not in contacts_df.columns:
            raise ValueError(f"contacts_df missing required column: {col}")

    # Basic types
    if contacts_df["dist"].isna().any():
        raise ValueError("contacts_df contains NaN distances")

    # Check atom ids exist
    atom_ids = set(atoms_df["atom_id"].tolist())
    missing_i = set(contacts_df["atom_i"].tolist()) - atom_ids
    missing_j = set(contacts_df["atom_j"].tolist()) - atom_ids
    if missing_i or missing_j:
        raise ValueError(f"contacts contain atom ids not in atoms_df: missing_i={len(missing_i)} missing_j={len(missing_j)}")

    # Check A–B only
    ent = atoms_df.set_index("atom_id")["entity_id"]
    ent_i = contacts_df["atom_i"].map(ent)
    ent_j = contacts_df["atom_j"].map(ent)

    bad_same = ((ent_i == ent_j) & ent_i.isin([0, 1])).sum()
    if bad_same > 0:
        raise ValueError(f"Found {bad_same} contacts within the same entity (should be A–B only)")

    bad_other = (~ent_i.isin([0, 1]) | ~ent_j.isin([0, 1])).sum()
    if bad_other > 0:
        raise ValueError(f"Found {bad_other} contacts involving OTHER atoms (entity_id not in {{0,1}})")

    # Distance cutoff check
    max_dist = float(contacts_df["dist"].max()) if len(contacts_df) else 0.0
    if len(contacts_df) and max_dist > options.cutoff + options.tol:
        raise ValueError(f"Max dist {max_dist:.4f} exceeds cutoff {options.cutoff:.4f} (+tol)")

    # Recompute a random sample of distances from coordinates
    if len(contacts_df) > 0:
        sample_n = min(500, len(contacts_df))
        sample = contacts_df.sample(sample_n, random_state=0)

        coords = atoms_df.set_index("atom_id")[["x", "y", "z"]].astype(np.float64)
        pi = coords.loc[sample["atom_i"].values].to_numpy()
        pj = coords.loc[sample["atom_j"].values].to_numpy()
        d = np.linalg.norm(pi - pj, axis=1)

        diff = np.abs(d - sample["dist"].to_numpy())
        max_diff = float(diff.max())
        if max_diff > 5e-3:
            raise ValueError(f"Distance mismatch detected (max abs diff {max_diff:.6f} Å).")

    return {
        "n_atoms": int(len(atoms_df)),
        "n_contacts": int(len(contacts_df)),
        "min_dist": float(contacts_df["dist"].min()) if len(contacts_df) else None,
        "mean_dist": float(contacts_df["dist"].mean()) if len(contacts_df) else None,
        "max_dist": max_dist if len(contacts_df) else None,
    }