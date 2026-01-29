# src/interaction_dataset/entities.py
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Optional, Set, Tuple

import pandas as pd


@dataclass(frozen=True)
class EntitySpec:
    """
    Defines which atoms belong to entity A and entity B.

    Initial (Phase 1) assumption: entities are defined by chain IDs.
    """
    chains_a: Tuple[str, ...]
    chains_b: Tuple[str, ...]
    # Optional: drop waters / common solvents from "other" pool for cleanliness
    exclude_resnames: Tuple[str, ...] = ("HOH", "WAT", "DOD")


def assign_entities(atoms_df: pd.DataFrame, spec: EntitySpec) -> pd.DataFrame:
    """
    Adds:
      - entity_id: 0 for A, 1 for B, -1 for other
      - entity_label: "A", "B", or "OTHER"

    Validates:
      - no overlap between chains_a and chains_b
      - specified chains exist in atoms_df
    """
    required_cols = {"chain_id", "resname", "is_het"}
    missing = required_cols - set(atoms_df.columns)
    if missing:
        raise ValueError(f"atoms_df missing required columns for entity assignment: {sorted(missing)}")

    chains_a = tuple(spec.chains_a)
    chains_b = tuple(spec.chains_b)

    overlap = set(chains_a).intersection(set(chains_b))
    if overlap:
        raise ValueError(f"chains_a and chains_b overlap: {sorted(overlap)}")

    present_chains = set(atoms_df["chain_id"].unique().tolist())

    missing_a = [c for c in chains_a if c not in present_chains]
    missing_b = [c for c in chains_b if c not in present_chains]
    if missing_a or missing_b:
        msg = []
        if missing_a:
            msg.append(f"chains_a not present: {missing_a}")
        if missing_b:
            msg.append(f"chains_b not present: {missing_b}")
        msg.append(f"present chains: {sorted(present_chains)}")
        raise ValueError(" | ".join(msg))

    out = atoms_df.copy()

    # Default: OTHER
    out["entity_id"] = -1
    out["entity_label"] = "OTHER"

    # Assign A/B based on chain
    mask_a = out["chain_id"].isin(chains_a)
    mask_b = out["chain_id"].isin(chains_b)

    out.loc[mask_a, "entity_id"] = 0
    out.loc[mask_a, "entity_label"] = "A"

    out.loc[mask_b, "entity_id"] = 1
    out.loc[mask_b, "entity_label"] = "B"

    # Optional cleaning: exclude common solvents entirely (drop)
    if spec.exclude_resnames:
        drop_mask = out["resname"].isin(spec.exclude_resnames)
        out = out.loc[~drop_mask].reset_index(drop=True)

        # IMPORTANT: after dropping rows, reassign atom_id to stay contiguous
        # (keeps everything clean for later contact computations)
        out["atom_id"] = range(len(out))

    return out


def summarize_entities(atoms_df: pd.DataFrame) -> dict:
    """
    Quick sanity summary after assignment.
    """
    if "entity_label" not in atoms_df.columns:
        raise ValueError("atoms_df must have entity_label (run assign_entities first).")

    summary = {
        "n_atoms_total": int(len(atoms_df)),
        "n_atoms_A": int((atoms_df["entity_label"] == "A").sum()),
        "n_atoms_B": int((atoms_df["entity_label"] == "B").sum()),
        "n_atoms_OTHER": int((atoms_df["entity_label"] == "OTHER").sum()),
        "chains_A": sorted(atoms_df.loc[atoms_df["entity_label"] == "A", "chain_id"].unique().tolist()),
        "chains_B": sorted(atoms_df.loc[atoms_df["entity_label"] == "B", "chain_id"].unique().tolist()),
        "chains_OTHER": sorted(atoms_df.loc[atoms_df["entity_label"] == "OTHER", "chain_id"].unique().tolist()),
    }
    return summary