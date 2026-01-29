# src/interaction_dataset/dataset_writer.py
from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, Optional

import pandas as pd


def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def write_parquet(df: pd.DataFrame, out_path: str | Path) -> None:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out_path, index=False)


def write_json(obj: Dict[str, Any], out_path: str | Path) -> None:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        json.dump(obj, f, indent=2, sort_keys=True)


def write_single_structure_outputs(
    out_dir: str | Path,
    atoms_df: pd.DataFrame,
    contacts_df: pd.DataFrame,
    metadata: Dict[str, Any],
    *,
    typed_edges_df: Optional[pd.DataFrame] = None,
) -> Dict[str, str]:
    """
    Writes:
      - atoms.parquet
      - contacts.parquet
      - typed_edges.parquet (optional)
      - metadata.json

    Returns dict of written file paths.
    """
    out_dir = ensure_dir(out_dir)

    paths: Dict[str, str] = {}

    atoms_path = out_dir / "atoms.parquet"
    contacts_path = out_dir / "contacts.parquet"
    meta_path = out_dir / "metadata.json"

    write_parquet(atoms_df, atoms_path)
    write_parquet(contacts_df, contacts_path)
    write_json(metadata, meta_path)

    paths["atoms"] = str(atoms_path)
    paths["contacts"] = str(contacts_path)
    paths["metadata"] = str(meta_path)

    if typed_edges_df is not None:
        typed_path = out_dir / "typed_edges.parquet"
        write_parquet(typed_edges_df, typed_path)
        paths["typed_edges"] = str(typed_path)

    return paths