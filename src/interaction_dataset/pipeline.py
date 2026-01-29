# src/interaction_dataset/pipeline.py
from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Dict, Tuple

import pandas as pd

from interaction_dataset.io_pdb import LoadOptions, load_atoms_table
from interaction_dataset.entities import EntitySpec, assign_entities, summarize_entities
from interaction_dataset.contacts import ContactOptions, compute_contacts, summarize_contacts


def run_single_structure(
    structure_path: str | Path,
    entity_spec: EntitySpec,
    *,
    load_options: LoadOptions = LoadOptions(),
    contact_options: ContactOptions = ContactOptions(),
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict]:
    """
    End-to-end Phase 1 pipeline for one structure:
      load atoms -> assign entities -> compute contacts -> return tables + metadata
    """
    atoms_df, load_meta = load_atoms_table(structure_path, options=load_options)
    atoms_df = assign_entities(atoms_df, entity_spec)

    contacts_df = compute_contacts(atoms_df, options=contact_options)

    meta = {
        "structure": load_meta,
        "entity_spec": asdict(entity_spec),
        "load_options": asdict(load_options),
        "contact_options": asdict(contact_options),
        "entity_summary": summarize_entities(atoms_df),
        "contacts_summary": summarize_contacts(contacts_df),
    }
    return atoms_df, contacts_df, meta