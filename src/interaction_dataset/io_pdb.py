# src/interaction_dataset/io_pdb.py
from __future__ import annotations

from dataclasses import dataclass


from pathlib import Path # useful for path handling and manipulations, cleaner than string paths.
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd
import gemmi # core strucutral biology library for handling PDB/mmCIF files.


@dataclass(frozen=True)
class LoadOptions:
    """
    Options controlling how we interpret a structure file into a canonical atoms table.
    These options are passed to load_atoms_table() and can be changed while calling the function in other scripts
    """
    model_index: int = 0              # for multi-model structures (NMR etc.), take model 0 by default
    keep_hydrogens: bool = True       # whether to retain hydrogen atoms  
    altloc_policy: str = "first"      # "first" or "occupancy"
    require_element: bool = False     # if True, drop atoms with unknown element


def _read_structure(path: Path) -> gemmi.Structure:
    """
    Read PDB or mmCIF into a gemmi.Structure.
    """
    suffix = path.suffix.lower()
    if suffix in [".cif", ".mmcif"]:
        st = gemmi.read_structure(str(path))
    elif suffix in [".pdb", ".ent"]:
        st = gemmi.read_structure(str(path))
    else:
        raise ValueError(f"Unsupported structure format: {path.name} (suffix={suffix})")

    # Ensure basic housekeeping
    st.setup_entities()
    st.assign_label_seq_id()  # populates label_seq in CIF-like logic (helpful sometimes)
    return st


def _pick_altloc_group(atoms: gemmi.AtomGroup, policy: str) -> Optional[gemmi.Atom]:
    """
    gemmi stores alternate locations via atom.altloc.
    We choose one representative per atom name when multiple altlocs exist.
    This helper is used inside residue iteration where atoms are in residue.atoms.
    """
    # NOTE: In gemmi, residue.atoms is already a list of gemmi.Atom, including altloc variants.
    # We will resolve altloc per atom name outside this helper (see below).
    raise NotImplementedError


def load_atoms_table(
    structure_path: str | Path,
    options: LoadOptions = LoadOptions(),
) -> Tuple[pd.DataFrame, Dict]:
    """
    Load a structure file and return:
      1) atoms_df: canonical atom table (one row per chosen atom)
      2) meta: basic metadata about the structure loading

    atoms_df columns (v1):
      atom_id (int)
      chain_id (str)
      resseq (int)          # author residue number (PDB resi)
      icode (str)           # insertion code
      resname (str)
      atom_name (str)
      altloc (str)
      element (str)
      x, y, z (float32)
      occupancy (float32)
      bfactor (float32)
      is_het (bool)
      model_index (int)
    """
    path = Path(structure_path)
    st = _read_structure(path)

    if len(st) == 0:
        raise ValueError(f"No models found in structure: {path}")

    model_i = options.model_index
    if model_i < 0 or model_i >= len(st):
        raise ValueError(f"Requested model_index={model_i}, but structure has {len(st)} models")

    model = st[model_i]

    rows = []
    dropped_h = 0
    dropped_unknown_el = 0
    altloc_resolved = 0

    # Iterate chains -> residues -> atoms
    # We resolve altloc *per residue* per atom name:
    #   - group by atom.name, choose one altloc variant by policy
    for chain in model:
        chain_id = chain.name

        for res in chain:
            # Some residues are "empty" or weird; skip if no atoms
            if len(res) == 0:
                continue

            # Build mapping atom_name -> list[Atom] (captures altloc variants)
            by_name = {}
            for at in res: # residue is iterable over atoms in your gemmi version
                by_name.setdefault(at.name, []).append(at)

            for atom_name, atom_variants in by_name.items():
                # If only one variant, take it
                if len(atom_variants) == 1:
                    at = atom_variants[0]
                else:
                    # Resolve altloc
                    altloc_resolved += 1
                    if options.altloc_policy == "first":
                        # Deterministic: sort by altloc char, prefer blank '' then 'A', 'B',...
                        atom_variants_sorted = sorted(atom_variants, key=lambda a: (a.altloc != "", a.altloc))
                        at = atom_variants_sorted[0]
                    elif options.altloc_policy == "occupancy":
                        # Choose highest occupancy; tie-break by altloc char
                        atom_variants_sorted = sorted(
                            atom_variants,
                            key=lambda a: (-float(a.occ), a.altloc != "", a.altloc),
                        )
                        at = atom_variants_sorted[0]
                    else:
                        raise ValueError(f"Unknown altloc_policy: {options.altloc_policy}")

                # Hydrogen filtering
                element = at.element.name.strip() if at.element is not None else ""
                if (not options.keep_hydrogens) and element.upper() == "H":
                    dropped_h += 1
                    continue

                # If element missing, try infer from atom name (best-effort)
                if element == "":
                    element = _infer_element_from_atom_name(at.name)
                    if element == "":
                        if options.require_element:
                            dropped_unknown_el += 1
                            continue

                # Residue identifiers
                resname = res.name
                resseq = int(res.seqid.num)
                icode = res.seqid.icode if res.seqid.icode is not None else ""
                is_het = bool(res.het_flag)  # True for HETATM residues

                pos = at.pos
                rows.append(
                    {
                        "chain_id": chain_id,
                        "resseq": resseq,
                        "icode": str(icode),
                        "resname": resname,
                        "atom_name": at.name,
                        "altloc": at.altloc,
                        "element": element,
                        "x": float(pos.x),
                        "y": float(pos.y),
                        "z": float(pos.z),
                        "occupancy": float(at.occ),
                        "bfactor": float(at.b_iso),
                        "is_het": is_het,
                        "model_index": model_i,
                    }
                )

    if len(rows) == 0:
        raise ValueError(f"No atoms extracted from structure: {path}")

    atoms_df = pd.DataFrame(rows)

    # Assign stable atom_id (0..N-1) for this structure
    atoms_df.insert(0, "atom_id", np.arange(len(atoms_df), dtype=np.int64))

    # Tighten dtypes for performance/storage
    atoms_df["x"] = atoms_df["x"].astype(np.float32)
    atoms_df["y"] = atoms_df["y"].astype(np.float32)
    atoms_df["z"] = atoms_df["z"].astype(np.float32)
    atoms_df["occupancy"] = atoms_df["occupancy"].astype(np.float32)
    atoms_df["bfactor"] = atoms_df["bfactor"].astype(np.float32)
    atoms_df["is_het"] = atoms_df["is_het"].astype(bool)
    atoms_df["model_index"] = atoms_df["model_index"].astype(np.int16)

    meta = {
        "structure_path": str(path),
        "n_models": len(st),
        "model_index_used": model_i,
        "n_atoms": int(len(atoms_df)),
        "dropped_hydrogens": int(dropped_h),
        "dropped_unknown_element": int(dropped_unknown_el),
        "altloc_groups_resolved": int(altloc_resolved),
        "altloc_policy": options.altloc_policy,
        "keep_hydrogens": options.keep_hydrogens,
        "format": path.suffix.lower().lstrip("."),
    }
    return atoms_df, meta


def _infer_element_from_atom_name(atom_name: str) -> str:
    """
    Best-effort element inference for cases where element is missing.
    Commonly works for PDB-style atom naming.
    """
    name = atom_name.strip()
    if not name:
        return ""

    # If name starts with a digit (e.g., "1HG1"), element is usually the first letter after digits
    i = 0
    while i < len(name) and name[i].isdigit():
        i += 1
    if i < len(name):
        # Two-letter elements possible: CL, BR, NA, MG, FE, ZN, CA, etc.
        # Use first 2 chars if they look like a valid element pattern.
        first = name[i].upper()
        second = name[i + 1].lower() if (i + 1) < len(name) else ""
        candidate2 = (first + second).strip()

        # A small allowlist for common 2-letter elements in biomolecules
        common_two = {
            "Cl", "Br", "Na", "Mg", "Fe", "Zn", "Ca", "Mn", "Co", "Ni", "Cu", "Se", "Cd", "Hg", "K", "Li",
        }
        if candidate2 in common_two:
            return candidate2

        # Otherwise single-letter element
        return first

    return ""