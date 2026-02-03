# src/interaction_dataset/typers_getcontacts.py
from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple

import pandas as pd
import re


@dataclass(frozen=True)
class GetContactsOptions:
    executable: str = "get_dynamic_contacts.py"   # found via PATH
    itypes: Tuple[str, ...] = ("hb", "sb", "vdw", "ps", "pc", "ts")
    cores: int = 6
    distout: bool = True
    verbose: bool = False


def _chains_to_vmd_selection(chains: Tuple[str, ...], default: str = "protein") -> str:
    """
    Convert ('H','A') -> '(chain H or chain A) and protein'
    For protein–NA you can remove 'and protein' if needed.
    """
    if not chains:
        return default
    chain_expr = " or ".join([f"chain {c}" for c in chains])
    return f"({chain_expr}) and protein"


def run_getcontacts(
    topology_path: str | Path,
    trajectory_path: str | Path,
    out_file: str | Path,
    *,
    sele: str,
    sele2: str,
    options: GetContactsOptions = GetContactsOptions(),
) -> Path:
    """
    Run get_dynamic_contacts.py once, producing one TSV containing multiple interaction types.

    Parameters
    ----------
    topology_path, trajectory_path:
      For a single structure, you can pass the same PDB path to both.
    sele, sele2:
      VMD selections defining the two interaction partners.
      Example: "(chain H) and protein" and "(chain L) and protein"
    """
    topology_path = Path(topology_path)
    trajectory_path = Path(trajectory_path)
    out_file = Path(out_file)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        options.executable,
        "--topology", str(topology_path),
        "--trajectory", str(trajectory_path),
        "--output", str(out_file),
        "--itypes", *list(options.itypes),
        "--sele", sele,
        "--sele2", sele2,
        "--cores", str(int(options.cores)),
    ]
    if options.distout:
        cmd.append("--distout")

    if options.verbose:
        print("Running:", " ".join(cmd))

    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"getcontacts failed\n"
            f"CMD: {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\n"
            f"STDERR:\n{proc.stderr}\n"
        )

    return out_file


def parse_getcontacts_tsv(path: str | Path) -> pd.DataFrame:
    """
    Parse getcontacts TSV output (atom-level).

    Expected columns per your header:
      frame, interaction_type, atom_1, atom_2[, atom_3[, atom_4]], distance_1-2

    atom token format (from your file):
      CHAIN:RESNAME:RESSEQ:ATOMNAME
      e.g. H:LYS:221:NZ
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(str(path))

    itype_to_label = {
        "hb": "HBOND",
        "sb": "SALT_BRIDGE",
        "vdw": "VDW",
        "ps": "PI_STACK",
        "pc": "CATION_PI",
        "ts": "T_STACK",
    }

    _resid_pat = re.compile(r"^(?P<num>-?\d+)(?P<icode>[A-Za-z]?)$")

    def parse_atom_tok(tok: str):
        t = tok.strip()
        parts = t.split(":")
        if len(parts) >= 4:
            chain = parts[0]
            resname = parts[1]
            resid = parts[2]  # "27" or "27A"
            m = _resid_pat.match(resid)
            if m:
                resseq = int(m.group("num"))
                icode = m.group("icode") or ""
            else:
                resseq, icode = 0, ""
            atom_name = parts[3]
            return chain, resname, resseq, icode, atom_name
        return "", "", 0, "", ""


    rows = []
    bad = 0

    with path.open("r") as f:
        for line_no, line in enumerate(f, start=1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue

            parts = s.split()  # whitespace split works for your file
            if len(parts) < 5:
                bad += 1
                continue

            # Minimal fields we care about:
            # frame, itype, atom1, atom2, dist12
            frame = parts[0]
            itype = parts[1]
            atom1 = parts[2]
            atom2 = parts[3]

            # distance is usually last, even when extra atoms appear for pi interactions
            dist = None
            for p in reversed(parts):
                try:
                    dist = float(p)
                    break
                except ValueError:
                    continue

            

            chain_i, resname_i, resseq_i, icode_i, atom_name_i = parse_atom_tok(atom1)
            chain_j, resname_j, resseq_j, icode_j, atom_name_j = parse_atom_tok(atom2)

            
            rows.append(
                {
                    "frame": int(frame) if str(frame).isdigit() else None,
                    "chain_i": chain_i,
                    "resname_i": resname_i,
                    "resseq_i": resseq_i,
                    "atom_name_i": atom_name_i,
                    "chain_j": chain_j,
                    "resname_j": resname_j,
                    "resseq_j": resseq_j,
                    "atom_name_j": atom_name_j,
                    "label": itype_to_label.get(itype, itype.upper()),
                    "source_tool": "getcontacts",
                    "source_detail": itype,
                    "dist": dist,
                    "raw_line_no": line_no,
                    "icode_i": icode_i,
                    "icode_j": icode_j,
                }
            )

    typed = pd.DataFrame(rows)
    if len(typed) == 0:
        raise ValueError(f"No parsable contact rows found in {path} (bad_lines={bad}).")

    typed["dist"] = pd.to_numeric(typed["dist"], errors="coerce")
    typed = typed.sort_values(
        ["label", "chain_i", "resseq_i", "atom_name_i", "chain_j", "resseq_j", "atom_name_j"],
        kind="mergesort",
    ).reset_index(drop=True)

    return typed

