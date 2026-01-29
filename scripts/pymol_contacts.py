# scripts/pymol_contacts.py
from __future__ import annotations

import pandas as pd

# --- user edit ---
STRUCT_PATH = "PATH/TO/YOUR/STRUCTURE.cif"  # same structure you processed
OUT_DIR = "data/processed/TEST1"
CHAIN_A = "H"  # set to your A chain
CHAIN_B = "L"  # set to your B chain
CUTOFF = 4.5
# -----------------

contacts = pd.read_parquet(f"{OUT_DIR}/contacts.parquet")

# Show only a subset to keep PyMOL responsive
contacts = contacts.sort_values("dist").head(300)

# Build a selection string of contacting residues on each chain
a_res = sorted(set(contacts["resseq_i"].astype(int).tolist()))
b_res = sorted(set(contacts["resseq_j"].astype(int).tolist()))

def chunks(lst, n=50):
    for i in range(0, len(lst), n):
        yield lst[i:i+n]

print("reinitialize")
print(f"load {STRUCT_PATH}, complex")
print("hide everything")
print("show cartoon, complex")
print("color gray70, complex")

# Chain coloring
print(f"color marine, chain {CHAIN_A}")
print(f"color orange, chain {CHAIN_B}")

# Select interface residues and show sticks
print("set stick_radius, 0.18")

a_sel_parts = []
for part in chunks(a_res, 80):
    a_sel_parts.append("resi " + "+".join(map(str, part)))
a_sel = "(" + ") or (".join(a_sel_parts) + ")" if a_sel_parts else "none"

b_sel_parts = []
for part in chunks(b_res, 80):
    b_sel_parts.append("resi " + "+".join(map(str, part)))
b_sel = "(" + ") or (".join(b_sel_parts) + ")" if b_sel_parts else "none"

print(f"select ifaceA, (chain {CHAIN_A} and {a_sel})")
print(f"select ifaceB, (chain {CHAIN_B} and {b_sel})")
print("show sticks, ifaceA or ifaceB")
print("util.cnc")  # color by element
print("zoom ifaceA or ifaceB, 10")

# Optional: distance objects for the closest 50 contacts
closest = contacts.head(50)
for k, row in enumerate(closest.itertuples(index=False), start=1):
    # atom_name_i/j, resseq_i/j assumed present in contacts
    ai = f"chain {row.chain_id_i} and resi {int(row.resseq_i)} and name {row.atom_name_i}"
    aj = f"chain {row.chain_id_j} and resi {int(row.resseq_j)} and name {row.atom_name_j}"
    print(f"distance d{k}, ({ai}), ({aj})")
print("hide labels, all")