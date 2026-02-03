# src/interaction_dataset/convert.py
from pathlib import Path
import gemmi

def cif_to_pdb(cif_path: str | Path, pdb_path: str | Path) -> Path:
    cif_path = Path(cif_path)
    pdb_path = Path(pdb_path)
    st = gemmi.read_structure(str(cif_path))
    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(pdb_path))
    return pdb_path
    