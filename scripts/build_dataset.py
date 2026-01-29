# scripts/build_dataset.py
from __future__ import annotations

from pathlib import Path
import typer
from rich import print

from interaction_dataset.io_pdb import LoadOptions
from interaction_dataset.entities import EntitySpec
from interaction_dataset.contacts import ContactOptions
from interaction_dataset.pipeline import run_single_structure
from interaction_dataset.dataset_writer import write_single_structure_outputs

app = typer.Typer(add_completion=False)


@app.command()
def build_one(
    structure: Path = typer.Option(..., "--structure", "-s", exists=True, readable=True, help="Input PDB/mmCIF file"),
    out_dir: Path = typer.Option(..., "--out-dir", "-o", help="Output directory for this structure"),
    chains_a: str = typer.Option(..., "--chains-a", help="Comma-separated chain IDs for entity A (e.g. 'A,C')"),
    chains_b: str = typer.Option(..., "--chains-b", help="Comma-separated chain IDs for entity B (e.g. 'E')"),
    cutoff: float = typer.Option(4.5, "--cutoff", help="Contact cutoff in Angstrom"),
    keep_h: bool = typer.Option(True, "--keep-h/--no-keep-h", help="Keep hydrogens in atoms table"),
    altloc_policy: str = typer.Option("occupancy", "--altloc-policy", help="Altloc policy: 'first' or 'occupancy'"),
    include_mapping: bool = typer.Option(True, "--include-mapping/--no-include-mapping", help="Include residue/chain mapping columns in contacts"),
    include_elements: bool = typer.Option(True, "--include-elements/--no-include-elements", help="Include element columns in contacts"),
):
    a = tuple([c.strip() for c in chains_a.split(",") if c.strip()])
    b = tuple([c.strip() for c in chains_b.split(",") if c.strip()])
    if not a or not b:
        raise typer.BadParameter("chains-a and chains-b must each contain at least one chain ID")

    entity_spec = EntitySpec(chains_a=a, chains_b=b)

    load_opts = LoadOptions(keep_hydrogens=keep_h, altloc_policy=altloc_policy)
    contact_opts = ContactOptions(cutoff=cutoff, include_elements=include_elements, include_mapping=include_mapping)

    atoms_df, contacts_df, meta = run_single_structure(
        structure,
        entity_spec,
        load_options=load_opts,
        contact_options=contact_opts,
    )

    paths = write_single_structure_outputs(out_dir, atoms_df, contacts_df, meta)

    print("[bold green]DONE[/bold green]")
    print("Wrote:")
    for k, v in paths.items():
        print(f"  - {k}: {v}")
    print("Entity summary:", meta["entity_summary"])
    print("Contacts summary:", meta["contacts_summary"])


if __name__ == "__main__":
    app()