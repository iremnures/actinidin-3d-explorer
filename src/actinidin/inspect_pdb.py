from pathlib import Path
import pandas as pd
import yaml
from Bio.PDB import PDBParser

DEFAULT_PROTOCOL_PATH = Path("configs/protocol.yaml")


def load_structure(pdb_path: Path):
    """Load a PDB file using Biopython's SMCRA hierarchy."""
    parser = PDBParser(QUIET=True)
    return parser.get_structure(pdb_path.stem, str(pdb_path))


def get_ligand_contacts(
    pdb_path: Path,
    ligand_code: str = "E64",
    cutoff: float | None = None,
    covalent_cutoff: float | None = None,
    protocol_path: Path = DEFAULT_PROTOCOL_PATH,
):
    """Find protein residues with heavy atoms within cutoff (Angstroms) of the ligand."""
    if cutoff is None or covalent_cutoff is None:
        protocol = yaml.safe_load(protocol_path.read_text(encoding="utf-8"))
        if cutoff is None:
            cutoff = float(protocol["contact_cutoff_A"])
        if covalent_cutoff is None:
            covalent_cutoff = float(protocol["covalent_cutoff_A"])

    structure = load_structure(pdb_path)
    model = structure[0]

    protein_residues = []
    ligand_atoms = []

    for chain in model:
        for res in chain:
            hetflag, resseq, _ = res.id
            if hetflag == " ":
                protein_residues.append((chain.id, res))
            elif res.resname.strip() == ligand_code:
                for atom in res:
                    if atom.element != "H":
                        ligand_atoms.append(atom)

    if not ligand_atoms:
        raise ValueError(f"Ligand '{ligand_code}' not found in {pdb_path.name}.")

    rows = []
    for chain_id, res in protein_residues:
        min_dist = float("inf")
        closest_pair = ("", "")
        for p_atom in res:
            if p_atom.element == "H":
                continue
            for l_atom in ligand_atoms:
                dist = float(p_atom - l_atom)  # 3D Euclidean distance (Angstroms)
                if dist < min_dist:
                    min_dist = dist
                    closest_pair = (p_atom.get_name(), l_atom.get_name())

        if min_dist <= cutoff:
            rows.append({
                "pdb_id": pdb_path.stem,
                "chain": chain_id,
                "res_name": res.resname.strip(),
                "res_num": res.id[1],
                "protein_atom": closest_pair[0],
                "ligand_atom": closest_pair[1],
                "min_distance_A": round(min_dist, 3),
                "is_covalent_range": min_dist <= covalent_cutoff,
            })

    df = pd.DataFrame(rows).sort_values("min_distance_A").reset_index(drop=True)
    return df, len(protein_residues), len(ligand_atoms)


if __name__ == "__main__":
    protocol = yaml.safe_load(DEFAULT_PROTOCOL_PATH.read_text(encoding="utf-8"))
    cutoff_a = float(protocol["contact_cutoff_A"])
    covalent_a = float(protocol["covalent_cutoff_A"])

    pdb_file = Path("data/raw/1AEC.pdb")
    df, n_res, n_lig_atoms = get_ligand_contacts(
        pdb_file, ligand_code="E64", cutoff=cutoff_a, covalent_cutoff=covalent_a
    )

    out_path = Path("data/processed/1AEC_contacts.tsv")
    df.to_csv(out_path, sep="\t", index=False)

    print(f"Total protein residues: {n_res}")
    print(f"E64 heavy atoms: {n_lig_atoms}")
    print(f"Contacting residues (<= {cutoff_a} A): {len(df)}")
    print("\nClosest 10 contacts:")
    print(df.head(10).to_string(index=False))
