from pathlib import Path
import pandas as pd
from Bio.PDB import PDBParser


def load_structure(pdb_path: Path):
    """PDB dosyasini Biopython SMCRA hiyerarsisiyle okur."""
    parser = PDBParser(QUIET=True)
    return parser.get_structure(pdb_path.stem, str(pdb_path))


def get_ligand_contacts(pdb_path: Path, ligand_code: str = "E64", cutoff: float = 4.0):
    """Ligandin agir atomlarina cutoff (Angstrom) icinde temas eden protein kalintilarini bulur."""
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
        raise ValueError(f"{pdb_path.name} icinde '{ligand_code}' ligandi bulunamadi.")

    rows = []
    for chain_id, res in protein_residues:
        min_dist = float("inf")
        closest_pair = ("", "")
        for p_atom in res:
            if p_atom.element == "H":
                continue
            for l_atom in ligand_atoms:
                dist = float(p_atom - l_atom)  # 3B Oklid mesafesi (Angstrom)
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
                "is_covalent_range": min_dist <= 2.1,
            })

    df = pd.DataFrame(rows).sort_values("min_distance_A").reset_index(drop=True)
    return df, len(protein_residues), len(ligand_atoms)


if __name__ == "__main__":
    pdb_file = Path("data/raw/1AEC.pdb")
    df, n_res, n_lig_atoms = get_ligand_contacts(pdb_file, ligand_code="E64", cutoff=4.0)

    out_path = Path("data/processed/1AEC_contacts.tsv")
    df.to_csv(out_path, sep="\t", index=False)

    print(f"Toplam protein amino asidi: {n_res}")
    print(f"E64 agir atom sayisi: {n_lig_atoms}")
    print(f"<= 4.0 A temas eden amino asit sayisi: {len(df)}")
    print("\nEn yakin 10 temas:")
    print(df.head(10).to_string(index=False))
