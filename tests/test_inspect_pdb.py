from pathlib import Path
from actinidin.inspect_pdb import get_ligand_contacts


def test_1aec_cys25_covalent_bond():
    """Positive control: in 1AEC, Cys25 sulfur (SG) must be within covalent range (~1.8 A) of E-64."""
    df, n_res, n_lig_atoms = get_ligand_contacts(Path("data/raw/1AEC.pdb"), "E64", cutoff=4.0)

    assert n_res == 218, f"Mature 1AEC actinidin should have 218 residues, found: {n_res}"
    cys25 = df[(df["res_name"] == "CYS") & (df["res_num"] == 25)]
    assert len(cys25) == 1, "Cys25 was not found in the binding pocket!"
    dist = float(cys25.iloc[0]["min_distance_A"])
    assert 1.5 <= dist <= 2.1, f"Unexpected Cys25-E64 covalent bond distance: {dist} A"
    assert cys25.iloc[0]["protein_atom"] == "SG"
