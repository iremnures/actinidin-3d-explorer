from pathlib import Path
from actinidin.inspect_pdb import get_ligand_contacts


def test_1aec_cys25_covalent_bond():
    """Pozitif kontrol: 1AEC'de Cys25 kükürt atomu (SG) E64'e kovalent mesafede (~1.8 A) olmali."""
    df, n_res, n_lig_atoms = get_ligand_contacts(Path("data/raw/1AEC.pdb"), "E64", cutoff=4.0)

    assert n_res == 218, f"1AEC olgun aktinidin 218 kalinti olmali, bulunan: {n_res}"
    cys25 = df[(df["res_name"] == "CYS") & (df["res_num"] == 25)]
    assert len(cys25) == 1, "Cys25 baglanma cebinde bulunamadi!"
    dist = float(cys25.iloc[0]["min_distance_A"])
    assert 1.5 <= dist <= 2.1, f"Cys25-E64 kovalent bag mesafesi beklenenden farkli: {dist} A"
    assert cys25.iloc[0]["protein_atom"] == "SG"
