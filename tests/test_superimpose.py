from pathlib import Path
import pandas as pd
import pytest
from Bio.PDB import PDBParser
from actinidin.superimpose import (
    DEFAULT_CONTACTS_PATH,
    DEFAULT_CORE_CONTACTS_PATH,
    DEFAULT_RAW_DIR,
    DEFAULT_SOURCES_PATH,
    build_superposition_table,
    superimpose_complex_onto_reference,
)


def _measure_cys_sg_to_e64_c2(pdb_path: Path, cys_res_num: int) -> float:
    structure = PDBParser(QUIET=True).get_structure(pdb_path.stem, str(pdb_path))
    chain_a = structure[0]["A"]
    cys_sg = chain_a[(" ", cys_res_num, " ")]["SG"]
    e64_c2_atoms = [
        res["C2"]
        for res in chain_a
        if res.resname.strip() == "E64" and "C2" in res
    ]
    assert len(e64_c2_atoms) == 1, f"Expected 1 E64 C2 atom in {pdb_path.name}"
    return round(float(cys_sg - e64_c2_atoms[0]), 3)


def test_self_superposition_is_zero_rmsd(tmp_path: Path):
    """Positive control: superimposing 1AEC:A onto itself must yield 0.0 A RMSD and 100% identity."""
    out_pdb = tmp_path / "1AEC_self.pdb"
    metrics = superimpose_complex_onto_reference(
        ref_path=DEFAULT_RAW_DIR / "1AEC.pdb",
        mobile_path=DEFAULT_RAW_DIR / "1AEC.pdb",
        ref_chain="A",
        mobile_chain="A",
        ligand_code="E64",
        pocket_ref_resnums={19, 25, 68, 162},
        core_resnum_pairs=[(25, 25), (162, 162), (19, 19)],
        output_pdb=out_pdb,
    )

    assert out_pdb.exists()
    assert metrics["aligned_ca_pairs"] == 218
    assert metrics["seq_identity_pct"] == 100.0
    assert metrics["global_ca_rmsd_A"] == 0.0
    assert metrics["pocket_ca_rmsd_A"] == 0.0
    assert metrics["core_3res_ca_rmsd_A"] == 0.0


def test_ortholog_superposition_and_rigid_body_invariance(tmp_path: Path):
    """Positive control: orthologs superimpose cleanly and preserve internal Cys:SG-C2 geometry."""
    out_tsv = tmp_path / "superposition_rmsd.tsv"
    aligned_dir = tmp_path / "aligned"
    df = build_superposition_table(
        sources_path=DEFAULT_SOURCES_PATH,
        contacts_path=DEFAULT_CONTACTS_PATH,
        core_contacts_path=DEFAULT_CORE_CONTACTS_PATH,
        raw_dir=DEFAULT_RAW_DIR,
        output_tsv=out_tsv,
        aligned_dir=aligned_dir,
    )

    assert out_tsv.exists()
    assert len(df) == 3
    assert list(df["pdb_id"]) == ["1AEC", "6YCF", "9NAE"]

    ref_row = df[df["pdb_id"] == "1AEC"].iloc[0]
    assert ref_row["global_ca_rmsd_A"] == 0.0
    assert ref_row["pocket_ca_rmsd_A"] == 0.0
    assert ref_row["core_3res_ca_rmsd_A"] == 0.0

    for pdb_id in ["6YCF", "9NAE"]:
        row = df[df["pdb_id"] == pdb_id].iloc[0]
        assert row["aligned_ca_pairs"] >= 180
        assert 0.2 <= row["global_ca_rmsd_A"] <= 2.0
        assert row["pocket_ca_pairs"] >= 10
        assert 0.0 < row["pocket_ca_rmsd_A"] <= 2.0
        assert 0.0 < row["core_3res_ca_rmsd_A"] <= 1.5

    # Rigid-body invariance: internal Cys:SG-C2 distance must match raw contacts within +/- 0.001 A
    core_df = pd.read_csv(DEFAULT_CORE_CONTACTS_PATH, sep="\t")
    cys_core = core_df[core_df["atom_pair"] == "Cys:SG-C2"].set_index("pdb_id")

    aligned_files = {
        "1AEC": aligned_dir / "1AEC_A_ref.pdb",
        "6YCF": aligned_dir / "6YCF_A_aligned_to_1AEC.pdb",
        "9NAE": aligned_dir / "9NAE_A_aligned_to_1AEC.pdb",
    }
    for pdb_id, aligned_pdb in aligned_files.items():
        assert aligned_pdb.exists(), f"Aligned PDB missing: {aligned_pdb.name}"
        expected_dist = float(cys_core.loc[pdb_id, "min_distance_A"])
        cys_num = int(cys_core.loc[pdb_id, "res_num"])
        observed_dist = _measure_cys_sg_to_e64_c2(aligned_pdb, cys_num)
        assert round(abs(observed_dist - expected_dist), 4) <= 0.001, (
            f"Rigid-body distortion in {pdb_id}: expected {expected_dist} A, got {observed_dist} A"
        )


def test_superimpose_raises_on_invalid_chain():
    """Negative control: passing a non-existent chain ID must raise a clear ValueError."""
    with pytest.raises(ValueError, match="Chain 'Z' not found"):
        superimpose_complex_onto_reference(
            ref_path=DEFAULT_RAW_DIR / "1AEC.pdb",
            mobile_path=DEFAULT_RAW_DIR / "6YCF.pdb",
            ref_chain="A",
            mobile_chain="Z",
            ligand_code="E64",
        )
