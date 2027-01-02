from pathlib import Path
import pandas as pd
import yaml
from actinidin.robustness import (
    DEFAULT_PROTOCOL_PATH,
    DEFAULT_RAW_DIR,
    DEFAULT_SOURCES_PATH,
    audit_core_motifs_at_cutoff,
    audit_covalent_link_record,
    build_all_robustness_tables,
    compute_raw_contacts,
    extract_chain_complex,
)


def _load_protocol() -> dict:
    return yaml.safe_load(DEFAULT_PROTOCOL_PATH.read_text(encoding="utf-8"))


def test_robustness_controls_and_sensitivity_positive_control(tmp_path: Path):
    """Positive control: 9CKT vs 9NAE, 6YCF:B vs 6YCF:A, monotonic cutoff sweep, and LINK/_struct_conn audit."""
    controls_tsv = tmp_path / "robustness_controls.tsv"
    sens_tsv = tmp_path / "threshold_sensitivity.tsv"
    audit_tsv = tmp_path / "covalent_link_audit.tsv"

    controls_df, sens_df, audit_df = build_all_robustness_tables(
        sources_path=DEFAULT_SOURCES_PATH,
        protocol_path=DEFAULT_PROTOCOL_PATH,
        raw_dir=DEFAULT_RAW_DIR,
        controls_tsv=controls_tsv,
        sensitivity_tsv=sens_tsv,
        covalent_audit_tsv=audit_tsv,
    )

    assert controls_tsv.exists() and sens_tsv.exists() and audit_tsv.exists()
    assert len(controls_df) == 2
    assert set(controls_df["control_id"]) == {"xray_vs_microed_papain", "intra_crystal_bromelain"}

    for _, row in controls_df.iterrows():
        assert row["seq_identity_pct"] >= 99.0
        assert row["global_ca_rmsd_A"] < 1.0
        assert row["core_3res_ca_rmsd_A"] < 0.5
        assert row["max_abs_core_delta_A"] < 0.5

    # Sensitivity sweep: 5 complexes x 4 cutoffs = 20 rows, monotonic non-decreasing contact counts
    assert len(sens_df) == 20
    for sid, grp in sens_df.groupby("structure_id"):
        grp_sorted = grp.sort_values("cutoff_A")
        counts = grp_sorted["contact_count"].tolist()
        assert counts == sorted(counts), f"Non-monotonic contact counts for {sid}: {counts}"
        assert (grp_sorted["core_motifs_detected"] == 3).all(), (
            f"All 3 core motifs should be detected at >= 3.5 A in {sid}"
        )

    # Covalent LINK / _struct_conn audit across all 5 complexes
    assert len(audit_df) == 5
    assert audit_df["has_covalent_record"].all()
    for _, row in audit_df.iterrows():
        if pd.notna(row["record_distance_A"]):
            assert bool(row["within_0p02_A"]) is True, (
                f"Covalent record vs coordinate mismatch in {row['structure_id']}: delta={row['delta_A']}"
            )


def test_missing_atom_is_distinguished_from_no_contact(tmp_path: Path):
    """Negative control: a missing CYS:SG atom must report 'missing_atom', not 'no_contact'."""
    protocol = _load_protocol()
    pdb_text = "\n".join([
        "ATOM      1  N   CYS A  25       0.000   0.000   0.000  1.00 10.00           N",
        "ATOM      2  CA  CYS A  25       1.458   0.000   0.000  1.00 10.00           C",
        "ATOM      3  C   CYS A  25       2.009   1.420   0.000  1.00 10.00           C",
        "ATOM      4  O   CYS A  25       1.251   2.390   0.000  1.00 10.00           O",
        "ATOM      5  N   HIS A 162      10.000   0.000   0.000  1.00 10.00           N",
        "ATOM      6  CA  HIS A 162      11.458   0.000   0.000  1.00 10.00           C",
        "ATOM      7  ND1 HIS A 162      12.000   0.000   0.000  1.00 10.00           N",
        "HETATM    8  C2  E64 A 301       1.500   0.000   1.800  1.00 10.00           C",
        "HETATM    9  O1  E64 A 301       2.000   0.000   2.500  1.00 10.00           O",
        "HETATM   10  O2  E64 A 301       2.500   0.000   3.000  1.00 10.00           O",
        "END",
    ])
    pdb_path = tmp_path / "missing_sg.pdb"
    pdb_path.write_text(pdb_text + "\n", encoding="utf-8")

    residues, ligand = extract_chain_complex(pdb_path, "A", "E64")
    eval_res = audit_core_motifs_at_cutoff(
        residues, ligand, protocol["core_contact_motifs"], cutoff=4.0, covalent_cutoff=2.1
    )

    assert eval_res["catalytic_cys_covalent"]["status"] == "missing_atom"
    assert eval_res["catalytic_his_dyad"]["status"] == "no_contact"
    assert eval_res["oxyanion_hole_gln"]["status"] == "missing_atom"


def test_altloc_conformer_handled_deterministically_without_double_counting(tmp_path: Path):
    """Negative/edge control: disordered altloc atoms must pick highest occupancy without double-counting."""
    pdb_text = "\n".join([
        "ATOM      1  N   CYS A  25       0.000   0.000   0.000  1.00 10.00           N",
        "ATOM      2  CA  CYS A  25       1.458   0.000   0.000  1.00 10.00           C",
        "ATOM      3  SG ACYS A  25       2.000   0.000   0.000  0.70 10.00           S",
        "ATOM      4  SG BCYS A  25       8.000   0.000   0.000  0.30 10.00           S",
        "HETATM    5  C2  E64 A 301       3.800   0.000   0.000  1.00 10.00           C",
        "END",
    ])
    pdb_path = tmp_path / "altloc_cys.pdb"
    pdb_path.write_text(pdb_text + "\n", encoding="utf-8")

    residues, ligand = extract_chain_complex(pdb_path, "A", "E64")
    df, altloc_count = compute_raw_contacts(residues, ligand, cutoff=4.0, covalent_cutoff=2.1)

    assert len(df) == 1, "Disordered residue with altloc A/B must not be double-counted."
    assert altloc_count == 1
    assert bool(df.iloc[0]["has_altloc"]) is True
    assert df.iloc[0]["min_distance_A"] == 1.8
    assert bool(df.iloc[0]["is_covalent_range"]) is True


def test_covalent_link_audit_handles_blank_optional_distance(tmp_path: Path):
    """Edge control: a PDB LINK record with an omitted optional distance field must not fail."""
    pdb_text = "\n".join([
        "LINK         SG  CYS A  25                 C2  E64 A 301     1555   1555",
        "ATOM      1  CA  CYS A  25       0.000   0.000   0.000  1.00 10.00           C",
        "ATOM      2  SG  CYS A  25       1.800   0.000   0.000  1.00 10.00           S",
        "HETATM    3  C2  E64 A 301       3.600   0.000   0.000  1.00 10.00           C",
        "END",
    ])
    pdb_path = tmp_path / "blank_link_dist.pdb"
    pdb_path.write_text(pdb_text + "\n", encoding="utf-8")

    row = audit_covalent_link_record(pdb_path, "A", ligand_code="E64")
    assert row["has_covalent_record"] is True
    assert row["record_distance_A"] is None
    assert row["coord_distance_A"] == 1.8
    assert row["delta_A"] is None
    assert row["within_0p02_A"] is None
