from pathlib import Path
import pandas as pd
import pytest
import yaml
from actinidin.core_contacts import (
    DEFAULT_CONTACTS_PATH,
    DEFAULT_PROTOCOL_PATH,
    build_core_contacts_table,
    extract_core_contacts,
)


def _load_protocol() -> dict:
    return yaml.safe_load(DEFAULT_PROTOCOL_PATH.read_text(encoding="utf-8"))


def _synthetic_base_contacts() -> pd.DataFrame:
    return pd.DataFrame([
        {
            "pdb_id": "1AEC",
            "enzyme": "Actinidin",
            "organism": "Actinidia chinensis (Kiwifruit)",
            "chain": "A",
            "res_name": "CYS",
            "res_num": 25,
            "protein_atom": "SG",
            "ligand_atom": "C2",
            "min_distance_A": 1.802,
            "is_covalent_range": True,
        },
        {
            "pdb_id": "1AEC",
            "enzyme": "Actinidin",
            "organism": "Actinidia chinensis (Kiwifruit)",
            "chain": "A",
            "res_name": "HIS",
            "res_num": 162,
            "protein_atom": "ND1",
            "ligand_atom": "O1",
            "min_distance_A": 2.796,
            "is_covalent_range": False,
        },
        {
            "pdb_id": "1AEC",
            "enzyme": "Actinidin",
            "organism": "Actinidia chinensis (Kiwifruit)",
            "chain": "A",
            "res_name": "GLN",
            "res_num": 19,
            "protein_atom": "NE2",
            "ligand_atom": "O2",
            "min_distance_A": 2.907,
            "is_covalent_range": False,
        },
    ])


def test_core_contacts_3x3_positive_control(tmp_path: Path):
    """Positive control: extract the 3x3 conserved E-64 core contacts without hardcoded residue numbers."""
    protocol = _load_protocol()
    out_tsv = tmp_path / "core_e64_contacts.tsv"
    df = build_core_contacts_table(
        contacts_path=DEFAULT_CONTACTS_PATH,
        protocol_path=DEFAULT_PROTOCOL_PATH,
        output_path=out_tsv,
    )

    assert out_tsv.exists(), "Core contacts TSV file was not written."
    assert len(df) == 9, f"Expected 9 rows (3 structures x 3 core motifs), found {len(df)}"
    assert not df.isna().any().any(), "Core contacts table contains missing values."

    assert set(df["pdb_id"]) == {"1AEC", "6YCF", "9NAE"}
    assert set(df["atom_pair"]) == {"Cys:SG-C2", "His:ND1-O1", "Gln:NE2-O2"}
    assert (df.groupby("pdb_id").size() == 3).all()
    assert (df.groupby("atom_pair").size() == 3).all()

    cys_rows = df[df["atom_pair"] == "Cys:SG-C2"]
    assert cys_rows["is_covalent_range"].all()
    assert (cys_rows["interaction_type"] == "covalent_range_contact").all()
    assert (cys_rows["min_distance_A"] >= 1.5).all()
    assert (cys_rows["min_distance_A"] <= protocol["covalent_cutoff_A"]).all()

    non_cov_rows = df[df["atom_pair"] != "Cys:SG-C2"]
    assert (~non_cov_rows["is_covalent_range"]).all()
    assert (non_cov_rows["interaction_type"] == "close_heavy_atom_contact").all()
    assert (non_cov_rows["min_distance_A"] > protocol["covalent_cutoff_A"]).all()
    assert (non_cov_rows["min_distance_A"] <= protocol["contact_cutoff_A"]).all()

    ref_rows = df[df["pdb_id"] == "1AEC"]
    assert (ref_rows["delta_vs_1AEC_A"] == 0.0).all()

    expected_labels = {
        ("1AEC", "Cys:SG-C2"): "CYS25",
        ("1AEC", "His:ND1-O1"): "HIS162",
        ("1AEC", "Gln:NE2-O2"): "GLN19",
        ("6YCF", "Cys:SG-C2"): "CYS26",
        ("6YCF", "His:ND1-O1"): "HIS158",
        ("6YCF", "Gln:NE2-O2"): "GLN20",
        ("9NAE", "Cys:SG-C2"): "CYS25",
        ("9NAE", "His:ND1-O1"): "HIS159",
        ("9NAE", "Gln:NE2-O2"): "GLN19",
    }
    observed_labels = {
        (row["pdb_id"], row["atom_pair"]): row["residue_label"]
        for _, row in df.iterrows()
    }
    assert observed_labels == expected_labels


def test_core_contacts_ignores_non_core_same_residue_atom_pair():
    """A non-core contact from the same residue type (e.g., CYS O-O2) must not be selected."""
    protocol = _load_protocol()
    df_in = pd.concat(
        [
            _synthetic_base_contacts(),
            pd.DataFrame([
                {
                    "pdb_id": "1AEC",
                    "enzyme": "Actinidin",
                    "organism": "Actinidia chinensis (Kiwifruit)",
                    "chain": "A",
                    "res_name": "CYS",
                    "res_num": 22,
                    "protein_atom": "O",
                    "ligand_atom": "O2",
                    "min_distance_A": 3.779,
                    "is_covalent_range": False,
                }
            ]),
        ],
        ignore_index=True,
    )

    core_df = extract_core_contacts(df_in, protocol)
    assert len(core_df) == 3
    cys_row = core_df[core_df["atom_pair"] == "Cys:SG-C2"].iloc[0]
    assert cys_row["residue_label"] == "CYS25"


def test_core_contacts_raises_on_missing_motif():
    """Missing a required core contact motif must raise ValueError."""
    protocol = _load_protocol()
    df_in = _synthetic_base_contacts().iloc[:2].copy()

    with pytest.raises(ValueError, match="Expected exactly 1 match"):
        extract_core_contacts(df_in, protocol)


def test_core_contacts_raises_on_duplicate_motif():
    """Duplicate matches for the same core contact motif in one structure must raise ValueError."""
    protocol = _load_protocol()
    base = _synthetic_base_contacts()
    duplicate_cys = base.iloc[[0]].copy()
    duplicate_cys["res_num"] = 99
    df_in = pd.concat([base, duplicate_cys], ignore_index=True)

    with pytest.raises(ValueError, match="Expected exactly 1 match"):
        extract_core_contacts(df_in, protocol)
