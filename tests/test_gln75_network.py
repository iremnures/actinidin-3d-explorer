from pathlib import Path
import pytest
from actinidin.gln75_network import (
    DEFAULT_PDB_PATH,
    DEFAULT_PROTOCOL_PATH,
    build_gln75_network_table,
    compute_residue_contact_network,
)


def test_gln75_local_network_positive_control(tmp_path: Path):
    """Positive control: Gln75 in 1AEC:A shows i-4 (Thr71), i+4 (Asn79), and tertiary (Tyr113) contacts."""
    out_tsv = tmp_path / "gln75_network.tsv"
    df = build_gln75_network_table(
        pdb_path=DEFAULT_PDB_PATH,
        protocol_path=DEFAULT_PROTOCOL_PATH,
        output_tsv=out_tsv,
    )

    assert out_tsv.exists()
    assert (df["target_residue"] == "GLN75").all()
    assert (df["min_distance_A"] <= 4.0).all()

    # Peptide-bond neighbors (Phe74, Phe76) must be excluded
    neighbor_nums = set(df["neighbor_res_num"])
    assert 74 not in neighbor_nums and 76 not in neighbor_nums

    by_num = df.set_index("neighbor_res_num")
    assert 71 in by_num.index
    assert by_num.loc[71, "neighbor_label"] == "THR71"
    assert by_num.loc[71, "contact_class"] == "helix_i_minus_4"
    assert by_num.loc[71, "target_atom"] == "N"
    assert by_num.loc[71, "neighbor_atom"] == "O"
    assert abs(float(by_num.loc[71, "min_distance_A"]) - 2.920) <= 0.01

    assert 79 in by_num.index
    assert by_num.loc[79, "neighbor_label"] == "ASN79"
    assert by_num.loc[79, "contact_class"] == "helix_i_plus_4"
    assert abs(float(by_num.loc[79, "min_distance_A"]) - 2.906) <= 0.01

    assert 113 in by_num.index
    assert by_num.loc[113, "neighbor_label"] == "TYR113"
    assert by_num.loc[113, "contact_class"] == "tertiary_long_range"
    assert by_num.loc[113, "target_atom"] == "NE2"
    assert abs(float(by_num.loc[113, "min_distance_A"]) - 3.398) <= 0.01


def test_gln75_network_raises_on_invalid_residue():
    """Negative control: requesting a non-existent residue number must raise ValueError."""
    with pytest.raises(ValueError, match="Target residue 999 not found"):
        compute_residue_contact_network(
            pdb_path=DEFAULT_PDB_PATH,
            chain_id="A",
            target_res_num=999,
            protocol_path=DEFAULT_PROTOCOL_PATH,
        )
