from pathlib import Path
from actinidin.map_variants import map_yellowa_to_1aec


def test_s68g_and_p75q_mapped_correctly():
    df, n_pdb, n_ya = map_yellowa_to_1aec(
        Path("data/raw/1AEC.pdb"),
        Path("data/raw/GU201528_yellowA.faa"),
    )
    labels = set(df["variant_label_YellowA_to_Hayward"])
    assert "S68G" in labels, "S68G variant could not be mapped!"
    assert "P75Q" in labels, "P75Q variant could not be mapped!"

    row68 = df[df["pdb_res_num"] == 68].iloc[0]
    row75 = df[df["pdb_res_num"] == 75].iloc[0]
    assert row68["dist_to_E64_A"] < 4.0, "G68 should be within the active-site contact cutoff"
    assert row75["dist_to_E64_A"] > row68["dist_to_E64_A"], "Q75 should be farther from E-64 than G68"
