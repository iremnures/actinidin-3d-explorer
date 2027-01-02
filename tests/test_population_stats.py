import subprocess
from pathlib import Path
import pandas as pd


def test_pmc3252086_r_population_statistics(tmp_path: Path):
    """Positive control: base-R script reproduces PMC3252086 Table I & II statistics."""
    out_tsv = tmp_path / "pmc3252086_population_stats.tsv"
    res = subprocess.run(
        ["Rscript", "scripts/pmc3252086_stats.R", str(out_tsv)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert out_tsv.exists(), f"R script did not create output TSV. stderr={res.stderr}"

    df = pd.read_csv(out_tsv, sep="\t").set_index("analysis_id")
    assert len(df) == 3

    mend = df.loc["mendelian_segregation_table1"]
    assert int(mend["n_plants"]) == 272
    assert float(mend["p_value"]) > 0.05

    pre = df.loc["ke801_D0_pre_sequencing_table2"]
    assert int(pre["n_plants"]) == 133
    assert int(pre["concordant_n"]) == 130
    assert abs(float(pre["concordance_pct"]) - 97.74) <= 0.01
    assert float(pre["p_value"]) < 1e-30

    post = df.loc["functional_ACT1A2_post_sequencing_table2"]
    assert int(post["n_plants"]) == 133
    assert int(post["concordant_n"]) == 133
    assert float(post["concordance_pct"]) == 100.0
    assert float(post["sensitivity_pct"]) == 100.0
    assert float(post["specificity_pct"]) == 100.0
    assert float(post["p_value"]) < 1e-35
