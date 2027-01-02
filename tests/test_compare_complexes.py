import pandas as pd
from actinidin.compare_complexes import main


def test_all_three_enzymes_have_covalent_cys_contact():
    main()
    df = pd.read_csv("data/processed/all_e64_contacts.tsv", sep="\t")
    for pdb_id in ["1AEC", "6YCF", "9NAE"]:
        sub = df[df["pdb_id"] == pdb_id]
        assert len(sub) >= 10, f"Fewer contacts than expected found for {pdb_id}"
        cov = sub[(sub["res_name"] == "CYS") & sub["is_covalent_range"]]
        assert len(cov) == 1, f"Covalent CYS contact not found in {pdb_id}"
