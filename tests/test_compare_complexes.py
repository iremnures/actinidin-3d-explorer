from pathlib import Path
import pandas as pd
from actinidin.compare_complexes import main


def test_all_three_enzymes_have_covalent_cys_contact():
    main()
    df = pd.read_csv("data/processed/all_e64_contacts.tsv", sep="\t")
    for pdb_id in ["1AEC", "6YCF", "9NAE"]:
        sub = df[df["pdb_id"] == pdb_id]
        assert len(sub) >= 10, f"{pdb_id} icin beklenenden az temas bulundu"
        cov = sub[(sub["res_name"] == "CYS") & (sub["is_covalent_range"] == True)]
        assert len(cov) == 1, f"{pdb_id} icinde kovalent CYS bagi bulunamadi"
