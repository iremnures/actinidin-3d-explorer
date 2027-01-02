import csv
import json
from pathlib import Path


def main() -> Path:
    """Export processed contact and variant tables into web/data/bundle.json."""
    root = Path(__file__).resolve().parent
    processed = root / "data" / "processed"
    boolean = {"True": True, "False": False}

    bundle = {
        "schema_version": 2,
        "structures": {},
        "variants": [],
        "core_contacts": [],
        "superpositions": [],
    }

    with (processed / "all_e64_contacts.tsv").open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            structure_id = f"{row['pdb_id']}:{row['chain']}"
            structure = bundle["structures"].setdefault(structure_id, {
                "pdb_id": row["pdb_id"],
                "chain": row["chain"],
                "enzyme": row["enzyme"],
                "organism": row["organism"],
                "contacts": [],
            })
            structure["contacts"].append({
                "res_name": row["res_name"],
                "res_num": int(row["res_num"]),
                "protein_atom": row["protein_atom"],
                "ligand_atom": row["ligand_atom"],
                "min_distance_A": float(row["min_distance_A"]),
                "is_covalent_range": boolean[row["is_covalent_range"]],
            })

    with (processed / "hayward_vs_yellowA_variants.tsv").open(
        encoding="utf-8", newline=""
    ) as file:
        for row in csv.DictReader(file, delimiter="\t"):
            bundle["variants"].append({
                "reference_structure_id": "1AEC:A",
                "pdb_res_num": int(row["pdb_res_num"]),
                "hayward_1AEC_aa": row["hayward_1AEC_aa"],
                "yellowA_GU201528_aa": row["yellowA_GU201528_aa"],
                "yellowA_precursor_pos": int(row["yellowA_precursor_pos"]),
                "variant_label_YellowA_to_Hayward": row["variant_label_YellowA_to_Hayward"],
                "dist_to_E64_A": float(row["dist_to_E64_A"]),
                "dist_to_Cys25_A": float(row["dist_to_Cys25_A"]),
                "direct_E64_contact_4A": boolean[row["direct_E64_contact_4A"]],
            })

    with (processed / "core_e64_contacts.tsv").open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            bundle["core_contacts"].append({
                "core_role": row["core_role"],
                "atom_pair": row["atom_pair"],
                "pdb_id": row["pdb_id"],
                "chain": row["chain"],
                "structure_id": f"{row['pdb_id']}:{row['chain']}",
                "enzyme": row["enzyme"],
                "organism": row["organism"],
                "res_name": row["res_name"],
                "res_num": int(row["res_num"]),
                "residue_label": row["residue_label"],
                "protein_atom": row["protein_atom"],
                "ligand_atom": row["ligand_atom"],
                "min_distance_A": float(row["min_distance_A"]),
                "delta_vs_1AEC_A": float(row["delta_vs_1AEC_A"]),
                "is_covalent_range": boolean[row["is_covalent_range"]],
                "interaction_type": row["interaction_type"],
            })

    with (processed / "superposition_rmsd.tsv").open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            bundle["superpositions"].append({
                "ref_structure_id": row["ref_structure_id"],
                "mobile_structure_id": row["mobile_structure_id"],
                "pdb_id": row["pdb_id"],
                "chain": row["chain"],
                "enzyme": row["enzyme"],
                "organism": row["organism"],
                "aligned_ca_pairs": int(row["aligned_ca_pairs"]),
                "seq_identity_pct": float(row["seq_identity_pct"]),
                "global_ca_rmsd_A": float(row["global_ca_rmsd_A"]),
                "pocket_ca_pairs": int(row["pocket_ca_pairs"]),
                "pocket_ca_rmsd_A": float(row["pocket_ca_rmsd_A"]),
                "core_3res_ca_rmsd_A": float(row["core_3res_ca_rmsd_A"]),
                "aligned_pdb_web_path": row["aligned_pdb_web_path"],
            })

    output = root / "web" / "data" / "bundle.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(bundle, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    for structure_id, structure in bundle["structures"].items():
        print(f"{structure_id} — {len(structure['contacts'])} contacts")
    print(f"Variant count — {len(bundle['variants'])}")
    print(f"Core contacts — {len(bundle['core_contacts'])}")
    print(f"Superpositions — {len(bundle['superpositions'])}")
    print(f"Written file — {output.relative_to(root)}")
    return output


if __name__ == "__main__":
    main()
