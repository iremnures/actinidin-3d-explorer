import csv
import json
from pathlib import Path


def main() -> Path:
    """Export processed contact and variant tables into web/data/bundle.json."""
    root = Path(__file__).resolve().parent
    processed = root / "data" / "processed"
    boolean = {"True": True, "False": False}

    def _opt_float(val: str):
        val = (val or "").strip()
        return float(val) if val else None

    def _opt_bool(val: str):
        val = (val or "").strip()
        return boolean[val] if val in boolean else None

    bundle = {
        "schema_version": 4,
        "structures": {},
        "variants": [],
        "core_contacts": [],
        "superpositions": [],
        "gln75_network": [],
        "population_stats": [],
        "robustness": {
            "controls": [],
            "threshold_sensitivity": [],
            "covalent_links": [],
        },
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

    controls_path = processed / "robustness_controls.tsv"
    if controls_path.exists():
        with controls_path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file, delimiter="\t"):
                bundle["robustness"]["controls"].append({
                    "control_id": row["control_id"],
                    "control_label": row["control_label"],
                    "ref_structure_id": row["ref_structure_id"],
                    "mobile_structure_id": row["mobile_structure_id"],
                    "aligned_ca_pairs": int(row["aligned_ca_pairs"]),
                    "seq_identity_pct": float(row["seq_identity_pct"]),
                    "global_ca_rmsd_A": float(row["global_ca_rmsd_A"]),
                    "pocket_ca_pairs": int(row["pocket_ca_pairs"]),
                    "pocket_ca_rmsd_A": _opt_float(row["pocket_ca_rmsd_A"]),
                    "core_3res_ca_rmsd_A": _opt_float(row["core_3res_ca_rmsd_A"]),
                    "delta_cys_A": float(row["delta_cys_A"]),
                    "delta_his_A": float(row["delta_his_A"]),
                    "delta_gln_A": float(row["delta_gln_A"]),
                    "max_abs_core_delta_A": float(row["max_abs_core_delta_A"]),
                })

    sens_path = processed / "threshold_sensitivity.tsv"
    if sens_path.exists():
        with sens_path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file, delimiter="\t"):
                bundle["robustness"]["threshold_sensitivity"].append({
                    "structure_id": row["structure_id"],
                    "pdb_id": row["pdb_id"],
                    "chain": row["chain"],
                    "enzyme": row["enzyme"],
                    "cutoff_A": float(row["cutoff_A"]),
                    "contact_count": int(row["contact_count"]),
                    "altloc_residues_in_pocket": int(row["altloc_residues_in_pocket"]),
                    "core_motifs_detected": int(row["core_motifs_detected"]),
                    "cys_status": row["cys_status"],
                    "cys_dist_A": _opt_float(row["cys_dist_A"]),
                    "his_status": row["his_status"],
                    "his_dist_A": _opt_float(row["his_dist_A"]),
                    "gln_status": row["gln_status"],
                    "gln_dist_A": _opt_float(row["gln_dist_A"]),
                })

    audit_path = processed / "covalent_link_audit.tsv"
    if audit_path.exists():
        with audit_path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file, delimiter="\t"):
                bundle["robustness"]["covalent_links"].append({
                    "structure_id": row["structure_id"],
                    "pdb_id": row["pdb_id"],
                    "chain": row["chain"],
                    "enzyme": row["enzyme"],
                    "residue_label": row["residue_label"] or None,
                    "atom_pair": row["atom_pair"],
                    "record_source": row["record_source"],
                    "has_covalent_record": boolean[row["has_covalent_record"]],
                    "record_distance_A": _opt_float(row["record_distance_A"]),
                    "coord_distance_A": _opt_float(row["coord_distance_A"]),
                    "delta_A": _opt_float(row["delta_A"]),
                    "within_0p02_A": _opt_bool(row["within_0p02_A"]),
                })

    gln75_path = processed / "gln75_network.tsv"
    if gln75_path.exists():
        with gln75_path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file, delimiter="\t"):
                bundle["gln75_network"].append({
                    "structure_id": row["structure_id"],
                    "target_residue": row["target_residue"],
                    "neighbor_res_name": row["neighbor_res_name"],
                    "neighbor_res_num": int(row["neighbor_res_num"]),
                    "neighbor_label": row["neighbor_label"],
                    "seq_separation": int(row["seq_separation"]),
                    "target_atom": row["target_atom"],
                    "neighbor_atom": row["neighbor_atom"],
                    "min_distance_A": float(row["min_distance_A"]),
                    "contact_class": row["contact_class"],
                    "hypothesis_note": row["hypothesis_note"],
                })

    pop_path = processed / "pmc3252086_population_stats.tsv"
    if pop_path.exists():
        with pop_path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file, delimiter="\t"):
                bundle["population_stats"].append({
                    "analysis_id": row["analysis_id"],
                    "description": row["description"],
                    "n_plants": int(row["n_plants"]),
                    "test_method": row["test_method"],
                    "p_value": float(row["p_value"]),
                    "concordant_n": int(row["concordant_n"]) if row["concordant_n"].strip() else None,
                    "concordance_pct": _opt_float(row["concordance_pct"]),
                    "concordance_ci95_low_pct": _opt_float(row["concordance_ci95_low_pct"]),
                    "concordance_ci95_high_pct": _opt_float(row["concordance_ci95_high_pct"]),
                    "sensitivity_pct": _opt_float(row["sensitivity_pct"]),
                    "specificity_pct": _opt_float(row["specificity_pct"]),
                    "ppv_pct": _opt_float(row["ppv_pct"]),
                    "npv_pct": _opt_float(row["npv_pct"]),
                })

    output = root / "web" / "data" / "bundle.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(bundle, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    for structure_id, structure in bundle["structures"].items():
        print(f"{structure_id} — {len(structure['contacts'])} contacts")
    print(f"Variant count — {len(bundle['variants'])}")
    print(f"Core contacts — {len(bundle['core_contacts'])}")
    print(f"Superpositions — {len(bundle['superpositions'])}")
    print(f"Gln75 network contacts — {len(bundle['gln75_network'])}")
    print(f"Population stats rows — {len(bundle['population_stats'])}")
    print(f"Robustness controls — {len(bundle['robustness']['controls'])}")
    print(f"Threshold sensitivity rows — {len(bundle['robustness']['threshold_sensitivity'])}")
    print(f"Covalent link audits — {len(bundle['robustness']['covalent_links'])}")
    print(f"Written file — {output.relative_to(root)}")
    return output


if __name__ == "__main__":
    main()
