from pathlib import Path
import pandas as pd
import yaml

DEFAULT_CONTACTS_PATH = Path("data/processed/all_e64_contacts.tsv")
DEFAULT_PROTOCOL_PATH = Path("configs/protocol.yaml")
DEFAULT_OUTPUT_PATH = Path("data/processed/core_e64_contacts.tsv")
REFERENCE_STRUCTURE_ID = "1AEC:A"

REQUIRED_COLUMNS = {
    "pdb_id",
    "enzyme",
    "organism",
    "chain",
    "res_name",
    "res_num",
    "protein_atom",
    "ligand_atom",
    "min_distance_A",
    "is_covalent_range",
}


def extract_core_contacts(
    contacts_df: pd.DataFrame,
    protocol: dict,
    reference_structure_id: str = REFERENCE_STRUCTURE_ID,
) -> pd.DataFrame:
    """Build a residue-number-agnostic core contact comparison table across complexes."""
    missing_cols = REQUIRED_COLUMNS - set(contacts_df.columns)
    if missing_cols:
        raise ValueError(f"Contacts table is missing required columns: {sorted(missing_cols)}")

    motifs = protocol.get("core_contact_motifs")
    if not motifs:
        raise ValueError("Protocol config must define a non-empty 'core_contact_motifs' list.")

    contact_cutoff = float(protocol["contact_cutoff_A"])
    covalent_cutoff = float(protocol["covalent_cutoff_A"])

    structures = list(
        contacts_df[["pdb_id", "chain"]].drop_duplicates().itertuples(index=False, name=None)
    )
    if not structures:
        raise ValueError("Contacts table contains no structures.")

    structure_ids = [f"{pdb_id}:{chain}" for pdb_id, chain in structures]
    if reference_structure_id not in structure_ids:
        raise ValueError(
            f"Reference structure '{reference_structure_id}' not found in contacts table."
        )

    rows = []
    for motif in motifs:
        core_role = motif["core_role"]
        atom_pair = motif["atom_pair"]
        res_name = motif["res_name"]
        protein_atom = motif["protein_atom"]
        ligand_atom = motif["ligand_atom"]

        motif_rows = []
        ref_distance = None

        for pdb_id, chain in structures:
            structure_id = f"{pdb_id}:{chain}"
            matches = contacts_df[
                (contacts_df["pdb_id"] == pdb_id)
                & (contacts_df["chain"] == chain)
                & (contacts_df["res_name"] == res_name)
                & (contacts_df["protein_atom"] == protein_atom)
                & (contacts_df["ligand_atom"] == ligand_atom)
            ]
            if len(matches) != 1:
                raise ValueError(
                    f"Expected exactly 1 match for {structure_id} motif "
                    f"'{core_role}' ({atom_pair}), found {len(matches)}."
                )

            match = matches.iloc[0]
            min_dist = round(float(match["min_distance_A"]), 3)
            if min_dist > contact_cutoff:
                raise ValueError(
                    f"Core contact {structure_id} ({atom_pair}) exceeds "
                    f"contact_cutoff_A ({min_dist} > {contact_cutoff})."
                )

            is_covalent = min_dist <= covalent_cutoff
            if bool(match["is_covalent_range"]) != is_covalent:
                raise ValueError(
                    f"Inconsistent is_covalent_range flag for {structure_id} ({atom_pair}) "
                    f"at {min_dist} A (covalent_cutoff_A={covalent_cutoff})."
                )

            if structure_id == reference_structure_id:
                ref_distance = min_dist

            res_num = int(match["res_num"])
            motif_rows.append({
                "core_role": core_role,
                "atom_pair": atom_pair,
                "pdb_id": pdb_id,
                "chain": chain,
                "enzyme": match["enzyme"],
                "organism": match["organism"],
                "res_name": res_name,
                "res_num": res_num,
                "residue_label": f"{res_name}{res_num}",
                "protein_atom": protein_atom,
                "ligand_atom": ligand_atom,
                "min_distance_A": min_dist,
                "delta_vs_1AEC_A": 0.0,
                "is_covalent_range": is_covalent,
                "interaction_type": (
                    "covalent_range_contact" if is_covalent else "close_heavy_atom_contact"
                ),
            })

        for row in motif_rows:
            delta = round(row["min_distance_A"] - ref_distance, 3)
            row["delta_vs_1AEC_A"] = 0.0 if delta == 0.0 else delta
            rows.append(row)

    return pd.DataFrame(rows)


def build_core_contacts_table(
    contacts_path: Path = DEFAULT_CONTACTS_PATH,
    protocol_path: Path = DEFAULT_PROTOCOL_PATH,
    output_path: Path | None = None,
    reference_structure_id: str = REFERENCE_STRUCTURE_ID,
) -> pd.DataFrame:
    """Load processed contacts and protocol YAML, build the 3x3 core table, and optionally save TSV."""
    contacts_df = pd.read_csv(contacts_path, sep="\t")
    protocol = yaml.safe_load(protocol_path.read_text(encoding="utf-8"))
    core_df = extract_core_contacts(
        contacts_df,
        protocol,
        reference_structure_id=reference_structure_id,
    )
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        core_df.to_csv(output_path, sep="\t", index=False)
    return core_df


def main() -> pd.DataFrame:
    core_df = build_core_contacts_table(
        contacts_path=DEFAULT_CONTACTS_PATH,
        protocol_path=DEFAULT_PROTOCOL_PATH,
        output_path=DEFAULT_OUTPUT_PATH,
    )
    print("=== 3x3 CORE E-64 CONTACT COMPARISON ===")
    print(core_df.to_string(index=False))
    return core_df


if __name__ == "__main__":
    main()
