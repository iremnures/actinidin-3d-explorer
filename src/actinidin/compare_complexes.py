import json
import platform
from datetime import datetime, timezone
from pathlib import Path
import Bio
import pandas as pd
import yaml
from Bio.PDB import MMCIFParser, PDBParser


def load_any_structure(file_path: Path):
    """Select a PDB or mmCIF parser based on file extension."""
    if file_path.suffix.lower() == ".cif":
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    return parser.get_structure(file_path.stem, str(file_path))


def extract_single_complex_contacts(file_path: Path, ligand_code: str, cutoff: float, covalent_cutoff: float):
    """Select the primary protein chain and its closest ligand copy, then compute heavy-atom contacts."""
    structure = load_any_structure(file_path)
    model = structure[0]

    protein_chains = {}
    ligand_candidates = []

    for chain in model:
        aa_list = [res for res in chain if res.id[0] == " "]
        if aa_list:
            protein_chains[chain.id] = aa_list
        for res in chain:
            if res.resname.strip() == ligand_code:
                heavy_atoms = [a for a in res if a.element != "H"]
                if heavy_atoms:
                    ligand_candidates.append((chain.id, res, heavy_atoms))

    target_chain_id = "A" if "A" in protein_chains else next(iter(protein_chains))
    target_residues = protein_chains[target_chain_id]

    best_ligand = None
    best_dist = float("inf")
    for lig_chain, lig_res, lig_atoms in ligand_candidates:
        d = min(
            float(p_a - l_a)
            for res in target_residues
            for p_a in res if p_a.element != "H"
            for l_a in lig_atoms
        )
        if d < best_dist:
            best_dist = d
            best_ligand = (lig_chain, lig_res, lig_atoms)

    if best_ligand is None:
        raise ValueError(f"Ligand '{ligand_code}' not found in {file_path.name}.")

    _, _, ligand_atoms = best_ligand
    rows = []
    for res in target_residues:
        min_dist = float("inf")
        closest_pair = ("", "")
        for p_atom in res:
            if p_atom.element == "H":
                continue
            for l_atom in ligand_atoms:
                dist = float(p_atom - l_atom)
                if dist < min_dist:
                    min_dist = dist
                    closest_pair = (p_atom.get_name(), l_atom.get_name())
        if min_dist <= cutoff:
            rows.append({
                "pdb_id": file_path.stem,
                "chain": target_chain_id,
                "res_name": res.resname.strip(),
                "res_num": res.id[1],
                "protein_atom": closest_pair[0],
                "ligand_atom": closest_pair[1],
                "min_distance_A": round(min_dist, 3),
                "is_covalent_range": min_dist <= covalent_cutoff,
            })

    df = pd.DataFrame(rows).sort_values("min_distance_A").reset_index(drop=True)
    summary = {
        "pdb_id": file_path.stem,
        "total_protein_chains_in_file": len(protein_chains),
        "selected_chain": target_chain_id,
        "residue_count": len(target_residues),
        "ligand_copies_in_file": len(ligand_candidates),
        "ligand_heavy_atoms": len(ligand_atoms),
        "contact_count": len(df),
        "closest_res": f"{df.iloc[0]['res_name']}{df.iloc[0]['res_num']}",
        "closest_dist_A": float(df.iloc[0]["min_distance_A"]),
    }
    return df, summary


def main():
    sources = yaml.safe_load(Path("configs/sources.yaml").read_text())
    protocol = yaml.safe_load(Path("configs/protocol.yaml").read_text())

    all_dfs = []
    summaries = []

    for entry in sources["structures"]:
        if not entry.get("ligand") or entry.get("role") not in {"primary_complex", "ortholog_complex"}:
            continue
        file_path = Path("data/raw") / f"{entry['pdb_id']}.{entry['format']}"
        df, summary = extract_single_complex_contacts(
            file_path,
            ligand_code=entry["ligand"],
            cutoff=protocol["contact_cutoff_A"],
            covalent_cutoff=protocol["covalent_cutoff_A"],
        )
        df.insert(1, "enzyme", entry["enzyme"])
        df.insert(2, "organism", entry["organism"])
        summary["enzyme"] = entry["enzyme"]
        all_dfs.append(df)
        summaries.append(summary)

    combined = pd.concat(all_dfs, ignore_index=True)
    combined.to_csv("data/processed/all_e64_contacts.tsv", sep="\t", index=False)

    run_log = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": platform.python_version(),
        "biopython_version": Bio.__version__,
        "pandas_version": pd.__version__,
        "protocol": protocol,
        "summaries": summaries,
    }
    Path("data/processed/run_log.json").write_text(json.dumps(run_log, indent=2))

    print("=== THREE FRUIT ENZYMES SUMMARY COMPARISON ===")
    print(pd.DataFrame(summaries).to_string(index=False))
    print("\n=== CLOSEST 5 CONTACTS PER ENZYME ===")
    for enzyme, grp in combined.groupby("enzyme", sort=False):
        print(f"\n--- {enzyme} ---")
        print(grp[["pdb_id", "res_name", "res_num", "protein_atom", "ligand_atom", "min_distance_A", "is_covalent_range"]].head(5).to_string(index=False))


if __name__ == "__main__":
    main()
