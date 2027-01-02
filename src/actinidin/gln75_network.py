from pathlib import Path
import pandas as pd
import yaml
from Bio.PDB import PDBParser

DEFAULT_PDB_PATH = Path("data/raw/1AEC.pdb")
DEFAULT_PROTOCOL_PATH = Path("configs/protocol.yaml")
DEFAULT_OUTPUT_TSV = Path("data/processed/gln75_network.tsv")


def _classify_contact(seq_sep: int) -> tuple[str, str]:
    if seq_sep == -4:
        return (
            "helix_i_minus_4",
            "Backbone amide N-H donor (absent in Pro75) interacts with i-4 carbonyl oxygen",
        )
    if seq_sep == 4:
        return (
            "helix_i_plus_4",
            "Backbone carbonyl oxygen interacts with i+4 amide along the Thr71-Asn79 alpha-helix",
        )
    if abs(seq_sep) >= 10:
        return (
            "tertiary_long_range",
            "Long-range side-chain packing across secondary-structure elements",
        )
    return (
        "local_helix_neighbor",
        "Local intra-helix packing contact",
    )


def compute_residue_contact_network(
    pdb_path: Path = DEFAULT_PDB_PATH,
    chain_id: str = "A",
    target_res_num: int = 75,
    cutoff: float | None = None,
    protocol_path: Path = DEFAULT_PROTOCOL_PATH,
    exclude_peptide_neighbors: bool = True,
) -> pd.DataFrame:
    """Compute intra-protein heavy-atom contacts around target_res_num (default: Gln75 in 1AEC:A)."""
    if cutoff is None:
        protocol = yaml.safe_load(protocol_path.read_text(encoding="utf-8"))
        cutoff = float(protocol["contact_cutoff_A"])

    structure = PDBParser(QUIET=True).get_structure(pdb_path.stem, str(pdb_path))
    model = structure[0]
    if chain_id not in model:
        raise ValueError(f"Chain '{chain_id}' not found in {pdb_path.name}.")

    residues = [res for res in model[chain_id] if res.id[0] == " "]
    by_num = {int(res.id[1]): res for res in residues}
    if target_res_num not in by_num:
        raise ValueError(
            f"Target residue {target_res_num} not found in {pdb_path.name} chain '{chain_id}'."
        )

    target_res = by_num[target_res_num]
    target_label = f"{target_res.resname.strip()}{target_res_num}"
    target_atoms = [a for a in target_res if a.element != "H"]

    rows = []
    for res in residues:
        res_num = int(res.id[1])
        seq_sep = res_num - target_res_num
        if seq_sep == 0:
            continue
        if exclude_peptide_neighbors and abs(seq_sep) == 1:
            continue

        other_atoms = [a for a in res if a.element != "H"]
        if not other_atoms:
            continue

        min_dist = float("inf")
        best_pair = ("", "")
        for t_atom in target_atoms:
            for o_atom in other_atoms:
                dist = float(t_atom - o_atom)
                if dist < min_dist:
                    min_dist = dist
                    best_pair = (t_atom.get_name().strip(), o_atom.get_name().strip())

        if min_dist <= cutoff:
            contact_class, note = _classify_contact(seq_sep)
            res_name = res.resname.strip()
            rows.append({
                "structure_id": f"{pdb_path.stem}:{chain_id}",
                "target_residue": target_label,
                "neighbor_res_name": res_name,
                "neighbor_res_num": res_num,
                "neighbor_label": f"{res_name}{res_num}",
                "seq_separation": seq_sep,
                "target_atom": best_pair[0],
                "neighbor_atom": best_pair[1],
                "min_distance_A": round(min_dist, 3),
                "contact_class": contact_class,
                "hypothesis_note": note,
            })

    df = pd.DataFrame(rows).sort_values("min_distance_A").reset_index(drop=True)
    return df


def build_gln75_network_table(
    pdb_path: Path = DEFAULT_PDB_PATH,
    protocol_path: Path = DEFAULT_PROTOCOL_PATH,
    output_tsv: Path | None = DEFAULT_OUTPUT_TSV,
) -> pd.DataFrame:
    """Compute the 1AEC:A Gln75 local contact network and optionally save to TSV."""
    df = compute_residue_contact_network(
        pdb_path=pdb_path,
        chain_id="A",
        target_res_num=75,
        protocol_path=protocol_path,
        exclude_peptide_neighbors=True,
    )
    if output_tsv is not None:
        output_tsv.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(output_tsv, sep="\t", index=False)
    return df


def main() -> pd.DataFrame:
    df = build_gln75_network_table()
    print("=== 1AEC:A GLN75 LOCAL CONTACT NETWORK (<= 4.0 A, EXCL. PEPTIDE NEIGHBORS) ===")
    print(df.drop(columns=["hypothesis_note"]).to_string(index=False))
    return df


if __name__ == "__main__":
    main()
