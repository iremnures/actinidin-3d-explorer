from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import Chain, Model, PDBIO, Structure, Superimposer
from Bio.SeqUtils import seq1
from actinidin.compare_complexes import load_any_structure

DEFAULT_SOURCES_PATH = Path("configs/sources.yaml")
DEFAULT_CONTACTS_PATH = Path("data/processed/all_e64_contacts.tsv")
DEFAULT_CORE_CONTACTS_PATH = Path("data/processed/core_e64_contacts.tsv")
DEFAULT_RAW_DIR = Path("data/raw")
DEFAULT_OUTPUT_TSV = Path("data/processed/superposition_rmsd.tsv")
DEFAULT_ALIGNED_DIR = Path("web/data/structures/aligned")


def _extract_chain_and_ligand(file_path: Path, chain_id: str, ligand_code: str):
    """Extract standard protein residues for chain_id and its closest ligand copy."""
    structure = load_any_structure(file_path)
    model = structure[0]

    if chain_id not in model:
        raise ValueError(f"Chain '{chain_id}' not found in {file_path.name}.")

    target_chain = model[chain_id]
    protein_residues = [res for res in target_chain if res.id[0] == " "]
    if not protein_residues:
        raise ValueError(f"Chain '{chain_id}' in {file_path.name} contains no standard protein residues.")

    ligand_candidates = []
    for chain in model:
        for res in chain:
            if res.resname.strip() == ligand_code:
                heavy_atoms = [a for a in res if a.element != "H"]
                if heavy_atoms:
                    ligand_candidates.append((res, heavy_atoms))

    if not ligand_candidates:
        raise ValueError(f"Ligand '{ligand_code}' not found in {file_path.name}.")

    best_ligand = None
    best_dist = float("inf")
    for lig_res, lig_atoms in ligand_candidates:
        dist = min(
            float(p_atom - l_atom)
            for res in protein_residues
            for p_atom in res
            if p_atom.element != "H"
            for l_atom in lig_atoms
        )
        if dist < best_dist:
            best_dist = dist
            best_ligand = lig_res

    return structure, protein_residues, best_ligand


def _align_ca_atoms(ref_residues: list, mob_residues: list):
    """Globally align mature protein sequences and collect matched C-alpha atom pairs."""
    ref_seq = "".join(seq1(res.resname) for res in ref_residues)
    mob_seq = "".join(seq1(res.resname) for res in mob_residues)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    best_aln = aligner.align(ref_seq, mob_seq)[0]
    ref_blocks, mob_blocks = best_aln.aligned

    paired = []
    identical = 0
    total_aligned = 0
    for (r_start, r_end), (m_start, m_end) in zip(ref_blocks, mob_blocks):
        for offset in range(r_end - r_start):
            r_idx = r_start + offset
            m_idx = m_start + offset
            total_aligned += 1
            if ref_seq[r_idx] == mob_seq[m_idx]:
                identical += 1
            r_res = ref_residues[r_idx]
            m_res = mob_residues[m_idx]
            if "CA" in r_res and "CA" in m_res:
                paired.append((r_res, m_res, r_res["CA"], m_res["CA"]))

    if len(paired) < 3:
        raise ValueError(f"Too few aligned C-alpha pairs ({len(paired)}) for 3D superposition.")

    seq_identity_pct = round((identical / total_aligned) * 100.0, 2) if total_aligned else 0.0
    return paired, seq_identity_pct


def _compute_pair_rmsd(atom_pairs: list[tuple]) -> float:
    """Compute coordinate RMSD (Angstroms) over an already-superimposed list of atom pairs."""
    if not atom_pairs:
        raise ValueError("Cannot compute RMSD on an empty atom-pair list.")
    sq_dists = [
        float(np.sum((ref_atom.get_coord() - mob_atom.get_coord()) ** 2))
        for ref_atom, mob_atom in atom_pairs
    ]
    return float(np.sqrt(np.mean(sq_dists)))


def _write_clean_complex_pdb(
    protein_residues: list,
    ligand_res,
    chain_id: str,
    output_path: Path,
) -> None:
    """Write a clean single-chain + single-ligand PDB file for lightweight 3Dmol.js rendering."""
    out_struct = Structure.Structure(output_path.stem)
    out_model = Model.Model(0)
    out_chain = Chain.Chain(chain_id)

    for res in protein_residues:
        out_chain.add(res.copy())

    lig_copy = ligand_res.copy()
    lig_copy.id = (f"H_{ligand_res.resname.strip()}", 901, " ")
    out_chain.add(lig_copy)

    out_model.add(out_chain)
    out_struct.add(out_model)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(out_struct)
    io.save(str(output_path))


def superimpose_complex_onto_reference(
    ref_path: Path,
    mobile_path: Path,
    ref_chain: str = "A",
    mobile_chain: str = "A",
    ligand_code: str = "E64",
    pocket_ref_resnums: set[int] | None = None,
    core_resnum_pairs: list[tuple[int, int]] | None = None,
    output_pdb: Path | None = None,
) -> dict:
    """Superimpose mobile protein+ligand onto reference using sequence-aligned C-alpha atoms."""
    _, ref_residues, _ = _extract_chain_and_ligand(ref_path, ref_chain, ligand_code)
    _, mob_residues, mob_ligand = _extract_chain_and_ligand(mobile_path, mobile_chain, ligand_code)

    paired, seq_identity_pct = _align_ca_atoms(ref_residues, mob_residues)
    ref_ca = [item[2] for item in paired]
    mob_ca = [item[3] for item in paired]

    sup = Superimposer()
    sup.set_atoms(ref_ca, mob_ca)

    atoms_to_move = [atom for res in mob_residues for atom in res] + list(mob_ligand.get_atoms())
    sup.apply(atoms_to_move)

    global_rmsd = round(_compute_pair_rmsd(list(zip(ref_ca, mob_ca))), 3)

    pocket_pairs = []
    pocket_rmsd = None
    if pocket_ref_resnums:
        pocket_pairs = [
            (item[2], item[3])
            for item in paired
            if item[0].id[1] in pocket_ref_resnums
        ]
        if pocket_pairs:
            pocket_rmsd = round(_compute_pair_rmsd(pocket_pairs), 3)

    core_rmsd = None
    if core_resnum_pairs:
        ref_by_num = {res.id[1]: res for res in ref_residues}
        mob_by_num = {res.id[1]: res for res in mob_residues}
        core_atom_pairs = []
        for r_num, m_num in core_resnum_pairs:
            if r_num not in ref_by_num or m_num not in mob_by_num:
                raise ValueError(
                    f"Core residue pair ({r_num}, {m_num}) missing in {ref_path.name}/{mobile_path.name}."
                )
            core_atom_pairs.append((ref_by_num[r_num]["CA"], mob_by_num[m_num]["CA"]))
        core_rmsd = round(_compute_pair_rmsd(core_atom_pairs), 3)

    if output_pdb is not None:
        _write_clean_complex_pdb(mob_residues, mob_ligand, mobile_chain, output_pdb)

    return {
        "ref_structure_id": f"{ref_path.stem}:{ref_chain}",
        "mobile_structure_id": f"{mobile_path.stem}:{mobile_chain}",
        "aligned_ca_pairs": len(paired),
        "seq_identity_pct": seq_identity_pct,
        "global_ca_rmsd_A": global_rmsd,
        "pocket_ca_pairs": len(pocket_pairs),
        "pocket_ca_rmsd_A": pocket_rmsd,
        "core_3res_ca_rmsd_A": core_rmsd,
    }


def build_superposition_table(
    sources_path: Path = DEFAULT_SOURCES_PATH,
    contacts_path: Path = DEFAULT_CONTACTS_PATH,
    core_contacts_path: Path = DEFAULT_CORE_CONTACTS_PATH,
    raw_dir: Path = DEFAULT_RAW_DIR,
    output_tsv: Path | None = DEFAULT_OUTPUT_TSV,
    aligned_dir: Path | None = DEFAULT_ALIGNED_DIR,
    ref_pdb_id: str = "1AEC",
    ref_chain: str = "A",
) -> pd.DataFrame:
    """Superimpose all ligand-bound complexes onto the reference structure and save RMSD summary."""
    sources = yaml.safe_load(sources_path.read_text(encoding="utf-8"))
    contacts_df = pd.read_csv(contacts_path, sep="\t")
    core_df = pd.read_csv(core_contacts_path, sep="\t")

    entries = [
        e for e in sources["structures"]
        if e.get("ligand") and e.get("role") in {"primary_complex", "ortholog_complex"}
    ]
    ref_entry = next((e for e in entries if e["pdb_id"] == ref_pdb_id), None)
    if ref_entry is None:
        raise ValueError(f"Reference PDB '{ref_pdb_id}' not found among ligand-bound structures.")

    ref_path = raw_dir / f"{ref_entry['pdb_id']}.{ref_entry['format']}"
    pocket_ref_resnums = set(
        contacts_df[
            (contacts_df["pdb_id"] == ref_pdb_id) & (contacts_df["chain"] == ref_chain)
        ]["res_num"].astype(int)
    )

    ref_core_by_role = {
        row["core_role"]: int(row["res_num"])
        for _, row in core_df[
            (core_df["pdb_id"] == ref_pdb_id) & (core_df["chain"] == ref_chain)
        ].iterrows()
    }

    rows = []
    for entry in entries:
        pdb_id = entry["pdb_id"]
        mob_chain = "A"
        mob_path = raw_dir / f"{pdb_id}.{entry['format']}"

        mob_core_by_role = {
            row["core_role"]: int(row["res_num"])
            for _, row in core_df[
                (core_df["pdb_id"] == pdb_id) & (core_df["chain"] == mob_chain)
            ].iterrows()
        }
        core_pairs = [
            (ref_core_by_role[role], mob_core_by_role[role])
            for role in ref_core_by_role
            if role in mob_core_by_role
        ]

        aligned_pdb_path = None
        aligned_rel_path = ""
        if aligned_dir is not None:
            suffix = "ref" if pdb_id == ref_pdb_id else f"aligned_to_{ref_pdb_id}"
            aligned_pdb_path = aligned_dir / f"{pdb_id}_{mob_chain}_{suffix}.pdb"
            aligned_rel_path = f"./data/structures/aligned/{aligned_pdb_path.name}"

        metrics = superimpose_complex_onto_reference(
            ref_path=ref_path,
            mobile_path=mob_path,
            ref_chain=ref_chain,
            mobile_chain=mob_chain,
            ligand_code=entry["ligand"],
            pocket_ref_resnums=pocket_ref_resnums,
            core_resnum_pairs=core_pairs,
            output_pdb=aligned_pdb_path,
        )
        rows.append({
            **metrics,
            "pdb_id": pdb_id,
            "chain": mob_chain,
            "enzyme": entry["enzyme"],
            "organism": entry["organism"],
            "aligned_pdb_web_path": aligned_rel_path,
        })

    df = pd.DataFrame(rows)
    if output_tsv is not None:
        output_tsv.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(output_tsv, sep="\t", index=False)
    return df


def main() -> pd.DataFrame:
    df = build_superposition_table()
    print("=== BACKBONE & ACTIVE-SITE SUPERPOSITION RMSD (REF: 1AEC:A) ===")
    print(df.to_string(index=False))
    return df


if __name__ == "__main__":
    main()
