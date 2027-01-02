from pathlib import Path
import pandas as pd
import yaml
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from actinidin.compare_complexes import load_any_structure
from actinidin.superimpose import superimpose_complex_onto_reference

DEFAULT_PROTOCOL_PATH = Path("configs/protocol.yaml")
DEFAULT_SOURCES_PATH = Path("configs/sources.yaml")
DEFAULT_RAW_DIR = Path("data/raw")
DEFAULT_CONTROLS_TSV = Path("data/processed/robustness_controls.tsv")
DEFAULT_SENSITIVITY_TSV = Path("data/processed/threshold_sensitivity.tsv")
DEFAULT_COVALENT_AUDIT_TSV = Path("data/processed/covalent_link_audit.tsv")

ROBUSTNESS_COMPLEXES = [
    ("1AEC", "A"),
    ("6YCF", "A"),
    ("6YCF", "B"),
    ("9NAE", "A"),
    ("9CKT", "A"),
]

CONTROL_PAIRS = [
    {
        "control_id": "xray_vs_microed_papain",
        "control_label": "X-ray vs MicroED (Papain)",
        "ref_pdb_id": "9NAE",
        "ref_chain": "A",
        "mobile_pdb_id": "9CKT",
        "mobile_chain": "A",
    },
    {
        "control_id": "intra_crystal_bromelain",
        "control_label": "Intra-Crystal Chain B vs A (Bromelain)",
        "ref_pdb_id": "6YCF",
        "ref_chain": "A",
        "mobile_pdb_id": "6YCF",
        "mobile_chain": "B",
    },
]


def _resolve_atom(atom):
    """Deterministically select the highest-occupancy conformer for disordered (altloc) atoms."""
    if not atom.is_disordered():
        return atom, False
    conformers = atom.disordered_get_list()
    best = sorted(
        conformers,
        key=lambda a: (-float(a.get_occupancy() if a.get_occupancy() is not None else 0.0), a.get_altloc()),
    )[0]
    return best, True


def _heavy_atoms_by_name(residue) -> tuple[dict, bool]:
    """Return {atom_name: resolved_atom} for non-hydrogen atoms and whether any altloc was present."""
    atoms = {}
    has_altloc = False
    for atom in residue:
        resolved, is_dis = _resolve_atom(atom)
        if is_dis:
            has_altloc = True
        element = (resolved.element or "").strip().upper()
        if element == "H" or (not element and resolved.get_name().strip().startswith("H")):
            continue
        atoms[resolved.get_name().strip()] = resolved
    return atoms, has_altloc


def extract_chain_complex(file_path: Path, chain_id: str, ligand_code: str = "E64"):
    """Load a structure, select chain_id protein residues, and pair with the closest ligand copy."""
    structure = load_any_structure(file_path)
    model = structure[0]
    if chain_id not in model:
        raise ValueError(f"Chain '{chain_id}' not found in {file_path.name}.")

    protein_residues = [res for res in model[chain_id] if res.id[0] == " "]
    if not protein_residues:
        raise ValueError(f"No standard protein residues found in {file_path.name} chain '{chain_id}'.")

    ligand_candidates = []
    for chain in model:
        for res in chain:
            if res.resname.strip() == ligand_code:
                lig_atoms, _ = _heavy_atoms_by_name(res)
                if lig_atoms:
                    ligand_candidates.append((res, list(lig_atoms.values())))

    if not ligand_candidates:
        raise ValueError(f"Ligand '{ligand_code}' not found in {file_path.name}.")

    best_ligand = None
    best_dist = float("inf")
    for lig_res, lig_atoms in ligand_candidates:
        dist = min(
            float(p_atom - l_atom)
            for res in protein_residues
            for p_atom in _heavy_atoms_by_name(res)[0].values()
            for l_atom in lig_atoms
        )
        if dist < best_dist:
            best_dist = dist
            best_ligand = lig_res

    return protein_residues, best_ligand


def compute_raw_contacts(
    protein_residues: list,
    ligand_res,
    cutoff: float,
    covalent_cutoff: float,
) -> tuple[pd.DataFrame, int]:
    """Compute heavy-atom contacts directly from raw coordinates with deterministic altloc handling."""
    lig_atoms_map, _ = _heavy_atoms_by_name(ligand_res)
    lig_atoms = list(lig_atoms_map.values())

    rows = []
    altloc_in_pocket = 0
    for res in protein_residues:
        p_atoms_map, has_altloc = _heavy_atoms_by_name(res)
        if not p_atoms_map:
            continue
        min_dist = float("inf")
        closest_pair = ("", "")
        for p_name, p_atom in p_atoms_map.items():
            for l_atom in lig_atoms:
                dist = float(p_atom - l_atom)
                if dist < min_dist:
                    min_dist = dist
                    closest_pair = (p_name, l_atom.get_name().strip())

        if min_dist <= cutoff:
            if has_altloc:
                altloc_in_pocket += 1
            rows.append({
                "res_name": res.resname.strip(),
                "res_num": int(res.id[1]),
                "protein_atom": closest_pair[0],
                "ligand_atom": closest_pair[1],
                "min_distance_A": round(min_dist, 3),
                "is_covalent_range": min_dist <= covalent_cutoff,
                "has_altloc": has_altloc,
            })

    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values("min_distance_A").reset_index(drop=True)
    return df, altloc_in_pocket


def audit_core_motifs_at_cutoff(
    protein_residues: list,
    ligand_res,
    motifs: list[dict],
    cutoff: float,
    covalent_cutoff: float,
) -> dict[str, dict]:
    """Evaluate each conserved core motif from raw coordinates, distinguishing no_contact vs missing_atom."""
    lig_atoms_map, _ = _heavy_atoms_by_name(ligand_res)
    results = {}

    for motif in motifs:
        role = motif["core_role"]
        res_name = motif["res_name"]
        p_atom_name = motif["protein_atom"]
        l_atom_name = motif["ligand_atom"]

        if l_atom_name not in lig_atoms_map:
            results[role] = {
                "status": "missing_atom",
                "res_num": None,
                "residue_label": None,
                "distance_A": None,
            }
            continue

        l_atom = lig_atoms_map[l_atom_name]
        best_dist = float("inf")
        best_res_num = None
        found_protein_atom = False

        for res in protein_residues:
            if res.resname.strip() != res_name:
                continue
            p_atoms_map, _ = _heavy_atoms_by_name(res)
            if p_atom_name not in p_atoms_map:
                continue
            found_protein_atom = True
            dist = float(p_atoms_map[p_atom_name] - l_atom)
            if dist < best_dist:
                best_dist = dist
                best_res_num = int(res.id[1])

        if not found_protein_atom:
            results[role] = {
                "status": "missing_atom",
                "res_num": None,
                "residue_label": None,
                "distance_A": None,
            }
            continue

        dist_rounded = round(best_dist, 3)
        if dist_rounded <= covalent_cutoff:
            status = "covalent_range_contact"
        elif dist_rounded <= cutoff:
            status = "close_heavy_atom_contact"
        else:
            status = "no_contact"

        results[role] = {
            "status": status,
            "res_num": best_res_num,
            "residue_label": f"{res_name}{best_res_num}",
            "distance_A": dist_rounded,
        }

    return results


def _parse_optional_float(raw_value) -> float | None:
    if raw_value is None:
        return None
    text = str(raw_value).strip()
    if not text or text in {"?", "."}:
        return None
    try:
        return round(float(text), 3)
    except ValueError:
        return None


def audit_covalent_link_record(
    file_path: Path,
    chain_id: str,
    ligand_code: str = "E64",
    protein_res_name: str = "CYS",
    protein_atom: str = "SG",
    ligand_atom: str = "C2",
) -> dict:
    """Audit PDB LINK or mmCIF _struct_conn records for the catalytic Cys:SG-E64:C2 covalent bond."""
    protein_residues, ligand_res = extract_chain_complex(file_path, chain_id, ligand_code)
    motif_info = audit_core_motifs_at_cutoff(
        protein_residues,
        ligand_res,
        motifs=[{
            "core_role": "catalytic_cys_covalent",
            "res_name": protein_res_name,
            "protein_atom": protein_atom,
            "ligand_atom": ligand_atom,
        }],
        cutoff=4.0,
        covalent_cutoff=2.1,
    )["catalytic_cys_covalent"]

    coord_dist = motif_info["distance_A"]
    cys_res_num = motif_info["res_num"]

    has_record = False
    record_dist = None
    record_source = "mmCIF_struct_conn" if file_path.suffix.lower() == ".cif" else "PDB_LINK"

    if file_path.suffix.lower() == ".cif":
        mmcif = MMCIF2Dict(str(file_path))
        conn_types = mmcif.get("_struct_conn.conn_type_id", [])
        if isinstance(conn_types, str):
            conn_types = [conn_types]

        def _col(name: str) -> list[str]:
            vals = mmcif.get(name, [])
            if isinstance(vals, str):
                return [vals]
            return vals

        p1_chain = _col("_struct_conn.ptnr1_auth_asym_id")
        p1_comp = _col("_struct_conn.ptnr1_auth_comp_id")
        p1_atom = _col("_struct_conn.ptnr1_label_atom_id")
        p2_chain = _col("_struct_conn.ptnr2_auth_asym_id")
        p2_comp = _col("_struct_conn.ptnr2_auth_comp_id")
        p2_atom = _col("_struct_conn.ptnr2_label_atom_id")
        dists = _col("_struct_conn.pdbx_dist_value")

        for i, ctype in enumerate(conn_types):
            if ctype.strip().lower() != "covale":
                continue
            fwd = (
                i < len(p1_chain)
                and p1_chain[i].strip() == chain_id
                and p1_comp[i].strip() == protein_res_name
                and p1_atom[i].strip() == protein_atom
                and p2_comp[i].strip() == ligand_code
                and p2_atom[i].strip() == ligand_atom
            )
            rev = (
                i < len(p2_chain)
                and p2_chain[i].strip() == chain_id
                and p2_comp[i].strip() == protein_res_name
                and p2_atom[i].strip() == protein_atom
                and p1_comp[i].strip() == ligand_code
                and p1_atom[i].strip() == ligand_atom
            )
            if fwd or rev:
                has_record = True
                record_dist = _parse_optional_float(dists[i] if i < len(dists) else None)
                break
    else:
        for line in file_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.startswith("LINK"):
                continue
            a1 = line[12:16].strip()
            r1 = line[17:20].strip()
            c1 = line[21:22].strip()
            a2 = line[42:46].strip()
            r2 = line[47:50].strip()
            c2 = line[51:52].strip()
            raw_len = line[73:78].strip() if len(line) >= 74 else ""

            fwd = c1 == chain_id and r1 == protein_res_name and a1 == protein_atom and r2 == ligand_code and a2 == ligand_atom
            rev = c2 == chain_id and r2 == protein_res_name and a2 == protein_atom and r1 == ligand_code and a1 == ligand_atom
            if fwd or rev:
                has_record = True
                record_dist = _parse_optional_float(raw_len)
                break

    delta_a = None
    within_tol = None
    if coord_dist is not None and record_dist is not None:
        delta_a = round(coord_dist - record_dist, 3)
        within_tol = abs(delta_a) <= 0.02

    return {
        "structure_id": f"{file_path.stem}:{chain_id}",
        "pdb_id": file_path.stem,
        "chain": chain_id,
        "residue_label": f"{protein_res_name}{cys_res_num}" if cys_res_num is not None else None,
        "atom_pair": f"{protein_res_name}:{protein_atom}-{ligand_code}:{ligand_atom}",
        "record_source": record_source,
        "has_covalent_record": has_record,
        "record_distance_A": record_dist,
        "coord_distance_A": coord_dist,
        "delta_A": delta_a,
        "within_0p02_A": within_tol,
    }


def build_all_robustness_tables(
    sources_path: Path = DEFAULT_SOURCES_PATH,
    protocol_path: Path = DEFAULT_PROTOCOL_PATH,
    raw_dir: Path = DEFAULT_RAW_DIR,
    controls_tsv: Path | None = DEFAULT_CONTROLS_TSV,
    sensitivity_tsv: Path | None = DEFAULT_SENSITIVITY_TSV,
    covalent_audit_tsv: Path | None = DEFAULT_COVALENT_AUDIT_TSV,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run structural controls, raw-coordinate threshold sweeps, and covalent LINK/_struct_conn audits."""
    sources = yaml.safe_load(sources_path.read_text(encoding="utf-8"))
    protocol = yaml.safe_load(protocol_path.read_text(encoding="utf-8"))

    by_pdb = {e["pdb_id"]: e for e in sources["structures"]}
    motifs = protocol["core_contact_motifs"]
    base_cutoff = float(protocol["contact_cutoff_A"])
    covalent_cutoff = float(protocol["covalent_cutoff_A"])
    cutoffs = [float(c) for c in protocol.get("sensitivity_cutoffs_A", [3.5, 4.0, 4.5, 5.0])]

    # 1. Multi-threshold sensitivity sweep from raw coordinates
    sens_rows = []
    for pdb_id, chain_id in ROBUSTNESS_COMPLEXES:
        entry = by_pdb[pdb_id]
        file_path = raw_dir / f"{pdb_id}.{entry['format']}"
        protein_residues, ligand_res = extract_chain_complex(file_path, chain_id, entry["ligand"])

        for cutoff in cutoffs:
            contacts_df, altloc_in_pocket = compute_raw_contacts(
                protein_residues, ligand_res, cutoff=cutoff, covalent_cutoff=covalent_cutoff
            )
            core_eval = audit_core_motifs_at_cutoff(
                protein_residues, ligand_res, motifs, cutoff=cutoff, covalent_cutoff=covalent_cutoff
            )
            detected = sum(
                1 for info in core_eval.values()
                if info["status"] in {"covalent_range_contact", "close_heavy_atom_contact"}
            )
            cys = core_eval["catalytic_cys_covalent"]
            his = core_eval["catalytic_his_dyad"]
            gln = core_eval["oxyanion_hole_gln"]
            sens_rows.append({
                "structure_id": f"{pdb_id}:{chain_id}",
                "pdb_id": pdb_id,
                "chain": chain_id,
                "enzyme": entry["enzyme"],
                "cutoff_A": cutoff,
                "contact_count": len(contacts_df),
                "altloc_residues_in_pocket": altloc_in_pocket,
                "core_motifs_detected": detected,
                "cys_status": cys["status"],
                "cys_dist_A": cys["distance_A"],
                "his_status": his["status"],
                "his_dist_A": his["distance_A"],
                "gln_status": gln["status"],
                "gln_dist_A": gln["distance_A"],
            })

    sensitivity_df = pd.DataFrame(sens_rows)

    # 2. Structural controls: 9CKT vs 9NAE (X-ray vs MicroED) and 6YCF:B vs 6YCF:A (intra-crystal)
    control_rows = []
    for pair in CONTROL_PAIRS:
        ref_entry = by_pdb[pair["ref_pdb_id"]]
        mob_entry = by_pdb[pair["mobile_pdb_id"]]
        ref_path = raw_dir / f"{ref_entry['pdb_id']}.{ref_entry['format']}"
        mob_path = raw_dir / f"{mob_entry['pdb_id']}.{mob_entry['format']}"

        ref_res, ref_lig = extract_chain_complex(ref_path, pair["ref_chain"], ref_entry["ligand"])
        mob_res, mob_lig = extract_chain_complex(mob_path, pair["mobile_chain"], mob_entry["ligand"])

        ref_contacts, _ = compute_raw_contacts(ref_res, ref_lig, base_cutoff, covalent_cutoff)
        pocket_ref_resnums = set(ref_contacts["res_num"].astype(int))

        ref_core = audit_core_motifs_at_cutoff(ref_res, ref_lig, motifs, base_cutoff, covalent_cutoff)
        mob_core = audit_core_motifs_at_cutoff(mob_res, mob_lig, motifs, base_cutoff, covalent_cutoff)

        core_pairs = [
            (ref_core[m["core_role"]]["res_num"], mob_core[m["core_role"]]["res_num"])
            for m in motifs
        ]

        sup_metrics = superimpose_complex_onto_reference(
            ref_path=ref_path,
            mobile_path=mob_path,
            ref_chain=pair["ref_chain"],
            mobile_chain=pair["mobile_chain"],
            ligand_code=ref_entry["ligand"],
            pocket_ref_resnums=pocket_ref_resnums,
            core_resnum_pairs=core_pairs,
            output_pdb=None,
        )

        delta_cys = round(
            mob_core["catalytic_cys_covalent"]["distance_A"] - ref_core["catalytic_cys_covalent"]["distance_A"], 3
        )
        delta_his = round(
            mob_core["catalytic_his_dyad"]["distance_A"] - ref_core["catalytic_his_dyad"]["distance_A"], 3
        )
        delta_gln = round(
            mob_core["oxyanion_hole_gln"]["distance_A"] - ref_core["oxyanion_hole_gln"]["distance_A"], 3
        )

        control_rows.append({
            "control_id": pair["control_id"],
            "control_label": pair["control_label"],
            **sup_metrics,
            "delta_cys_A": delta_cys,
            "delta_his_A": delta_his,
            "delta_gln_A": delta_gln,
            "max_abs_core_delta_A": round(max(abs(delta_cys), abs(delta_his), abs(delta_gln)), 3),
        })

    controls_df = pd.DataFrame(control_rows)

    # 3. Covalent LINK / _struct_conn audit
    audit_rows = []
    for pdb_id, chain_id in ROBUSTNESS_COMPLEXES:
        entry = by_pdb[pdb_id]
        file_path = raw_dir / f"{pdb_id}.{entry['format']}"
        row = audit_covalent_link_record(file_path, chain_id, ligand_code=entry["ligand"])
        row["enzyme"] = entry["enzyme"]
        audit_rows.append(row)

    covalent_df = pd.DataFrame(audit_rows)

    for df, path in [
        (controls_df, controls_tsv),
        (sensitivity_df, sensitivity_tsv),
        (covalent_df, covalent_audit_tsv),
    ]:
        if path is not None:
            path.parent.mkdir(parents=True, exist_ok=True)
            df.to_csv(path, sep="\t", index=False)

    return controls_df, sensitivity_df, covalent_df


def main():
    controls_df, sensitivity_df, covalent_df = build_all_robustness_tables()
    print("=== STRUCTURAL ROBUSTNESS CONTROLS ===")
    print(controls_df.to_string(index=False))
    print("\n=== MULTI-THRESHOLD SENSITIVITY SWEEP (RAW COORDINATES) ===")
    print(sensitivity_df.to_string(index=False))
    print("\n=== COVALENT LINK / _struct_conn AUDIT ===")
    print(covalent_df.to_string(index=False))


if __name__ == "__main__":
    main()
