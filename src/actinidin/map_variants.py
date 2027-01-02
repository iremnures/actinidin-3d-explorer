from pathlib import Path
import pandas as pd
import yaml
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

DEFAULT_PROTOCOL_PATH = Path("configs/protocol.yaml")


def map_yellowa_to_1aec(
    pdb_path: Path,
    fasta_path: Path,
    contact_cutoff: float | None = None,
    protocol_path: Path = DEFAULT_PROTOCOL_PATH,
) -> tuple[pd.DataFrame, int, int]:
    """Align YellowA precursor sequence onto mature 1AEC and compute distances to E-64 and Cys25."""
    if contact_cutoff is None:
        protocol = yaml.safe_load(protocol_path.read_text(encoding="utf-8"))
        contact_cutoff = float(protocol["contact_cutoff_A"])

    # 1. Extract mature protein residues and E-64 heavy atoms from 1AEC crystal structure
    structure = PDBParser(QUIET=True).get_structure("1AEC", str(pdb_path))
    chain_a = structure[0]["A"]
    residues = [res for res in chain_a if res.id[0] == " "]
    pdb_seq = "".join(seq1(res.resname) for res in residues)

    e64_atoms = [a for res in chain_a if res.resname.strip() == "E64" for a in res if a.element != "H"]
    cys25_atoms = [a for res in residues if res.id[1] == 25 for a in res if a.element != "H"]

    # 2. Read the YellowA (GU201528) precursor protein sequence
    ya_record = next(SeqIO.parse(str(fasta_path), "fasta"))
    ya_seq = str(ya_record.seq)

    # 3. Local alignment: locate the 218-aa mature 1AEC sequence within 380-aa YellowA
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    best_aln = aligner.align(pdb_seq, ya_seq)[0]

    pdb_blocks, ya_blocks = best_aln.aligned
    rows = []
    for (p_start, p_end), (y_start, y_end) in zip(pdb_blocks, ya_blocks):
        for offset in range(p_end - p_start):
            p_idx = p_start + offset
            y_idx = y_start + offset
            hayward_aa = pdb_seq[p_idx]
            yellowa_aa = ya_seq[y_idx]

            if hayward_aa != yellowa_aa:
                res = residues[p_idx]
                res_atoms = [a for a in res if a.element != "H"]
                dist_e64 = min(float(a - b) for a in res_atoms for b in e64_atoms)
                dist_cys25 = min(float(a - b) for a in res_atoms for b in cys25_atoms)
                rows.append({
                    "pdb_res_num": res.id[1],
                    "hayward_1AEC_aa": hayward_aa,
                    "yellowA_GU201528_aa": yellowa_aa,
                    "yellowA_precursor_pos": y_idx + 1,
                    "variant_label_YellowA_to_Hayward": f"{yellowa_aa}{res.id[1]}{hayward_aa}",
                    "dist_to_E64_A": round(dist_e64, 3),
                    "dist_to_Cys25_A": round(dist_cys25, 3),
                    "direct_E64_contact_4A": dist_e64 <= contact_cutoff,
                })

    df = pd.DataFrame(rows).sort_values("dist_to_E64_A").reset_index(drop=True)
    return df, len(pdb_seq), len(ya_seq)


if __name__ == "__main__":
    df, n_pdb, n_ya = map_yellowa_to_1aec(
        Path("data/raw/1AEC.pdb"),
        Path("data/raw/GU201528_yellowA.faa"),
    )
    out_path = Path("data/processed/hayward_vs_yellowA_variants.tsv")
    df.to_csv(out_path, sep="\t", index=False)

    print(f"1AEC mature sequence: {n_pdb} aa | YellowA precursor sequence: {n_ya} aa")
    print(f"Total amino acid differences detected in mature enzyme: {len(df)}\n")
    print(df.to_string(index=False))
