from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1


def map_yellowa_to_1aec(pdb_path: Path, fasta_path: Path) -> pd.DataFrame:
    # 1. 1AEC kristal yapisindan olgun protein kalintilarini ve E64 atomlarini al
    structure = PDBParser(QUIET=True).get_structure("1AEC", str(pdb_path))
    chain_a = structure[0]["A"]
    residues = [res for res in chain_a if res.id[0] == " "]
    pdb_seq = "".join(seq1(res.resname) for res in residues)

    e64_atoms = [a for res in chain_a if res.resname.strip() == "E64" for a in res if a.element != "H"]
    cys25_atoms = [a for res in residues if res.id[1] == 25 for a in res if a.element != "H"]

    # 2. YellowA (GU201528) oncul protein dizisini oku
    ya_record = next(SeqIO.parse(str(fasta_path), "fasta"))
    ya_seq = str(ya_record.seq)

    # 3. Lokal hizalama: 218 aa olgun 1AEC dizisini 380 aa YellowA icinde bul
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
                    "direct_E64_contact_4A": dist_e64 <= 4.0,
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

    print(f"1AEC olgun dizi: {n_pdb} aa | YellowA oncul dizi: {n_ya} aa")
    print(f"Olgun enzimde tespit edilen toplam amino asit farki: {len(df)}\n")
    print(df.to_string(index=False))
