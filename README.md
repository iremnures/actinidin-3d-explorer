# Kiwifruit Actinidin: 3D Explorer for Inhibitor Binding and Genetic Variants

[![CI](https://github.com/iremnures/actinidin-3d-explorer/actions/workflows/ci.yml/badge.svg)](https://github.com/iremnures/actinidin-3d-explorer/actions/workflows/ci.yml)

An interactive, reproducible bioinformatics workflow and lightweight **3Dmol.js** web explorer (`v1.0`) that investigates:

- **Live Web Explorer (GitHub Pages):** https://iremnures.github.io/actinidin-3d-explorer/web/

## Interactive Explorer Showcase

<table>
  <tr>
    <td width="50%" valign="top">
      <strong>1. Active-Site Contact Measurement (<code>1AEC</code> + <code>CYS 25</code>, 1.802 Å)</strong><br /><br />
      <img src="docs/screenshots/demo_1aec_cys25.png" alt="Active-Site Contact Measurement: 1AEC + CYS 25 (1.802 A)" width="100%" />
    </td>
    <td width="50%" valign="top">
      <strong>2. 3D Ortholog Superposition (<code>Compare 3D</code> — Kiwifruit, Pineapple &amp; Papaya + RMSD)</strong><br /><br />
      <img src="docs/screenshots/demo_compare_3d.png" alt="3D Ortholog Superposition: Compare 3D mode with Kiwifruit, Pineapple, and Papaya RMSD" width="100%" />
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <strong>3. Structural Robustness &amp; Variant Mapping (<code>Controls</code> + <code>G68</code> / <code>Q75</code> Highlight)</strong><br /><br />
      <img src="docs/screenshots/demo_controls_variants.png" alt="Structural Robustness and Variant Mapping: Controls tab with G68 and Q75 highlighted on 1AEC" width="100%" />
    </td>
    <td width="50%" valign="top">
      <strong>4. Gln75 Local Contact Network (<code>Hypothesis View</code> — <code>Thr71</code>, <code>Asn79</code> &amp; <code>Tyr113</code>)</strong><br /><br />
      <img src="docs/screenshots/demo_gln75_network.png" alt="Gln75 Local Contact Network Hypothesis View on 1AEC showing Thr71, Asn79, and Tyr113" width="100%" />
    </td>
  </tr>
</table>

1. **Conserved E-64 inhibitor binding geometry** across three experimental plant cysteine protease structures (**kiwifruit** `1AEC`, **pineapple** `6YCF`, and **papaya** `9NAE`).
2. **Sequence-to-structure mapping of *ACT1A* genetic variants** (`S68G` vs. `P75Q`) between high-activity green kiwifruit (**Hayward**, `1AEC`) and low-activity yellow kiwifruit (**YellowA**, GenBank `GU201528`).

## Key Findings (v1.0)

### 1. Conserved Active-Site Contacts Across Three Species

Heavy-atom minimum distances (`<= 4.0 Å`, hydrogens and waters excluded) calculated directly from experimental PDB/mmCIF coordinates:

| Structure | Enzyme (Organism) | Chain | Residues | Contacts (<= 4.0 Å) | Closest Pair (Covalent Range) | Key Close Contacts |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- |
| **`1AEC`** | Actinidin (*Actinidia chinensis*) | A | 218 | 14 | `CYS 25 SG-C2` (**1.802 Å**) | `HIS 162 ND1-O1` (2.796 Å), `GLN 19 NE2-O2` (2.907 Å) |
| **`6YCF`** | Bromelain (*Ananas comosus*) | A | 215 | 15 | `CYS 26 SG-C2` (**1.653 Å**) | `HIS 158 ND1-O1` (2.655 Å), `GLN 20 NE2-O2` (2.722 Å) |
| **`9NAE`** | Papain (*Carica papaya*) | A | 212 | 14 | `CYS 25 SG-C2` (**1.801 Å**) | `GLN 19 NE2-O2` (2.634 Å), `HIS 159 ND1-O1` (2.764 Å) |

In the interactive viewer (`1AEC:A`), clicking **`CYS 25`** highlights the residue and draws a 3D dashed distance measurement directly between **`SG`** and **`E-64:C2` (`1.802 Å`)**.

### 2. 3D Backbone Superposition & Compare 3D Mode (`Ref: 1AEC:A`)

Sequence-aligned backbone Cα superposition (`BLOSUM62` global alignment + `Bio.PDB.Superimposer`) confirms that despite ~50% sequence identity and `1.243–1.650 Å` global backbone drift, the 3 conserved catalytic/oxyanion-hole residues (`Cys / His / Gln`) retain sub-0.5 Å Cα geometry:

| Mobile Structure | Enzyme (Organism) | Aligned Cα Pairs | Seq Identity | Global Cα RMSD | Pocket Cα RMSD | Core 3-Res Cα RMSD |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`1AEC:A`** | Actinidin (*Actinidia chinensis*) | 218 | 100.0% | **0.000 Å** | **0.000 Å** | **0.000 Å** |
| **`6YCF:A`** | Bromelain (*Ananas comosus*) | 212 | 50.94% | **1.650 Å** | **0.649 Å** | **0.495 Å** |
| **`9NAE:A`** | Papain (*Carica papaya*) | 211 | 49.76% | **1.243 Å** | **1.401 Å** | **0.281 Å** |

In the web explorer's **`Compare 3D`** mode, all three superimposed complexes and their E-64 ligands are rendered simultaneously in distinct enzyme-matched colors (kiwifruit green, pineapple cyan, papaya pink) alongside the 3-tier RMSD table and interactive 3×3 conserved core contact cards.

### 3. *ACT1A* Variant Mapping (`1AEC` vs. `GU201528`)

Two amino acid differences appear across the aligned 218-aa mature region (exact `+126` propeptide offset from the 380-aa `GU201528` precursor):

| PDB Pos (`1AEC`) | Ref AA (`1AEC`) | YellowA AA (`GU201528`) | Precursor Pos | Tested Mutation | Dist to E-64 (`1AEC`) | Dist to Cys25 (`1AEC`) | Direct Contact (<= 4 Å) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **68** | `G` | `S` | 194 | `S68G` | **2.911 Å** | 6.036 Å | Yes |
| **75** | `Q` | `P` | 201 | `P75Q` | **12.528 Å** | 12.908 Å | No (distal) |

In published functional assays (Nieuwenhuizen et al., *Plant Physiology*, 2012), `P75Q`—despite lying far from the inhibitor—restored activity in the YellowA background, whereas active-site-proximal `S68G` alone did not.

- **Gln75 Local Contact Network (Hypothesis-Generating, `1AEC:A`):** Unlike `Pro75` (which lacks a backbone N–H donor), `Gln75` in the `1AEC` crystal structure forms an α-helix `i−4` contact with **`Thr71:O` (`2.920 Å`)**, an `i+4` contact with **`Asn79:N` (`2.906 Å`)**, and a long-range tertiary side-chain contact with **`Tyr113:CE1` (`3.398 Å`)** (`data/processed/gln75_network.tsv`). These distances are measured on Hayward `1AEC` crystal coordinates and represent a structural hypothesis rather than a ΔΔG or MD proof.
- **Mapping Population Statistics (`PMC3252086`, Base R):** In the *A. chinensis* mapping population (`scripts/pmc3252086_stats.R`), Ke801 genotypes show clean 1:1:1:1 Mendelian segregation (`n = 272`, $\chi^2$ $p = 0.808$). Among female progeny (`n = 133`), the Ke801 `D0` marker achieves **130/133 (97.74%)** concordance with high/low CP activity (Fisher's exact $p = 1.76 \times 10^{-34}$); after sequencing resolves the 3 discordant plants (`mp210`, `mp218`, `mp266`) as nonfunctional alleles, functional `ACT1A-2` concordance reaches **133/133 (100.0%)** (Fisher's exact $p = 5.14 \times 10^{-39}$).

### 4. Structural Robustness Controls

- **X-ray vs. MicroED (`9CKT:A` vs. `9NAE:A`, Papain):** `212` aligned Cα pairs (`100%` identity), Global Cα RMSD **0.202 Å**, Pocket Cα RMSD **0.196 Å**, Core 3-res RMSD **0.176 Å** (`Δ Cys:SG-C2 = -0.003 Å`).
- **Intra-Crystal Control (`6YCF:B` vs. `6YCF:A`, Bromelain):** `215` aligned Cα pairs (`100%` identity), Global Cα RMSD **0.266 Å**, Pocket Cα RMSD **0.170 Å**, Core 3-res RMSD **0.105 Å** (`Δ Cys:SG-C2 = +0.016 Å`).
- **Raw-Coordinate Threshold Sweep (`3.5–5.0 Å`):** All 5 complexes (`1AEC:A`, `6YCF:A/B`, `9NAE:A`, `9CKT:A`) preserve **3/3** conserved core motifs across `3.5, 4.0, 4.5, 5.0 Å` with monotonic contact counts and explicit separation of `no_contact` vs. `missing_atom`.
- **Covalent Record Audit (`LINK` / `_struct_conn`):** All 5 complexes carry verified `CYS:SG–E64:C2` covalent records (`PDB_LINK` for `1AEC`, `6YCF:A/B`; `mmCIF_struct_conn` for `9NAE`, `9CKT`) matching 3D coordinates within `0.000–0.003 Å`.

## Scientific Notes & Scope Limits

- **Covalent range vs. close contact:** `is_covalent_range` flags heavy-atom pairs within `2.1 Å`. Non-covalent pairs are labeled **close heavy-atom contacts** rather than confirmed hydrogen bonds, as donor-acceptor angles have not yet been audited in `v0.1`.
- **Reference-structure distances:** Distances reported for `S68G` (`2.911 Å`) and `P75Q` (`12.528 Å`) are measured on the `1AEC` (**Hayward**) experimental coordinates (`Gly68`, `Gln75`), not on modeled YellowA side chains.

## Quickstart

- Install Python dependencies: `pip install -r requirements.txt`
- Run automated sanity checks (17 passed, including base-R population audit): `PYTHONPATH=src python -m pytest -v`
- Run standalone base-R population statistics: `Rscript scripts/pmc3252086_stats.R`
- Rebuild `web/data/bundle.json` from validated tables: `PYTHONPATH=src python export_web_bundle.py`
- Launch the interactive 3D explorer locally: `cd web && python -m http.server 8000` (open `http://127.0.0.1:8000`)
- Run reproducibly in Docker: `docker build -t actinidin-3d-explorer . && docker run --rm actinidin-3d-explorer`

## Completed Milestones (v1.0)

- [x] 3×3 conserved core E-64 contact comparison table (`core_e64_contacts.tsv`).
- [x] Sequence-aligned Cα 3D superposition, 3-tier RMSD table (`superposition_rmsd.tsv`), and interactive **Compare 3D** mode.
- [x] Structural robustness checks: `9CKT` (X-ray papain) vs. `9NAE` (MicroED), `6YCF:A/B` intra-crystal control, `3.5–5.0 Å` raw-coordinate cutoff sweeps, and `LINK`/`_struct_conn` covalent audit (**Controls** tab).
- [x] Local `Gln75` contact network analysis (hypothesis-generating), *A. chinensis* mapping-population statistics in base R (`PMC3252086`), `requirements.txt`, and `Dockerfile`.
