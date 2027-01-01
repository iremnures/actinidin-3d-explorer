# Actinidin 3D Explorer — Scientific & Engineering Rules
- Primary scientific story: Hayward vs. YellowA ACT1A variants (P75Q vs. S68G) mapped onto experimental 3D actinidin (1AEC) + comparative E-64 inhibitor binding across kiwifruit (1AEC), pineapple (6YCF), and papaya (9NAE).
- E-64 binds covalently to Cys25. Do NOT run non-covalent AutoDock Vina scoring to claim relative binding affinity.
- Always compute heavy-atom contacts (ignore H and HOH) using thresholds from configs/protocol.yaml.
- Never map GenBank sequence positions to PDB residue numbers without explicit pairwise sequence alignment (propeptide offset risk).
- Every analysis module must have a pytest positive-control test.
- Keep web/ as a lightweight static HTML + 3Dmol.js/Mol* viewer reading data/processed/bundle.json (no React build stack).
