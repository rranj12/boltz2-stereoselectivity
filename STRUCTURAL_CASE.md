# PORCN structural case study: stereochemical collapse with plausible local geometry

The CHEMBL3633801 / CHEMBL3633803 native runs support a structural case study of
**stereochemical identity loss, near-identical affinity poses, and disagreement
between the exported structure and the coordinates actually scored**.
All analysis and rendering used existing artifacts and local CPU computation;
no new Modal inference jobs were launched.

## What was examined

- Target: protein-serine O-palmitoleoyltransferase porcupine (PORCN), CHEMBL1255163.
- Pair: CHEMBL3633801 (requested S) and CHEMBL3633803 (requested R).
- Assay: CHEMBL3635401; curated IC50 values 0.5 and 5,400 nM, respectively.
  The ratio is **10,800-fold**, or ΔpIC50 = **4.0334**. This is an assay potency
  contrast, not a measured binding free-energy difference.
- Dataset: 12 native runs, two members × seeds 1000–1005, from `runs/crossover`.
  The figure uses the first scheduled seed, 1000, rather than selecting by RMSD.
- Model: Boltz-2 commit `b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`.
- Provenance: `data/pairs/pilot.csv`, `runs/crossover/manifest.csv`,
  `results/crossover.csv`, and each downloaded run's `report.json`.
  SHA-256 hashes of the downloaded inputs are in
  `results/structural_case/input_sha256.json`.

## Results for the displayed seed

| Requested compound | Requested CIP | Checkpoint 2 CIP | Checkpoint 3 CIP |
|---|---|---|---|
| CHEMBL3633801 | S | S | R |
| CHEMBL3633803 | R | S | R |

Both requests already produce almost the same S pose at Checkpoint 2, and
both produce almost the same R pose at Checkpoint 3. For CHEMBL3633801,
Checkpoint 2 alone would therefore appear to preserve the requested chirality,
while the affinity head actually receives the opposite stereoisomer.

| Comparison | Protein alignment | Ligand heavy-atom RMSD |
|---|---|---:|
| Two requests at Checkpoint 2 | 42 pocket Cα atoms | 0.0141 Å |
| Two requests at Checkpoint 3 | 34 pocket Cα atoms | 0.0101 Å |
| CHEMBL3633801, Checkpoint 3 vs 2 | 42 pocket Cα atoms | 9.2693 Å |
| CHEMBL3633803, Checkpoint 3 vs 2 | 42 pocket Cα atoms | 9.2689 Å |

The stage-to-stage value describes corresponding-atom displacement, including
reorientation and internal conformation; it is **not a 9.27 Å translation of
the ligand centre of mass**. Fitting the ligands themselves reduces the
CHEMBL3633801 stage-to-stage RMSD to 2.2041 Å, but that fit hides their movement
relative to the protein and is not used for the pocket result.

## Across all six seeds

| Seed | Checkpoint 3 isomer for both requests | Pocket-aligned ligand RMSD |
|---:|:---:|---:|
| 1000 | R | 0.0101 Å |
| 1001 | R | 0.0149 Å |
| 1002 | R | 0.3156 Å |
| 1003 | R | 0.0143 Å |
| 1004 | S | 0.0109 Å |
| 1005 | R | 0.0120 Å |

All **6/6 matched comparisons** collapse to the same stereoisomer within the
pair; median ligand RMSD is **0.0132 Å**. These six seed pairs are repeated
observations of one chemical scaffold, not six independent scaffolds.
The two requests also share a Checkpoint 2 stereoisomer in all six matched
seeds (S in seeds 1000, 1001, 1003; R in the others).

## Physical realism screen

The checks use each stage's **own protein coordinates**, before alignment.
Checkpoint 3 contains a protein crop (200 residues / 1,616 heavy atoms in
seed 1000), whereas Checkpoint 2 contains the full predicted protein (461
residues / 3,694 heavy atoms). Contacts to protein atoms omitted from the
Checkpoint 3 capture cannot be evaluated. Comparing a raw Checkpoint 3 ligand
to the Checkpoint 2 protein would mix coordinate frames and structural stages.

| Metric, seed 1000 | 3801 CP2 | 3803 CP2 | 3801 CP3 | 3803 CP3 |
|---|---:|---:|---:|---:|
| Closest ligand–protein heavy-atom distance, Å | 2.311 | 2.312 | 2.742 | 2.752 |
| Contacts below 2.0 Å | 0 | 0 | 0 | 0 |
| Van der Waals overlaps above 0.8 Å | 1 | 1 | 0 | 0 |
| Maximum bond-length deviation from MMFF94 equilibrium, Å | 0.049 | 0.046 | 0.082 | 0.086 |
| Maximum bond-angle deviation from MMFF94 equilibrium, degrees | 10.41 | 10.62 | 10.91 | 10.96 |

The Checkpoint 2 flag is ligand **N23–Ser310 OG**, at 2.311/2.312 Å.
It is a short polar contact worth inspecting, not proof that the entire pose
is invalid. Generic heavy-atom van der Waals overlaps do not model hydrogen
bonding, protonation, or directional interactions.

Across all 12 Checkpoint 3 poses, no ligand–protein contact is below 2.0 Å,
none has overlap above 0.8 Å, no ligand bond differs from its MMFF94 equilibrium
length by more than 0.15 Å, and no heavy-atom bond angle differs by more than
20 degrees. Several seeds do contain mild overlaps above 0.4 Å; those counts
are retained in the CSV rather than suppressed.

These are explicitly defined **heuristic screens**, not PoseBusters or
MolProbity validation, energy calculations, or experimental pose validation.
They do not test torsional strain, all intramolecular contacts, full protein
geometry, membrane environment, protonation states, waters, or binding
thermodynamics. The defensible conclusion is that the affinity poses can
pass these local checks **while representing the wrong stereochemical identity**.

## Paper-ready caption

**Stereochemical convergence in a PORCN inhibitor pair with a 10,800-fold
experimental IC50 contrast.** Boltz-2 was supplied CHEMBL3633801 (S) and
CHEMBL3633803 (R) using matched seed 1000. (A) The exported Checkpoint 2
structures both contain S ligand geometry (pocket-aligned ligand heavy-atom
RMSD 0.014 Å). (B) The coordinates captured at the affinity-head input both
contain R geometry (RMSD 0.010 Å). Teal and pink identify the requested S and
R inputs; the almost coincident structures largely obscure one another.
(C) For the requested S compound, the exported S pose (gold) and scored R
pose (teal) disagree substantially (ligand RMSD 9.27 Å after pocket protein
alignment). The sphere marks the tetrahedral centre, Boltz atom C48; CIP
labels were reassigned from coordinates rather than inherited from input
labels. The seed-1000 affinity poses have no ligand–protein heavy-atom contact
below 2.0 Å or generic van der Waals overlap above 0.8 Å, and show no large
bond-length/angle deviations under the stated screen. Across six matched
seeds, all comparisons yield the same stereoisomer within each pair
(median RMSD 0.013 Å; range 0.010–0.316 Å). Local geometric plausibility thus
does not establish preservation of the requested stereoisomer.

## Methods and reproducibility

1. Read the original Checkpoint 2 `pre_affinity_*.npz` and exported CIF; assert
   equal atom counts and coordinate agreement within 0.0001 Å. The MOL files
   provide the captured chemical graph. Atom names are recovered by one-to-one
   coordinate matching within 0.001 Å, then full-precision NPZ coordinates
   replace the rounded MOL coordinates. No bonds are inferred from distance.
2. Require identical coordinates in both saved affinity ensemble calls. Match
   captured protein atoms to the Checkpoint 2 residue inventory using chain
   asymmetry ID, zero-based residue index, and atom name. Convert residue labels
   to one-based sequence numbering for visualization. Reassign stereochemistry
   from 3D coordinates using the existing stereobench/RDKit routines and
   verify the result against each saved report.
3. Align corresponding Cα atoms by proper Kabsch rotation (determinant +1;
   reflections forbidden), with no outlier removal. The pocket consists of
   target Cα atoms within 8 Å of any target ligand atom. The CSV also reports
   alignment over all common Cα atoms. Compute ligand RMSD over all 29 heavy
   atoms, minimizing over graph-preserving atom correspondences, without a
   subsequent ligand fit. Chirality is assessed separately, not enforced in
   the correspondence search. The stage comparison uses Checkpoint 2 as target.
4. For the figure only, put each whole complex into the first CHEMBL3633801
   Checkpoint 3 pocket frame. Keep protein and ligand together under each rigid
   transformation. Panel C shows the Checkpoint 3 protein as a visual reference;
   it is not the receptor used for Checkpoint 2 clash calculations. No pose is
   minimized, reflected, or manually repositioned. Ligand colours denote input
   identity/stage rather than element, except in the extra stereocentre scene.
5. Compute ligand–protein heavy-atom distances in each original stage frame.
   Overlap = RDKit element van der Waals radius sum minus distance. Report
   counts above 0.4 and 0.8 Å, plus distances below 2 Å. Use MMFF94 equilibrium
   bond lengths and angles as local references, without force-field
   optimization. Hydrogens are added only to obtain MMFF parameters; evaluated
   distances and angles involve the original heavy atoms.

API references: [RDKit stereochemistry](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolops.html),
[RDKit MMFF parameters](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html),
[PyMOL commands](https://pymol.org/pymol-command-ref.html).
The installed analysis version is RDKit 2024.09.6; rendering uses PyMOL 3.1.6.1.

Run from the repository root:

```sh
# Use a Python environment with the Modal SDK, only if artifacts are absent:
python scripts/download_structural_case.py
.venv/bin/python scripts/structural_case.py
/Applications/PyMOL.app/Contents/bin/python scripts/render_structural_case.py
.venv/bin/pytest -q tests/test_structural_case.py tests/test_structure.py tests/test_capture.py
```

Outputs in `results/structural_case/`:

- `structural_case_figure.png` and `.pdf`: three-panel paper figure.
- `CHEMBL3633801_case.pse`: interactive PyMOL session, four stored scenes.
- `04_stereocentre.png`: element-coloured close-up of the scored R ligand.
- `geometry.csv`, `comparisons.csv`, `metrics.json`: all 24 stage poses and
  within-seed comparisons; JSON includes individual contacts, bonds and angles.
- `poses/`: protein PDBs and ligand MOLs used for the figure.
- `artifacts/`, `input_sha256.json`: downloaded evidence and input hashes.

These derived files and raw artifacts are excluded by the repository's existing
`results/*` ignore rule; this report and the three scripts are not ignored.
No files were committed or pushed during this analysis.

## Scope of the broader claims

The existing 90% statistic is **27/30 matched native comparisons across five
pairs**, not 90% of all 204 runs or a population-wide estimate. The graph-label
invariance result belongs to the controlled reflection/crossover experiment.
This structural case adds direct evidence for one pair; it does not by itself
establish universal stereochemical insensitivity of Boltz-2 or whether its
affinity head discriminates correctly when both intended stereoisomers are
actually supplied.

## Publication ribbon edition

The display-only ribbon edition is in `results/structural_case/ribbon/`:

- `PORCN_ribbon.pse`: four stored PyMOL scenes; opens on the stage comparison.
- `PORCN_ribbon_figure.png` and `.tiff`: 3,200 × 3,320 pixels at 450 dpi
  (7.11 × 7.38 inches), white background. TIFF uses lossless LZW compression.
- `PORCN_ribbon_figure.pdf`: the same raster figure in PDF format.
- Individual panel PNGs for alternative journal layouts.

Recreate with:

```sh
.venv/bin/python scripts/draw_chirality_flip.py
/Applications/PyMOL.app/Contents/bin/python scripts/render_ribbon_case.py
```

**Ribbon-edition caption.** Structural convergence of CHEMBL3633801 (requested
S) and CHEMBL3633803 (requested R) in predicted PORCN complexes, matched seed
1000. (A) Full-length Checkpoint 2 protein, shown as a secondary-structure
ribbon, with CHEMBL3633801 in gold. (B) Checkpoint 2 pocket overlays: both
inputs yield S geometry, with pocket-aligned ligand heavy-atom RMSD 0.014 Å.
(C) Checkpoint 3 affinity-input overlays: both yield R geometry, with RMSD
0.010 Å. Blue and magenta identify the requested S and R inputs, respectively;
the sphere marks the stereocentre C48. (D) Checkpoint 2 (gold, S) and Checkpoint
3 (blue, R) for CHEMBL3633801; stage-to-stage ligand RMSD is 9.27 Å after
pocket Cα alignment. Panels B–D use a common camera orientation and magnification.
For clarity, protein ribbons in these close-ups are shown only for residues
with an atom within 10 Å of either displayed stage pose, and are partially
transparent. Panels C–D use the captured Checkpoint 3 protein crop, not a
reconstructed full-length affinity structure. See Methods above for alignment,
atom mapping, and interpretation of the physical-realism screen. Display
changes do not alter the structural coordinates or numerical analysis.

The ligand-emphasis revision uses thicker ball-and-stick ligands, 85%
transparent pocket ribbons (55% for the overview), and explicit C48 CIP labels.
Panel E adds matching-layout chemical diagrams for CHEMBL3633801: S at
Checkpoint 2 and R at Checkpoint 3. Stereochemistry is reassigned from the
original captured 3D coordinates before 2D depiction; the two diagrams share
identical 2D atom positions so the dashed-to-solid wedge change is directly
comparable. The arrow connects separately generated stages and does not imply
a simulated inversion trajectory. The 2D diagrams are explanatory depictions,
not the 3D poses used for RMSD or clash measurements. Individual vector SVGs
are saved as `chirality_S.svg` and `chirality_R.svg`, and the standalone stereo
strip is `chirality_flip.png`. `PORCN_ribbon_views.png` retains the four 3D
panels alone. All original structural coordinates and numerical results remain
unchanged.
