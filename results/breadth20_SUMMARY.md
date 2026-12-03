# Breadth20: native benchmark and frozen-representation coordinate probes

Completed: 80/80 runs; 20 distinct targets and protein sequences; one enantiomer pair per target; two arms × two paired seeds (1000, 1001).

The coordinate probes produced small score changes in this selected benchmark: mean absolute reflection Δ = 0.0306 pIC50 and mean absolute translation Δ = 0.0417 pIC50. All 80/80 reflection effects were below 0.1 pIC50. Diffusion collapsed 37/40 paired-seed comparisons onto the same stereoisomer. Together, these observations support weak direct sensitivity to the tested coordinate interventions with upstream representations fixed; they do not establish complete geometry blindness or correct stereoselectivity.

## Selection and execution

Source: `data/pairs/pilot.csv`. Required a known sequence of at most 700 residues, `within_recommended_atoms == True`, and `suspicious_cutoff == False`. Selected 9 tail, 8 near-zero, and 3 middle targets: only three middle targets passed the filters. All five previous targets and both other locally cached targets were prioritized. This is a stratified convenience sample, not a random sample of ChEMBL.

All four inputs per target used the same cached MSA. Native SMILES inputs, steering off, pinned Boltz commit `b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`, mirror probe enabled, and up to four A100-40GB containers. Each run evaluates original, reflected, and +20 Å ligand coordinates for both affinity ensemble members. Protein coordinates and upstream representations remain fixed within each probe.

## ChEMBL native benchmark

- Checkpoint 3 full-flip rate: **43/80 (53.8%)**. Status counts: {'flipped': 43, 'correct': 37}.
- Checkpoint 2 vs. 3 exact stereoisomer agreement: **44/80 (55.0%)**, using canonical realized isomeric SMILES. Verdict-label agreement: 44/80 (55.0%).
- Of 40 paired-seed comparisons: **37 void/collapsed**, **3 valid/distinct**, **0 unresolved**. Distinct pairs include 0 with both requested configurations correct and 3 with both configurations reversed.
- Sign accuracy using each target's mean Δpred: **10/18 (55.6%)**; experimental ties excluded (2 targets). Replicate-level accuracy: 18/36 (50.0%).
- Tail-target sign accuracy: **5/9 (55.6%)**. Middle: 2/3 (66.7%). Near-zero, excluding exact ties: 3/6 (50.0%).
- Sign accuracy within distinct/valid replicate-pairs: 2/3 (66.7%); within collapsed/void replicate-pairs: 16/33 (48.5%).

Δpred = predicted pIC50(eutomer input) − predicted pIC50(distomer input). Δexp = experimental pAct(eutomer) − pAct(distomer). Positive Δpred matches experimental ordering when Δexp > 0; a predicted tie is not counted as correct. Near-zero experimental ordering is a weak benchmark. 'Void' means the two runs realized the same stereoisomer, not identical poses. 'Valid' means distinct resolved stereoisomers, not guaranteed correct stereoisomer assignment or physically valid binding geometry. Native sign accuracy remains descriptive when diffusion collapses or swaps the configurations.

| Target | Name | Group | Δexp | Δpred r0 | Δpred r1 | Mean Δpred | Void / valid / unresolved |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CHEMBL1255137 | Protein Wnt-3a | middle | 0.5553 | +0.0241 | +0.1707 | +0.0974 | 2 / 0 / 0 |
| CHEMBL3988583 | Sepiapterin reductase | middle | 0.3010 | -0.0002 | -0.0076 | -0.0039 | 2 / 0 / 0 |
| CHEMBL2007625 | Isocitrate dehydrogenase [NADP] cytoplasmic | middle | 0.3010 | +0.0258 | +0.0211 | +0.0235 | 2 / 0 / 0 |
| CHEMBL1255163 | Protein-serine O-palmitoleoyltransferase porcupine | tail | 4.0334 | -0.0014 | -0.0199 | -0.0106 | 2 / 0 / 0 |
| CHEMBL1250344 | Serine palmitoyltransferase 2 | tail | 3.7148 | +0.0132 | +0.0790 | +0.0461 | 2 / 0 / 0 |
| CHEMBL1825 | Tumor necrosis factor | tail | 5.1093 | +0.7189 | +0.0582 | +0.3885 | 1 / 1 / 0 |
| CHEMBL3714079 | G-protein coupled receptor 84 | tail | 4.6998 | -0.0277 | -0.0128 | -0.0203 | 2 / 0 / 0 |
| CHEMBL1741186 | Nuclear receptor ROR-gamma | tail | 4.3010 | +0.0157 | -0.0152 | +0.0002 | 2 / 0 / 0 |
| CHEMBL4805 | P2X purinoceptor 7 | tail | 4.1209 | -0.1424 | -0.0213 | -0.0819 | 2 / 0 / 0 |
| CHEMBL249 | Substance-P receptor | tail | 4.1000 | +0.1892 | +0.1186 | +0.1539 | 2 / 0 / 0 |
| CHEMBL224 | 5-hydroxytryptamine receptor 2A | tail | 4.0621 | +0.0352 | -0.0303 | +0.0025 | 2 / 0 / 0 |
| CHEMBL332 | Interstitial collagenase | tail | 3.9879 | -0.0580 | -0.0282 | -0.0431 | 2 / 0 / 0 |
| CHEMBL1075115 | Dual specificity tyrosine-phosphorylation-regulated kinase 4 | near_zero | 0.0038 | +0.0158 | -0.1326 | -0.0584 | 2 / 0 / 0 |
| CHEMBL1744525 | Nicotinamide phosphoribosyltransferase | near_zero | 0.0683 | +0.0371 | -0.0098 | +0.0137 | 2 / 0 / 0 |
| CHEMBL3371 | 5-hydroxytryptamine receptor 6 | near_zero | 0.0000 | +0.0508 | +0.0341 | +0.0425 | 2 / 0 / 0 |
| CHEMBL340 | Cytochrome P450 3A4 | near_zero | 0.0000 | +0.1065 | +0.0452 | +0.0759 | 2 / 0 / 0 |
| CHEMBL301 | Cyclin-dependent kinase 2 | near_zero | 0.0005 | +0.0018 | +0.0033 | +0.0026 | 2 / 0 / 0 |
| CHEMBL227 | Type-1 angiotensin II receptor | near_zero | 0.0006 | +0.0926 | -0.0681 | +0.0123 | 1 / 1 / 0 |
| CHEMBL2083 | Fatty acid-binding protein, adipocyte | near_zero | 0.0012 | -0.0045 | -0.0328 | -0.0187 | 2 / 0 / 0 |
| CHEMBL236 | Delta-type opioid receptor | near_zero | 0.0024 | -0.0266 | +0.0240 | -0.0013 | 1 / 1 / 0 |

## x_pred mirror and +20 Å probes

Deltas are perturbed minus original pIC50; positive means stronger predicted affinity. Raw head differences are multiplied by the pinned calibration coefficient 1.03525938 and averaged over both ensemble members. Molecular-weight and bias terms cancel. Each per-target mean uses all four runs.

- Reflection: overall mean absolute Δ **0.0306**, median absolute Δ 0.0223, mean signed Δ -0.0022; signed range **[-0.0995, +0.0806]** pIC50. Positive: 41/80; negative: 39/80.
- +20 Å translation: overall mean absolute Δ **0.0417**, median absolute Δ 0.0299, mean signed Δ -0.0048; signed range **[-0.1499, +0.1033]** pIC50. Positive: 39/80; negative: 41/80.
- Targets with **mean absolute mirror Δ < 0.1**: **20/20**. Stricter criterion, all four runs below 0.1: **20/20**. Individual runs below 0.1: 80/80.
- Targets with **positive mean signed +20 Å Δ**: **11/20**. Any positive run: 17/20; all four runs positive: 3/20.

| Target | Mean abs mirror | Mirror signed range | Mean abs far | Mean signed far | Far signed range |
| --- | --- | --- | --- | --- | --- |
| CHEMBL1255137 | 0.0326 | [-0.0395, +0.0393] | 0.0635 | +0.0030 | [-0.0714, +0.0754] |
| CHEMBL3988583 | 0.0066 | [-0.0104, +0.0066] | 0.0175 | -0.0104 | [-0.0319, +0.0142] |
| CHEMBL2007625 | 0.0303 | [-0.0474, +0.0330] | 0.0150 | +0.0088 | [-0.0124, +0.0267] |
| CHEMBL1255163 | 0.0335 | [-0.0279, +0.0470] | 0.0372 | +0.0289 | [-0.0121, +0.0731] |
| CHEMBL1250344 | 0.0417 | [-0.0708, -0.0102] | 0.0367 | +0.0367 | [+0.0206, +0.0489] |
| CHEMBL1825 | 0.0263 | [+0.0061, +0.0415] | 0.0213 | +0.0140 | [-0.0147, +0.0405] |
| CHEMBL3714079 | 0.0182 | [-0.0277, +0.0103] | 0.0664 | +0.0664 | [+0.0362, +0.0933] |
| CHEMBL1741186 | 0.0434 | [-0.0757, +0.0220] | 0.0809 | -0.0809 | [-0.1182, -0.0444] |
| CHEMBL4805 | 0.0201 | [-0.0328, +0.0034] | 0.0276 | -0.0228 | [-0.0997, +0.0083] |
| CHEMBL249 | 0.0300 | [-0.0342, +0.0543] | 0.0356 | -0.0276 | [-0.0647, +0.0161] |
| CHEMBL224 | 0.0357 | [-0.0005, +0.0755] | 0.0864 | +0.0073 | [-0.0818, +0.1033] |
| CHEMBL332 | 0.0284 | [-0.0747, +0.0144] | 0.0739 | -0.0739 | [-0.1265, -0.0273] |
| CHEMBL1075115 | 0.0649 | [-0.0995, -0.0007] | 0.1034 | -0.1034 | [-0.1499, -0.0743] |
| CHEMBL1744525 | 0.0446 | [-0.0089, +0.0806] | 0.0207 | +0.0043 | [-0.0183, +0.0285] |
| CHEMBL3371 | 0.0393 | [-0.0887, +0.0313] | 0.0386 | -0.0025 | [-0.0358, +0.0723] |
| CHEMBL340 | 0.0207 | [+0.0073, +0.0472] | 0.0471 | +0.0463 | [-0.0017, +0.1012] |
| CHEMBL301 | 0.0122 | [-0.0199, +0.0089] | 0.0108 | +0.0108 | [+0.0007, +0.0193] |
| CHEMBL227 | 0.0321 | [-0.0214, +0.0765] | 0.0251 | -0.0052 | [-0.0292, +0.0398] |
| CHEMBL2083 | 0.0214 | [+0.0099, +0.0340] | 0.0115 | -0.0089 | [-0.0148, +0.0051] |
| CHEMBL236 | 0.0311 | [-0.0557, +0.0304] | 0.0149 | +0.0132 | [-0.0035, +0.0320] |

## Interpretation limits

Nonzero mirror deltas establish a score response to the coordinate intervention, not correct biological stereoselectivity. Reflection changes protein–ligand contacts and can introduce clashes. A +20 Å x-translation is a displacement control; it is not guaranteed to remove every contact with the protein. Neither perturbation relaxes or redocks the ligand. Fixed upstream representations can retain information about the original complex. These results describe the direct coordinate pathway under that constraint and cannot establish whole-model geometry blindness.

Two seeds per arm provide limited precision; 80 runs are not 80 independent targets. The 0.1 pIC50 threshold is descriptive, not a significance test. No identical-coordinate repeat control was run to measure numerical repeatability. Canonical stereoisomer identity does not establish matching conformations or protein contacts. Experimental measurements may span activity types and are not all directly calibrated IC50 values.

## Reproducibility

- [Modal batch](https://modal.com/apps/rishabh12ranjan/main/ap-AdJIN9moKvxjWAinQaCd3J): launched detached with four containers; local default restored to one afterward.
- Selection: `runs/breadth20/pairs.csv`, `runs/breadth20/selection.json`.
- Inputs and paired seeds: `runs/breadth20/manifest.csv`.
- Raw predictions: `results/breadth20.csv`; remote per-run reports downloaded to `runs/breadth20/reports/`.
- Audited run table: `results/breadth20_verified_runs.csv`; paired-seed table: `results/breadth20_replicate_pairs.csv`; target table: `results/breadth20_targets.csv`.
- Regenerate: `.venv/bin/python runs/breadth20/summarize.py`.
