# Noise floor — 48 runs, 3 ligands x 2 arms x 8 replicates

Measured on Modal (A100-40GB, Boltz-2 at `b1ebfc4`), one shared MSA per target,
`--diffusion_samples 1 --diffusion_samples_affinity 3`. Each arm is eight
replicates of **one identical input** differing only in `--seed`, so the spread
is the model's own run-to-run variance and nothing else.

Reproduce with `scripts/read_noise_floor.py --predictions results/noise_floor.csv`.

## σ (pAct)

| ligand | arm | n | σ | mean pIC50 | range |
|---|---|---|---|---|---|
| 0 | native | 8 | 0.272 | 6.101 | 0.903 |
| 1 | native | 8 | 0.418 | 5.949 | 1.341 |
| 2 | native | 8 | 0.051 | 7.390 | 0.169 |
| 0 | substituted | 8 | 0.218 | 6.170 | 0.719 |
| 1 | substituted | 8 | 0.556 | 5.973 | 1.331 |
| 2 | substituted | 8 | 0.038 | 7.415 | 0.122 |

Pooled: native **0.247**, substituted **0.271**. Flat 2σ gate ≈ **0.5 pAct**.

All 48 runs returned, 8 usable replicates in every arm, so no σ here rests on
fewer than 8 points.

## What it says

**1. The unseeded conformer contributes nothing measurable.**
`native − substituted = −0.024 pAct`, against a σ of ~0.25. The substituted arm
pins the reference conformer through a pseudo-CCD pickle; the native arm lets
Boltz run its own unseeded ETKDG embedding. Those are indistinguishable here.
Pinning the conformer is therefore **not required** for a paired comparison —
the machinery to do it works and is worth keeping for provenance, but it is not
buying variance reduction. This is the question the design was built to answer,
and the answer is negative.

**2. A single flat threshold is the wrong instrument.**
σ runs from 0.038 (ligand 2) to 0.556 (ligand 1) — a 14x spread across three
ligands. The pooled 0.25 is an average over systems that behave nothing alike.
The crossover should gate **per target**, not against one global 2σ, or
ligand 2's real effects get buried under ligand 1's noise.

**3. Checkpoint 3 stereochemistry is seed-dependent on identical input.**
18 of 48 runs handed the affinity head an **inverted** stereocentre
(nf0 4/8, nf1 2/8, nf2 3/8 — same marginal counts in both arms, though not the
same replicates). `parsed_input` and `reference_conformer` are `correct` in all
48, so the molecule entering the pipeline is always right: the inversion happens
downstream, inside the structure module. The ranked CIF does not predict it
either — `initial` (Checkpoint 2) and `affinity` (Checkpoint 3) agree on only
27 of 48 runs, near chance. This is exactly the gap the capture hook exists to
expose, and reading stereochemistry off the output CIF would have missed it.

**4. Suggestive, not established: the affinity score may not track the realized
stereocentre.** Within each arm, the mean pIC50 of the `correct` replicates minus
the `flipped` ones is −0.121, +0.205, −0.597, −0.362, +0.025, −0.019 — inconsistent
in sign and inside σ in every arm. With 2–6 runs per cell this is far too thin to
conclude from, but if it holds under the crossover's larger n it undercuts the
premise that Boltz-2's affinity head discriminates stereoisomers at all.

## Cost

47 GPU runs at ~100 s each (one row reused a cached report), A100-40GB at
$0.000706/s ≈ **$3.5**.
