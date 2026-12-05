# boltz2-stereoselectivity

**Does Boltz-2's affinity head respond to stereochemistry?**

Enantiomers have identical atom connectivity and formula but opposite stereochemistry.
They provide a controlled probe of whether predicted affinity differences recover measured
stereoselectivity. Flat predictions on experimentally selective pairs indicate a failure to
recover that selectivity; they do not by themselves prove that the model ignores geometry.

The benchmark separates three questions: did structure generation preserve the requested
stereo, did affinity prediction recover experimental ordering and magnitude, and how much
of that prediction depends on the coordinates supplied to the affinity head?

## Status

> This document is the current state of the project. Two companion documents are kept for
> reference and are explicitly frozen at earlier dates: the mechanistic arm's design
> rationale in [README.mechanistic-arm.md](README.mechanistic-arm.md), and the run order,
> pipeline map and trap list in [NEXT.md](NEXT.md).

### Headline finding

**Boltz-2 does not build the enantiomer it is asked for — it builds the one it prefers.**
Across 5 pairs × 2 members × 6 replicates, the model converged on one stereoisomer per
scaffold: mean modal share 78% against a correct null of 61%, p ≈ 2 × 10⁻⁴ by Monte Carlo,
with one pair producing the same molecule in all 12 runs. The requested configuration is a
weak input, not a respected one.

This voided **27 of 30** paired comparisons — both members realized the *same* molecule, so
the measured Δpred compares a molecule against itself and a near-zero result there is
arithmetic, not evidence. **The stereoselectivity question is therefore not yet answered**;
what is established is the upstream generation failure and its shape. Full reasoning,
including why more replicates do not fix this, is in
[results/crossover_SUMMARY.md](results/crossover_SUMMARY.md).

Two consequences: `--use_potentials` (0/18 initial-stage flips in the pilot) is the next
lever to test, and the diastereomer arm should wait behind it, since diastereomers share a
scaffold and collapse the same way.

### Everything else

Stereo verification, basic evaluation and curation helpers are implemented and unit-tested.
The upstream StereoAtlas candidate archive is downloaded and gitignored; provenance and
schema notes are in [data/external/SOURCES.md](data/external/SOURCES.md).

A three-pair human PIN1 instrumentation pilot completed all 36 Modal cases on 2026-11-26
(three seeds × two ligands × initial steering off/on).
See [data/pilot/README.md](data/pilot/README.md) for assay provenance and limitations.
The [pilot results](data/pilot/RESULTS.md) show initial stereo flips falling from 9/18 without
steering to 0/18 with steering, while affinity-stage flips were 9/18 and 10/18 respectively.
Both experimentally selective pairs had near-zero mean predicted differences in both arms.
These are single-sequence, one-target results; they do not isolate coordinate sensitivity.
The full 40–80-pair benchmark remains unbuilt. Local validation passes 226 tests, including
simulated head capture and deliberately inverted coordinates. Raw GPU artifacts and
per-run reports are stored separately in `results/pilot/` and the dedicated Modal volume.

**The noise floor is measured.** 48 Modal runs with real MSAs — three ligands × two arms ×
eight replicates of one identical input. Full numbers and reading in
[results/noise_floor_SUMMARY.md](results/noise_floor_SUMMARY.md). Three results carry
forward into every later run:

- σ ≈ 0.25 pAct pooled, but 0.038 to 0.556 across the three ligands. A single flat
  threshold is the wrong instrument at that spread, so `analyze.py` now gates each pair
  against its own floor and reports the pooled view beside it.
- `native − substituted = −0.024 pAct`. The unseeded ETKDG conformer contributes nothing
  measurable, so pinning it is **not** required for a paired comparison. The substitution
  machinery stays for provenance, not for variance reduction.
- 18 of 48 runs scored an inverted stereocentre while the parsed input and reference
  conformer were correct in all 48 — the inversion is downstream, in structure generation,
  and the ranked CIF agrees with what was actually scored on only 27 of 48 runs. This is
  what Checkpoint 3 capture exists to see, and it is why paired analysis must condition
  on that verdict rather than average over it.

| Module | Implemented |
|---|---|
| `stereobench.stereo` | Stereo completeness, pair classification, 3D reassignment, symmetry-aware comparison of tetrahedral and E/Z stereo |
| `stereobench.boltz_io` | Boltz YAML generation, affinity JSON parsing, ligand atom limit |
| `stereobench.metrics` | Paired deltas, sign accuracy, flat fraction, conditional summaries, replicate standard deviation |
| `stereobench.curate` | Local candidate join, cached ChEMBL requalification, pair CSV writer |
| `stereobench.capture` / `run_boltz` | Exact affinity-input capture, named-atom reconstruction, four-stage stereo report |

Next steps:

1. **Test whether `--use_potentials` carries to the affinity stage.** It cut initial-stage
   flips to 0/18 in the pilot, but Boltz hard-disables steering for the affinity pass
   (`main.py:1387-1389`), so it may not help where it matters. Cheap, and it gates
   everything below: without the model honouring the requested configuration, paired
   comparisons keep coming back void.
2. Finish the [primary-source and construct audit](data/pilot/AUDIT.md); the pilot includes
   a review-derived Ki pair and two IC50 pairs from one assay.
3. Curate additional targets before expanding to 40–80 pairs. Diastereomer controls
   are needed too, but not from this archive: StereoAtlas holds eutomer/distomer
   pairs, which invert every centre at once, so 180 of 180 sampled multi-stereocentre
   candidates classify as enantiomers. They require a separate ChEMBL epimer pass
   — see *The graph channel was not measured* in
   [`results/crossover_SUMMARY.md`](results/crossover_SUMMARY.md).
4. Add controlled coordinate substitutions with fixed upstream representations for claims
   about information pathways. The capture hook alone does not perform those interventions.

## Install and test

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e '.[dev]'
.venv/bin/python -m pytest -q
```

Boltz is a separate GPU-environment install, pinned in `requirements-boltz.txt` to commit
`b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc` (2.2.1). The Modal image also pins Torch, NumPy
and RDKit. The wrapper rejects a Boltz install whose Git revision does not match.

## Run the instrumentation pilot

```bash
.venv/bin/python scripts/prepare_pilot.py
modal run scripts/modal_pilot.py           # one validation case
modal run --detach scripts/modal_pilot.py --full  # 36 sequential cases, one GPU at a time
.venv/bin/python scripts/summarize_pilot.py
```

Preparation queries public ChEMBL/UniProt endpoints. Modal commands use the active Modal
profile and incur GPU/storage usage. The runner uses one A100-40GB, with a 30-minute timeout
per case, and stores weights and run artifacts in volume `cs279-boltz-stereo-pilot`.
All pilot cases explicitly use `msa: empty`; this is a single-sequence baseline.

The runner saves each case's four-stage stereo report, affinity, seed, command, dependency
versions and checkpoint SHA-256 hashes. Reports are copied to `results/pilot/`; exact head
inputs and reconstructed ligand MOL files persist in the Modal volume under `/runs/<case>/`.
Completed cases are reused only when their saved case metadata match. Retrieve raw artifacts:

```bash
# Use a Python environment with the Modal client installed.
python scripts/download_pilot.py
```

Rerun the same `--full` command after an interruption to resume from saved reports.
The runner queues the bounded batch up front with Modal's durable `spawn` calls;
`max_containers=1` still limits execution to one GPU at a time. Detached mode lets queued
work continue after a local-client disconnect. Reports also persist in the volume if the
local process cannot receive them.

The capture hook wraps the pinned `AffinityModule.forward` and saves the actual `x_pred`
argument before calling the unmodified head. Both ensemble calls are saved and their
coordinates must agree. The ligand graph comes from Boltz's own processed molecule, mapped
by its atom names, so bonds are not guessed from distances. Verification reads only the
trusted molecule pickle generated by this run; do not pass third-party pickles to it.
A failed or missing capture prevents the case from being marked complete.

## Stereo verification

`classify_pair` first rejects undefined stereo as `incomplete_stereo`, including undefined
potential tetrahedral centres and double bonds. It then distinguishes identical structures,
enantiomers, diastereomers and different constitutions. Enantiomers are identified by
canonical equality to a reflected structure, so meso compounds remain identical to their
mirror images.

Label dictionaries use atom indices local to each molecule. `compare` establishes explicit
atom correspondences without stereo and considers graph symmetries; neither raw indices nor
canonical ranks are assumed comparable between molecules. The search is capped at 10,000
matches, so very highly symmetric cases need separate review.

For predicted geometry, first call `mol_from_3d` to discard stored stereo tags and reassign
stereo from coordinates, then compare the returned molecule to the requested molecule.
The pilot reconstructs ligands from named atoms in the captured tensors and Boltz’s
initial `pre_affinity` NPZ. General CIF import is not implemented.

| Verdict | Meaning |
|---|---|
| `correct` | All checked tetrahedral and E/Z configurations agree |
| `flipped` | All tetrahedral centres inverted, with E/Z unchanged |
| `partial` | Other stereo changes, including E/Z changes even without chiral atoms |
| `ambiguous` | Undefined or unreadable stereo, no checkable stereo, or no graph match |

`StereoCheck.n_inverted` counts atom-centre changes; `n_changed_bonds` counts E/Z changes.
The supported benchmark scope is tetrahedral and double-bond stereo, not a validated
atropisomer benchmark. Ambiguous predictions are excluded from the current metric summary.

## Curation and pair-set design

`curate.candidates` joins `FAMILY_MINMAX_FOLD.csv` to
`TRUE_ISOMER_LITERATURE_CLEAN.csv` using family and stereo-variant identifiers to resolve
ChEMBL compound IDs. The fold tables alone do not identify both members by isomeric SMILES.
See the source notes for limitations of the other archive tables.

`curate.requalify` queries ChEMBL activities for both molecules, the requested activity type
and target. Returned records are checked again for target and activity type before selecting
a shared assay. Censored or QC-flagged measurements, missing pChEMBL values, incomplete stereo,
non-stereoisomer pairs and oversized ligands are rejected. Eutomer ordering is recomputed
from the selected ChEMBL measurements rather than copied from the archive.

The current selection policy chooses the shared assay with the most records, then the first
eligible record for each member. It does not aggregate replicates or try another assay if
that selection fails QC. Target lookup returns the first available UniProt component.
These choices require manual review before freezing the benchmark, particularly for
multi-component targets. Candidate counts are not counts of qualified benchmark pairs.

Include both experimentally selective pairs and near-zero pairs: a useful model should
recover differences where they exist without inventing them where they do not.
Current experimental-Δ group cutoffs are provisional: at least 1.0 pAct unit for `tail`,
at most 0.3 for `near_zero`, and `mid` otherwise. These are separate from prediction-noise
thresholds. The final [schema](data/pairs/SCHEMA.md) still lists `control` rather than `mid`;
resolve that distinction before releasing the dataset. Diastereomer and scaffold-edit
control sets have not been curated.

## Metrics and interpretation

All deltas use pAct space, where higher is stronger. `Affinity.pic50` converts the Boltz
score to `6 - affinity_pred_value` before comparison.

- **Sign accuracy:** matching directions among nonzero experimental and predicted deltas.
  Exact predicted ties are excluded, so interpret this alongside flat fraction.
- **Flat fraction:** proportion with |Δpredicted| at or below a supplied threshold.
- **Per-pair gating:** each pair judged against σ measured from its own replicates, not
  the pooled floor, since the measured floor varies by more than 10× between ligands and a
  pooled threshold is simultaneously too strict for the quiet targets and too loose for the
  noisy ones. The threshold is `2σ·√(2/n)` — two standard errors of a *difference of
  means*, so replicate count sets resolution: 2.83σ at n=1, 1.15σ at n=6. `analyze.py`
  prints both views and names any pair the two gates disagree about. A pair with no
  measured σ is skipped rather than lent the pooled one.
- **Mean absolute deltas:** experimental and predicted effect magnitudes.
- **Same-stereoisomer conditional:** mean |Δpredicted| among pairs whose supplied canonical
  realized isomeric SMILES match. Per-member correctness labels cannot identify this group.

Matching stereochemistry does not establish identical poses, protein contacts or upstream
representations. Neither zero nor nonzero Δ in this conditional establishes which pathway
the affinity head uses. Isolating coordinate sensitivity requires controlled coordinate
substitutions with upstream representations held fixed and a measured noise floor.
The pilot summary reports the mean and sample standard deviation of paired deltas across
seeds. Δ correlation and confidence intervals are not implemented.

Boltz exposes `--seed`. Record seeds and replicate identical inputs across seeds.
`noise_sigma` returns the sample standard deviation for one input; it does not estimate
uncertainty in paired differences or choose evaluation thresholds automatically. Calibrate
those using pilot replicates, including any covariance from matching seeds across a pair.

## Boltz interface and affinity-stage instrumentation

These notes refer to the upstream [prediction documentation](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/docs/prediction.md)
and [CLI source](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/main.py), inspected
on 2026-11-24 and checked against the pinned source on 2026-11-26.

- `--use_potentials` enables steering for the initial structure pass; it defaults to off.
- `--diffusion_samples_affinity` is separate from `--diffusion_samples`.
- Affinity emits one `affinity_<name>.json` per input, not per diffusion sample.
- `affinity_pred_value` is log10(IC50 in µM), so lower is stronger.
- Affinity accepts one ligand chain, at most 128 atoms, with at most 56 recommended.
- Use the same protein MSA for both members and record checkpoint, commit and run settings.

**The affinity pass is separate.** The CLI runs an affinity checkpoint with its own sampling
settings and explicitly disables steering guidance for that pass. The model selects its
highest-ipTM sample for affinity scoring. `BoltzAffinityWriter` writes scores without those
coordinates. Checking the initial output CIF does not verify the coordinates seen by the
affinity head, and `--use_potentials` alone is not an affinity-stage chirality-rescue
intervention. See the [model](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/models/boltz2.py)
and [writer](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/write/writer.py).

**Upstream representations must be controlled.** The head receives learned input and pair
representations as well as predicted coordinates. The
[atom encoder](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/modules/encodersv2.py)
uses reference-conformer positions, so stereo information may already be present upstream.
Accurate enantiomer ranking alone does not isolate use of the final predicted pose.

| Checkpoint | Current support |
|---|---|
| Parsed input and reference conformer | Compare input SMILES to Boltz’s processed graph and captured reference-conformer coordinates |
| Initial predicted complex | Reconstruct the named ligand from the initial `pre_affinity` NPZ |
| Actual affinity-stage complex | Capture the exact head inputs, verify ensemble agreement, reconstruct and check ligand stereo |
| Affinity output | Per-run score and stereo reports; pilot paired tables and replicate summaries |

## Prior work


- Goddard & Croll, UCSF ChimeraX analysis (2026) — flipped stereocenters in 27 of 52 HIV-protease
  ligands; 3 of 50 with steering. Establishes the *generation* error, not an affinity failure.
- Ujihara, *Pose-to-Affinity Information Flow in Boltz-2* (2026 preprint) — substituting
  crystallographic poses moved affinity <3-fold.
- Fried / Rowan (Nov 2026) — rescoring alternative poses with fixed upstream representations gave
  median affinity ranges of 1.16-fold with MSAs, 1.20-fold without. Explicitly did not evaluate
  experimental affinity accuracy.
- Schneider, Lewis, Fechner & Ertl, *Chiral Cliffs*, ChemMedChem 2018;13(13):1315–1324 — the
  origin of the question at archive scale.

The intended deliverable is a curated pair set, stereo verification tools and an evaluation
harness. Both successful and unsuccessful affinity ranking are useful outcomes; attributing
either to a particular information pathway requires the controls above.

## Licence

MIT (code). Upstream datasets retain their own licences; see
[data/external/SOURCES.md](data/external/SOURCES.md).
