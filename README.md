<h1 align="center">Boltz-2 Stereoselectivity</h1>

<p align="center">
  <strong>Auditing stereochemical fidelity and coordinate sensitivity in affinity prediction</strong>
</p>

<p align="center">Rishabh Ranjan &nbsp;·&nbsp; Naod Araya</p>

<p align="center">
  <a href="paper/main.pdf">Paper</a> &nbsp;·&nbsp;
  <a href="#results">Results</a> &nbsp;·&nbsp;
  <a href="#method">Method</a> &nbsp;·&nbsp;
  <a href="#getting-started">Getting started</a> &nbsp;·&nbsp;
  <a href="#reproduction">Reproduction</a> &nbsp;·&nbsp;
  <a href="#technical-reference">Technical reference</a>
</p>

---

**Does Boltz-2's affinity head respond to stereochemistry?** Enantiomers share atom
connectivity and molecular formula but have opposite handedness, making them a controlled
probe of stereoselectivity. This repository contains **StereoBench**, the instrumentation,
curation tools, and analysis behind a mechanistic audit of Boltz-2: does the model build the
requested stereoisomer, and how much does its affinity prediction change when the scored
ligand coordinates change?

<p align="center">
  <img src="paper/figures/fig2_stereo_funnel.png" width="900" alt="Chirality preservation across four checkpoints. Steering preserves all initial PIN1 structures, but only 44.4% at the affinity head. Across 20 targets, 46.2% of affinity-stage structures preserve the requested chirality.">
</p>
<p align="center">
  <sub>Requested chirality across the prediction pipeline. Steering rescues the initial PIN1 structures,<br>
  but the separate affinity diffusion pass disables steering and can invert the ligand again.</sub>
</p>

## Results

The study spans **284 GPU inference runs across four cohorts**, with Boltz-2 pinned to
version 2.2.1. The 20-target benchmark contains one enantiomer pair per target and two
paired seeds, for 80 runs.

| Finding | Observation | Interpretation |
|:---|:---|:---|
| **Stereochemical collapse** | 37 of 40 paired-seed comparisons realize the same stereoisomer | Most native affinity differences do not compare distinct enantiomers |
| **Affinity-stage inversion** | 43 of 80 runs invert the requested stereocentre | The exported structure alone cannot verify the geometry actually scored |
| **Reflection response** | Mean absolute shift of **0.0306 pIC₅₀**; all 80 shifts below 0.1 | Weak direct response to ligand reflection with upstream representations fixed |
| **Displacement response** | Mean absolute shift of **0.0417 pIC₅₀** after a +20 Å translation | Small score changes under the tested displacement control |

These results establish a structure-generation failure and weak direct sensitivity to the
**tested coordinate interventions**. They do not establish complete geometry blindness or
correct biological stereoselectivity. The benchmark is a selected 20-target sample with
two seeds per arm; fixed upstream representations can retain information about the
original complex.

Read the [20-target results and limitations](results/breadth20_SUMMARY.md), or the
[paper](paper/main.pdf) for the full analysis.

<details>
<summary><strong>Experimental cohorts and supporting results</strong></summary>

| Cohort | Runs | Purpose | Results |
|:---|---:|:---|:---|
| PIN1 instrumentation pilot | 36 | Compare initial and affinity-stage stereo with steering off/on | [Pilot report](data/pilot/RESULTS.md) |
| Noise floor | 48 | Measure repeated-input variability across three ligands | [Noise-floor analysis](results/noise_floor_SUMMARY.md) |
| Native and reflection crossover | 120 | Audit five enantiomer pairs and reference-conformer substitutions | [Crossover analysis](results/crossover_SUMMARY.md) |
| 20-target benchmark | 80 | Test native pairs and direct affinity-head coordinate interventions | [Benchmark report](results/breadth20_SUMMARY.md) |

The noise floor varies substantially across ligands (σ ≈ 0.038–0.556 pAct), so paired
analysis reports per-pair gates alongside the pooled view. In the five-pair native
crossover, 27 of 30 paired comparisons collapsed onto the same stereoisomer; only three
realized distinct stereoisomers, with both requested identities reversed. Mean modal
isomer share was 78% against a 61% null (Monte Carlo p ≈ 2 × 10⁻⁴), with one scaffold
producing the same stereoisomer in all 12 runs. These comparisons do not answer the
biological stereoselectivity question; the crossover report explains why additional
replicates alone cannot resolve the collapse.

</details>

## Method

The audit separates three questions that an affinity score alone cannot answer:

1. **Structure fidelity.** Track stereochemistry from parsed input and reference conformer
   through the initial structure and the exact coordinates supplied to the affinity head.
2. **Experimental agreement.** Compare predicted and measured paired differences while
   checking whether the two runs actually realized distinct stereoisomers.
3. **Coordinate sensitivity.** Reflect or translate the ligand coordinates at the affinity
   head while holding protein coordinates and upstream representations fixed.

Boltz-2 uses a **separate diffusion pass for affinity scoring**. That pass disables steering
and scores coordinates that are not written to the exported structure file. StereoBench
captures the actual `x_pred` input to `AffinityModule.forward`, reconstructs the ligand
using named atoms, and checks the geometry seen by both affinity ensemble members.

| Checkpoint | What is verified |
|:---|:---|
| Parsed input | Requested stereochemistry in the processed molecular graph |
| Reference conformer | Stereo encoded in the input conformer coordinates |
| Initial complex | Ligand geometry from the initial `pre_affinity` NPZ |
| Affinity-stage complex | Exact captured coordinates used for scoring |

See the [architecture figure](paper/figures/fig1_architecture.png) and
[coordinate-probe figure](paper/figures/fig5_coordinate_probes.png) for the execution path
and intervention results.

## Getting started

From the repository root, install the local analysis package and run its tests:

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e '.[dev]'
.venv/bin/python -m pytest -q
```

Boltz is a separate GPU-environment install, pinned in
[requirements-boltz.txt](requirements-boltz.txt) to commit
`b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc` (2.2.1). The Modal image also pins Torch, NumPy
and RDKit. The wrapper rejects a Boltz install whose Git revision does not match.

## Reproduction

### Inspect the reported results

The repository includes the [raw 20-target predictions](results/breadth20.csv),
[verified run table](results/breadth20_verified_runs.csv),
[paired-seed comparisons](results/breadth20_replicate_pairs.csv), and
[target-level summaries](results/breadth20_targets.csv). Cohort reports above describe
settings, provenance, and interpretation limits; the [paper source](paper/main.tex) and
[figures](paper/figures/) accompany the manuscript.

### Run the instrumentation pilot

```bash
.venv/bin/python scripts/prepare_pilot.py
modal run scripts/modal_pilot.py           # one validation case
modal run --detach scripts/modal_pilot.py --full  # 36 sequential cases, one GPU at a time
.venv/bin/python scripts/summarize_pilot.py
```

Preparation queries public ChEMBL/UniProt endpoints. Modal commands use the active Modal
profile and incur GPU/storage usage. The runner uses one A100-40GB, with a 30-minute timeout
per case, and stores weights and run artifacts in the volume configured in
[`scripts/modal_pilot.py`](scripts/modal_pilot.py).
All pilot cases explicitly use `msa: empty`; this is a single-sequence baseline.

<details>
<summary><strong>Artifacts, resuming runs, and capture behavior</strong></summary>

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

</details>

## Repository guide

| Path | Contents |
|:---|:---|
| [`src/stereobench/`](src/stereobench/) | Stereo verification, Boltz I/O, curation, capture, and metrics |
| [`scripts/`](scripts/) | Input preparation, GPU runners, analysis, and figure generation |
| [`tests/`](tests/) | Unit tests for chemistry, instrumentation, and analysis |
| [`data/`](data/) | Pair tables, schemas, and source provenance |
| [`results/`](results/) | Predictions, audited tables, and experiment reports |
| [`paper/`](paper/) | Manuscript, compiled PDF, and publication figures |

## Technical reference

<details>
<summary><strong>Stereo verification</strong></summary>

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

</details>

<details>
<summary><strong>Curation and pair-set design</strong></summary>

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

</details>

<details>
<summary><strong>Metrics and interpretation</strong></summary>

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

</details>

<details>
<summary><strong>Boltz interface and affinity-stage instrumentation</strong></summary>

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

</details>

## Project notes

The broader 40–80-pair benchmark and diastereomer controls remain future work. The
[PIN1 assay audit](data/pilot/AUDIT.md) documents outstanding provenance and construct
questions. Source and dataset licensing notes are in
[data/external/SOURCES.md](data/external/SOURCES.md).

[README.mechanistic-arm.md](README.mechanistic-arm.md) and [NEXT.md](NEXT.md) retain earlier
design and run-planning notes. Their status statements predate completed experiments;
use the cohort reports linked above for the reported results.

<details>
<summary><strong>Prior work</strong></summary>

- Goddard & Croll, UCSF ChimeraX analysis (2026) — flipped stereocenters in 27 of 52 HIV-protease
  ligands; 3 of 50 with steering. Establishes the *generation* error, not an affinity failure.
- Ujihara, *Pose-to-Affinity Information Flow in Boltz-2* (2026 preprint) — substituting
  crystallographic poses moved affinity <3-fold.
- Fried / Rowan (Nov 2026) — rescoring alternative poses with fixed upstream representations gave
  median affinity ranges of 1.16-fold with MSAs, 1.20-fold without. Explicitly did not evaluate
  experimental affinity accuracy.
- Schneider, Lewis, Fechner & Ertl, *Chiral Cliffs*, ChemMedChem 2018;13(13):1315–1324 — the
  origin of the question at archive scale.

</details>

## License

Code is released under the [MIT License](LICENSE). Upstream datasets retain their own
licenses; see [data provenance](data/external/SOURCES.md).
