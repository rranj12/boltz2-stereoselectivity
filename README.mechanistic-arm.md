# Mechanistic arm — design rationale

*Companion to the main [README](README.md), which holds the current state of the project.*

**Does Boltz-2's affinity head respond to stereochemistry?**

Enantiomers are the cleanest possible probe of a structure-based affinity model.
Identical atoms, identical bonds, identical formula, identical 2D graph, but mirror-image
geometry. Experimentally, one enantiomer frequently binds far more tightly than the other.
If Boltz-2 assigns them the same affinity, the head is reading chemistry and not shape. That is the premise the project began with; *Why reflection, and not the
enantiomer pairs, carries the result* below revises it, and the revision is the main
methodological claim here.

There is a second, already-documented failure to attach this to: Boltz-2 often generates the
wrong enantiomer from a stereo-specified SMILES. That allows the paired question — *when the
geometry comes out mirrored, does the predicted affinity follow the geometry or the input
string?*

Existing probes of Boltz-2's coordinate sensitivity have all worked the protein side
(mutate the pocket, shuffle targets) or substituted whole poses. 

## Status

> **This document describes the mechanistic arm's design, and its Status section below is
> frozen at the state before the GPU runs.** The runs have since happened: see
> [`results/noise_floor_SUMMARY.md`](results/noise_floor_SUMMARY.md) and
> [`results/crossover_SUMMARY.md`](results/crossover_SUMMARY.md) for what they found, and
> the main [README](README.md) for the current state of the project. Kept because the
> design rationale below — in particular *Why reflection, and not the enantiomer pairs,
> carries the result* — is what the runs were built to test.

Everything that can be built without a GPU is built, tested and verified against a real Boltz
install. At the time of writing, no inference had been run; the remaining gate was GPU time,
and the first hour of it belonged to the noise floor.

**Done**

- `stereobench.stereo` / `boltz_io` / `metrics` / `curate` / `chembl` / `conformer` /
  `structure` — implemented, 103 unit tests passing.
- StereoAtlas acquired (Zenodo 23158759, CC BY 4.0), MD5s checked against the record manifest,
  provenance recorded in `data/external/SOURCES.md`. Gitignored when this was written;
  committed to the repository since 2026-12.
- Schema verified against the real headers rather than the paper. Two corrections matter:
  the fold tables are **family-level and do not identify the two members**;
  `TRUE_ISOMER_LITERATURE_CLEAN.csv` is the per-member table, joined on
  `stereochemical_family_id` + `stereochemical_variant`. 60,462 of 65,780 fold rows resolve
  both members to distinct ChEMBL ids.
- **Boltz source audited** at `v2.2.1` (`b1ebfc4`). Both open questions are answered and a
  third channel was found that the original framing missed — see *Source findings*.
- **ChEMBL requalification done.** `data/pairs/pilot.csv` holds **261 verified enantiomer
  pairs over 150 targets**, every pair same-assay and uncensored, 39 candidates rejected. By
  measured Δ: 133 tail (median 3.21 pAct, ≈1600×), 109 near-zero (median 0.006), 19 middle.
  10 pairs carry a cutoff flag; dropping all 10 leaves the tail median unchanged. 71 pairs
  (27%) had more than one candidate assay and so are the only rows an assay-choice rule could
  have biased — which is why that rule is outcome-independent and recorded per row.
- **Conformer substitution verified end to end** against a real install.
  `scripts/verify_substitution.py` confirms our pickled mol round-trips through Boltz's own
  loader with atom names and conformer intact, that the surviving coordinates are ours rather
  than a re-embedded ETKDG conformer, that `parse_ccd_residue` accepts it, and that native and
  reflected arms come back with opposite handedness. **The crossover arm needs no fork.**
- **Target sequences resolved** — 145 of 150 targets, covering 255 of 261 pairs (98%). The
  misses are all over the 2000-residue cap.
- **Pilot run materialised and preflighted.** `runs/pilot/` holds 60 inputs (5 pairs × 4 arms
  × 3 replicates) with a generated `run.sh` carrying the manifest's seed per input, plus 8
  cached MSAs so every arm of a pair shares one alignment. `scripts/preflight.py` passes on
  everything checkable without Boltz's molecule dictionary.
- **The analysis can tell the hypotheses apart.** `scripts/analyze.py --synthetic
  {conformer,smiles,flat}` fabricates outputs under a stated hypothesis and runs the real
  analysis path over them; it identifies all three. A power check, not a demo.

**Remaining, in order**

1. **Noise floor σ.** The go/no-go gate, and the first GPU hour. If σ is 0.5 pAct and pairs
   differ by 0.3 there is no finding in either direction and no amount of curation rescues it.
   `scripts/build_noise_floor.py` emits two arms: `substituted` pins the reference conformer so
   only Boltz's own stochasticity varies, `native` lets Boltz embed its own and is additionally
   unseeded. The gap between the two σ values *is* the contribution of the unseeded conformer.
2. **The crossover, on 3–5 pairs.** The headline experiment, already built in `runs/pilot/`.
   Needs no experimental data, so it does not wait on anything above.
3. **The chemistry arm**, over `pilot.csv`. Corroboration, not headline — see *Why reflection,
   and not the enantiomer pairs, carries the result*.

**Known limitation, not a blocker.** The affinity head scores coordinates it diffuses itself
and nothing writes them to disk, so checkpoint 3 is unreachable and any stereo verdict read
from an output CIF is checkpoint 2. A patched Boltz would reach it (capture point
`boltz2.py:624`). This was a blocker when the crossover was thought to need a fork; it no
longer is, and it is better stated in the writeup as an identification limit than engineered
around.

## What's here

| Module | Does |
|---|---|
| `stereobench.stereo` | CIP labelling from SMILES and from 3D; enantiomer / diastereomer classification; requested-vs-realized comparison |
| `stereobench.boltz_io` | Boltz-2 YAML with an affinity request; parse `affinity_<name>.json`; enforce the affinity ligand-size limits |
| `stereobench.metrics` | Paired metrics, the noise floor, and the key conditional |
| `stereobench.curate` | StereoAtlas joins, plausibility and enantiomer-candidate filters |
| `stereobench.chembl` | SMILES, same-assay lookup, qualifiers, target sequences |
| `stereobench.conformer` | builds Boltz's ETKDG reference conformer, reflects it, writes substitutable mols, assembles the 2×2 crossover |
| `stereobench.structure` | reads the predicted ligand out of a Boltz CIF by atom-name mapping onto a template — the missing link between a prediction and a stereo verdict |

Scripts are listed in `NEXT.md`.

Three design points worth knowing, because they are where this kind of benchmark usually
goes wrong:

**Enantiomers are defined exactly, not by counting.** A pair is enantiomeric iff the mirror
image of A is canonically equal to B. The tempting rule — "all stereocenters inverted" —
miscalls meso compounds, which are their own mirror image. `classify_pair` has a test for this.

**CIP labels are keyed by graph-canonical rank**, not atom index. Atom indices are not
comparable between two mols parsed from different SMILES, and the whole benchmark rests on
comparing stereo descriptors across molecules.

**`ambiguous` is a verdict, not a failure.** If a requested stereocenter can't be read off
the predicted geometry, the pair is excluded rather than scored. An unreadable center is
not evidence in either direction.

## Metrics

Per pair, in pAct space (higher = stronger, so predicted and experimental deltas share a
sign convention — `Affinity.pic50` converts):

- **sign accuracy** — does the predicted direction match experiment?
- **Δ correlation** — predicted vs experimental magnitude
- **the key conditional, now three-way** — matched realized geometry is necessary but no longer
  sufficient, because finding 1 opened a second coordinate channel. `metrics.Pair` therefore
  tracks both, and `conditional_state` reports which regime a pair is in:

  | State | Reading |
  |---|---|
  | `stereochemistry_differs` | Δ is expected; compare against experiment |
  | `confounded_by_conformer` | matched poses, mirror-image reference conformers — **ambiguous**, Δ has two live explanations |
  | `pose_channel_isolated` | both channels equalised — a geometry-driven head must be flat, and a non-zero Δ is genuinely unexplained |

  An ordinary run reaches only the first two states: Boltz embeds each member from its own
  SMILES, so their conformers always differ. The third state exists only if conformers are
  substituted deliberately — which is why the crossover arm below is not optional.
  `summarize` reports `mean_abs_delta_pred_isolated` as `None` when no pair reached it, and
  that `None` must not be read as "no effect".

### The noise floor is not optional

The headline result is a null, and a null is unreadable without a noise floor. Boltz-2 **does**
expose `--seed` (`main.py:919`), but it **defaults to None — no seeding** (`main.py:1102`), so
out of the box repeated runs of one input differ by some σ. If σ is 0.4 log units and the pairs
differ by 0.3, there is no finding in either direction. `noise_sigma` measures it, and every
threshold is derived from it rather than chosen by hand. Measure σ before curating the full pair
set — it sets the replicate count for every later run.

Two sources of run-to-run variance, and the seed covers both: the diffusion noise, and the
**random choice of input conformer** (`featurizerv2.py:1193-1198`, unseeded `random.choice`)
plus the **random roto-translation applied to it** (`featurizerv2.py:1494-1499`). Measure σ by
varying `--seed` over a fixed input rather than by rerunning unseeded — same quantity, but
reproducible and attributable.

## Pair-set design

Two groups, not one. Testing only that Boltz-2 *responds* to stereochemistry would be passed
by a model that emits a different number for any perturbed input:

- **tail-enriched pairs** — large experimental Δ, where a flat prediction is unambiguous
- **near-zero pairs** — enantiomers with small measured Δ, where the model *should* be flat

Pairs must come from the **same assay**, not merely the same target and activity type: cross-lab
IC50 variance can exceed the stereochemical effect. Censored values (`>`, `<`) are excluded —
they are the likeliest source of the implausible fold-differences reported in archive-scale
chirality datasets.

### Why reflection, and not the enantiomer pairs, carries the result

The opening framing of this README is the one the project started with: enantiomer pairs are
the cleanest probe. Building the pair set changed that assessment, and the honest statement of
where the evidence now sits is this — **the reflection crossover is the primary result and the
enantiomer pairs are the secondary one.** Three reasons, in increasing order of how hard they
are to engineer around.

**The experimental ground truth is soft.** `pilot.csv` pairs share an `assay_chembl_id`, which
is a strong constraint and not a sufficient one: one assay id does not guarantee one protocol,
one lab or one compound batch. Curating the set surfaced three separate bugs — a near-zero arm
sampled at its tier ceiling, an assay-selection rule that preferred whichever assay most
flattered the hypothesis, and transient empty ChEMBL pages that silently shrank the set — and
every one of them produced a plausible-looking number rather than an error. They were caught.
The reasonable prior is that measurement noise of the same order survives in the published
values themselves, and nothing downstream can separate it from signal.

**The comparison is structurally confounded, by construction.** Boltz embeds a reference
conformer from each member's own SMILES, so the two members of any enantiomer pair *always*
differ in reference geometry as well as in graph. Every ordinary pair therefore lands in
`stereochemistry_differs` or `confounded_by_conformer` and **no ordinary pair can ever reach
`pose_channel_isolated`** (see the conditional-state table above). A Δ between two enantiomers
has at least two live explanations and the pair itself contains no information that separates
them. This is not a curation problem; more or better pairs do not fix it.

**The realized stereochemistry may not be the requested one.** Boltz-2 is documented to generate
the wrong enantiomer from a stereo-specified SMILES often enough to matter, so for some fraction
of pairs the quantity actually being compared is not the quantity named.

Reflection has none of these properties. Negating one Cartesian axis of a single conformer
preserves every interatomic distance *exactly*, so `embed_atompair_ref_dist` is bit-identical
and only `embed_atompair_ref_pos` — one `LinearNoBias(3, atom_z)` — sees any change. All four
arms descend from one embedding, so they cannot drift into different torsional minima. The
inputs are substituted rather than re-embedded, so ETKDG's unseeded randomness is removed
rather than averaged over. And the whole arm needs no experimental measurement at all, so none
of the three weaknesses above can reach it. A response is attributable to one layer; a null is
a real null.

**One technical point, because getting it backwards is silent and fatal.** The operation must be
a reflection through a *plane* — negate exactly one coordinate, determinant −1. Negating two
coordinates is a 180° rotation about an axis, determinant +1, which preserves handedness and
would make the entire crossover a no-op that looks like a clean negative result.
`reflect_coords` negates one axis and rejects any other argument; `center_random_augmentation`,
the only transform Boltz applies afterwards, is drawn from SO(3) and so cannot undo it.

**What reflection cannot do, and what the pairs are still for.** The crossover measures whether
the affinity head is *sensitive* to stereochemistry and by which channel. It cannot say whether
the head is *correct*, because it has no notion of which enantiomer actually binds better — both
crossed arms are chemically impossible inputs. Only the experimental pairs connect a prediction
to reality. So they stay in the design, demoted from headline to corroboration: the crossover
establishes the mechanism, the pairs test whether the mechanism produces the right answer on
molecules where the answer is known.

### The crossover arm

The crossover is mechanistic rather than chemical: it uses no experimental measurement at all. `conformer.build_crossover` produces the 2×2 of molecular
graph against reference-conformer handedness.

|  | conformer R | conformer S |
|---|---|---|
| **SMILES R** | `a_native` | `a_crossed` |
| **SMILES S** | `b_crossed` | `b_native` |

Reflection is the right intervention because it is the *minimal* one: mirroring preserves every
interatomic distance exactly, so Boltz's `embed_atompair_ref_dist` channel is bit-identical and
only the displacement channel changes. A response therefore localises to one linear layer.

Two implementation points that are easy to get wrong:

- **All four arms descend from one embedding.** Embedding the two enantiomers separately, even
  under one seed, lands them in different torsional minima — measured deviations exceed 1 Å.
  The arms would then differ in shape as well as handedness and nothing could be attributed.
  `test_independent_embedding_would_NOT_give_a_mirror_image` pins this down.
- **A substituted mol must carry exactly one conformer.** The featuriser picks one at
  `random.choice` (`featurizerv2.py:1193-1198`), so a mol with several reintroduces the
  variance the arm exists to remove.

What each outcome means:

- Affinity tracks the **conformer** → the input channel is live, and the key conditional is
  genuinely confounded.
- Affinity tracks the **SMILES** → something downstream of the conformer carries it.
- Affinity moves for **neither** → stereochemistry has no route to the head except the pose,
  and the original design is clean exactly as written.

The third outcome is the one worth hoping for: the test's best case *restores* the original
experiment rather than complicating it.

Candidate upstream sources are recorded in [`data/external/SOURCES.md`](data/external/SOURCES.md).
StereoAtlas is downloaded and the candidate table is built — see *Pair curation* below.

## Install

```bash
uv venv --python 3.12 .venv && uv pip install --python .venv/bin/python -e '.[dev]'
```
```bash
.venv/bin/python -m pytest -q
```

Boltz itself is a separate install and is not a dependency of this package — the harness shells
out to the `boltz predict` CLI. See [jwohlwend/boltz](https://github.com/jwohlwend/boltz).

## Boltz-2 interface notes

Verified against the source at `v2.2.1` (`b1ebfc4`), not just the docs:

- Steering potentials are **`--use_potentials`, a flag that defaults to OFF**. There is no
  `--no_potentials`; the unsteered arm is the default arm. **But it does not reach the affinity
  stage**: that stage hard-disables `fk_steering`, `physical_guidance_update` and
  `contact_guidance_update` regardless of the flag (`main.py:1387-1389`). Steering can only
  change the structure handed to the affinity stage, never the geometry the affinity head scores.
- Affinity emits **one `affinity_<name>.json` per input**, not per diffusion sample.
  `affinity_pred_value` is log10(IC50) with IC50 in µM, so **lower is stronger**.
- `--diffusion_samples_affinity` (**default 3**, `main.py:1054`) is separate from
  `--diffusion_samples`, and `--sampling_steps_affinity` defaults to 200 (`main.py:1053`).
- Affinity takes **exactly one ligand chain**, ≤128 atoms, with ≤56 recommended — enforced in
  `parse/schema.py:1266-1272`, matching `boltz_io`'s limits.
- `affinity_pred_value` carries a **molecular-weight correction** applied after the ensemble
  average (`boltz2.py:688-697`). MW is identical between enantiomers, so it cancels in Δ — but
  it means the reported number is not the raw head output.
- Both members of a pair must be given the **same MSA**. The protein is identical between
  enantiomers; a differing MSA would inject a difference unrelated to stereochemistry.

## Source findings

Read at `jwohlwend/boltz` `v2.2.1` (`b1ebfc4`), 2026-11-25. Line numbers are that commit.
Both original open questions are answered, and a third channel turned up that the original
framing did not account for.

### 1. No chiral atom feature reaches the model — but chirality still arrives without the pose

The featuriser **does** compute a chiral tag per atom: `ref_chirality`, built from
`GetChiralTag()` over the reference mol (`featurizerv2.py:1227-1231, 1436`) and placed in the
feature dict (`featurizerv2.py:1549`). It is then **never read**. The only consumers of atom
reference features are the atom encoders, which take `ref_pos`, `ref_charge`, `ref_element`,
`ref_atom_name_chars` and `ref_space_uid` (`encodersv2.py:313-325`, `encoders.py:404-425`);
`ref_chirality` appears nowhere under `src/boltz/model/`. So there is no 2D chiral-tag channel.

**That is not the end of it.** `ref_pos` is the **RDKit ETKDGv3 reference conformer**, embedded
from the input SMILES with `AddHs` (`parse/schema.py:1242-1258`, `compute_3d_conformer` at
`:200-250`). ETKDG honours the chiral tags, so **two enantiomers get mirror-image reference
conformers**. The atom encoder embeds pairwise displacement vectors between reference-conformer
atoms through a plain `LinearNoBias(3, atom_z)` (`encodersv2.py:263, 354-381`), which is not
reflection-invariant. The augmentation applied beforehand is a **proper** rotation —
`randomly_rotate` → `random_rotations` (`modules/utils.py:68-76, 99-104`), det +1 — so it
scrambles orientation but preserves handedness.

Consequence for the experiment: stereochemistry can reach the affinity head **through the input
conformer**, on a path that never passes through the predicted pose. A non-zero Δ under the key
conditional therefore does not by itself prove the head is reading its scored coordinates — the
conformer is a live alternative explanation. Distinguishing them needs a third arm: hold the
input SMILES fixed and substitute the reference conformer, or supply both members with the same
conformer. This is a new requirement, not in the original design.

### 2. Confirmed — the affinity head scores its own, unwritten coordinates

The affinity stage is a **second, separate `trainer.predict` run** against a **different
checkpoint**, `boltz2_aff.ckpt` (`main.py:1370-1410`). It takes the rank-0 structure from the
first run as input — written as `pre_affinity_<id>.npz` (`write/writer.py:178-180`), loaded at
`module/inferencev2.py:62-64` — and then **runs its own trunk and its own diffusion** over it
(`recycling_steps=5`, `sampling_steps_affinity`, `diffusion_samples_affinity`;
`main.py:1372-1379`).

The head is then fed the best sample from *that* pass, ranked by ipTM:

```python
argsort = torch.argsort(dict_out["iptm"], descending=True)
best_idx = argsort[0].item()
coords_affinity = dict_out["sample_atom_coords"].detach()[best_idx][None, None]
```
`model/models/boltz2.py:622-626`

`BoltzAffinityWriter` writes **only the JSON summary** — no structure at all
(`write/writer.py:292-330`). So the stereochemistry in the output CIF is from the *structure*
model and is **not** what the affinity head saw. Checkpoint 3 is unreachable with a stock
install, exactly as suspected.

**Capture point for the patch:** `coords_affinity` at `boltz2.py:624`, or equivalently
`dict_out["sample_atom_coords"][best_idx]`. Atom identity and ordering come from the same
`feats`, so a dump there plus the existing structure npz is enough to rebuild the ligand.

### 3. Determinism

`--seed` exists (`main.py:919`) and defaults to None (`main.py:1101-1103`). Unseeded, two runs
of one input differ. See *The noise floor is not optional* for what that implies and for the two
distinct variance sources.

### Verification checkpoints

| Checkpoint | Reachable? |
|---|---|
| 0. Input conformer — what geometry did ETKDG hand the trunk? | yes, but only by re-embedding; not written out. **Newly relevant — see finding 1** |
| 1. Parsed input — did the requested R/S enter correctly? | yes, RDKit on the input SMILES |
| 2. Predicted complex — did structure generation preserve it? | yes, `AssignStereochemistryFrom3D` on the output CIF |
| 3. Affinity-stage complex — did the affinity pass preserve it? | **not without a patch** — confirmed never written; capture at `boltz2.py:624` |
| 4. Affinity output — right direction and magnitude? | yes, `affinity_<name>.json` |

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

This repo is the affinity-side analogue of what PoseBusters does for poses: if Boltz-2 nails
stereo, that is itself a notable result given the mutation-insensitivity literature.

## Licence

MIT (code). Any vendored dataset keeps its own licence — see `data/external/SOURCES.md`.
