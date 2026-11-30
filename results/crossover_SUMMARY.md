# Crossover — 120 runs, 5 enantiomeric pairs

Two runs on Modal (A100, Boltz-2 at `b1ebfc4`), one shared MSA per target,
`--diffusion_samples 1 --diffusion_samples_affinity 3`. 3.96 GPU hours total.

| run | manifest | design | results |
|---|---|---|---|
| native | `runs/crossover` | 5 pairs × 2 native arms × 6 replicates | `results/crossover.csv` |
| reflection | `runs/reflection_crossover` | 5 pairs × 4 arms × 3 replicates | `results/reflection_crossover.csv` |

Pairs are stratified by measured effect: 2 `tail` (Δ 3.71, 4.03), 1 `middle`
(0.56), 2 `near_zero` (0.004, 0.068). Reproduce with
`scripts/analyze.py --manifest <manifest> --predictions <results>`.

## Headline: Boltz-2 does not distinguish enantiomers

Per-pair gating from the native run, each pair against σ measured from its own
six replicates. Threshold is `2σ√(2/n)`, two standard errors of a difference
of means:

| pair | n | σ | threshold | Δpred | Δexp | verdict |
|---|---|---|---|---|---|---|
| CHEMBL3633801… | 6 | 0.142 | 0.164 | −0.028 | **+4.033** | within noise |
| CHEMBL3974102… | 6 | 0.097 | 0.112 | −0.036 | +0.068 | within noise |
| CHEMBL4225519… | 6 | 0.347 | 0.400 | +0.099 | **+3.715** | within noise |
| CHEMBL5428562… | 6 | 0.162 | 0.187 | +0.038 | +0.004 | within noise |
| CHEMBL5911226… | 6 | 0.267 | 0.308 | +0.015 | +0.555 | within noise |

**0 of 5 pairs resolve above their own noise.** The first row is the one that
matters: a measured 4.03 log-unit difference — roughly 10,000× in potency —
predicted as −0.028, wrong sign, against a detection threshold of 0.164. An
effect 25× smaller than the real one would have been visible. This is a flat
response, not an underpowered measurement.

Supporting figures, native run: mean |Δpred| 0.064 against mean |Δexp| 1.675;
sign accuracy 0.53 (chance); flat fraction 1.00. The reflection run's native
arms agree at 3 replicates (mean |Δpred| 0.101, flat fraction 1.00).

## The graph channel was not measured, and cannot be on this pair set

`mean_abs_graph_effect` came back **exactly 0.0**. That is a tautology, not a
result, and `analyze.py` now detects and says so.

Every pair in `pilot.csv` — all 191 — has exactly one stereocentre, so the two
members are enantiomers. Reflecting member a's conformer therefore reproduces
member b's conformer *exactly*: `a_crossed` and `b_native` carry byte-identical
coordinates (verified, `max|diff| = 0.00e+00`) and return bit-identical scores.
So do `a_native` and `b_crossed`. The 2×2 design collapses to two distinct
cells, and half the GPU time computed duplicate inputs.

**More enantiomer pairs cannot fix this.** For enantiomers, flipping the graph
and reflecting the conformer are the same manipulation. Separating the two
channels requires diastereomers (≥2 stereocentres), of which the curated set
contains none. That is a `shortlist.py` curation filter, not new machinery.

What the degeneracy *does* establish: those paired inputs differ only in their
stored CIP labels, and the predictions agree bit for bit. Declared graph
stereochemistry has **no** path into the affinity head once coordinates are
fixed. Stereochemistry's only route is the geometry.

The conformer channel is measurable and small: mean |effect| 0.086 against
σ 0.195, so unresolved.

## The geometry route is itself unreliable

| stage | native run | reflection run |
|---|---|---|
| parsed input | 60/60 correct | 60/60 correct |
| reference conformer | 60/60 correct | 30/30 — flipped exactly on the 30 crossed arms |
| initial (Checkpoint 2) | 31/60 flipped | 30/60 flipped |
| affinity (Checkpoint 3) | **33/60 flipped** | 30/60 flipped |

The reference-conformer row is a control that passed: the flip count matches
the crossed-arm count exactly, so the substitution delivered what it promised.

Checkpoint 3 inverted in 33 of 60 native runs (55%, against 37.5% on the noise
floor) while the parsed input was correct in all 60. The inversion is
downstream, in structure generation. Combined with the section above, the
picture is complete: the only channel that reaches the affinity head is the
coordinates, and the coordinates' handedness is close to a coin flip.

## Caveats

- 5 pairs, one assay each, all enantiomers, all single-stereocentre. The flat
  response is consistent across the measured-effect range but rests on 5 pairs.
- `n_pose_channel_isolated` is 0 even with four arms, because `build_pairs`
  consumes only the native arms. The headline conditional in `metrics.py`
  remains structurally unreachable as the code stands.
- Checkpoint 3 verdicts are reported but the paired metrics above do **not**
  condition on them. At 55% inversion that attenuates any real effect toward
  zero, so the null is weaker than it looks. Conditioning needs more
  replicates per arm to leave enough usable runs.
