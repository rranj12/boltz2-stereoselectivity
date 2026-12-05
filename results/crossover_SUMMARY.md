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

## Headline: Boltz never built the requested enantiomer pair

Read this before the gating table below, because it governs how that table can
be read.

For an enantiomeric pair the two members request opposite configurations, so a
valid comparison needs Boltz to realize **different** stereoisomers for them.
Counting what it actually realized, per replicate, across the 30 native
replicate-pairs:

| what Boltz built for (member a, member b) | count | is the comparison valid? |
|---|---|---|
| correct, correct | **0** | would be valid — never happened |
| flipped, correct | 17 | **void** — both converged on one molecule |
| correct, flipped | 10 | **void** — both converged on one molecule |
| flipped, flipped | 3 | valid, but with the two identities swapped |

**27 of 30 comparisons are void.** One member came out as requested and the
other inverted, so both runs ended up as the *same* stereoisomer and the
measured Δpred is a molecule against itself. A near-zero Δpred there is
arithmetic, not evidence about stereoselectivity.

That leaves **n = 3** genuine two-molecule comparisons, and in all three Boltz
inverted *both* members — so the identities are exchanged and the expected sign
of Δpred is reversed relative to Δexp.

Mean |Δpred| is 0.063 over the 3 valid comparisons and 0.064 over the 27 void
ones: indistinguishable. That is *consistent* with genuine insensitivity, and
it is not evidence for it at n = 3. **The stereoselectivity question is not
answered by this run.** What is firmly established is the upstream failure,
and the next section says what shape it has.

## The failure is convergence, not random inversion

The table above is naturally read as Boltz inverting stereocentres at roughly a
coin flip. That reading is wrong, and the distinction decides which experiments
are worth running.

Counting *distinct realized molecules per pair* instead of per-run verdicts —
native arms, 2 members × 6 replicates = 12 runs per pair, none unreadable
(`analyze.isomer_convergence`):

| pair | runs | distinct isomers built | modal share |
|---|---|---|---|
| CHEMBL5428562… | 12 | **1** | 100% |
| CHEMBL3633801… | 12 | 2 | 83% |
| CHEMBL4225519… | 12 | 2 | 83% |
| CHEMBL3974102… | 12 | 2 | 67% |
| CHEMBL5911226… | 12 | 2 | 58% |

One pair built **the same molecule in all 12 runs** — both enantiomers, six
replicates each, one answer.

Mean modal share is 78%. The null is **not** 50%: modal share is a maximum over
two counts, so independent fair-coin inversion already averages 61% at 12 runs,
and scoring against 50% would invent a margin about the size of the effect.
Against the correct 61% null, P(mean modal share ≥ 0.78) ≈ 2 × 10⁻⁴ by Monte
Carlo, and a 12:0 pair arises in 0.3% of null draws.

So **Boltz-2 prefers one stereoisomer per scaffold and builds it largely
regardless of the configuration requested.** The requested configuration is a
weak input, not a respected one. This explains the otherwise odd zero in the
table above: both members cannot come out correct when both collapse onto the
same preferred isomer.

Two consequences for what to do next:

- **Void comparisons are not a yield problem to be out-sampled.** They are the
  predictable behaviour of a model with a favourite answer. More replicates buy
  usable comparisons only at the rate the preference is incomplete, which is
  pair-dependent and, for at least one pair here, zero.
- **Diastereomers inherit this exactly.** They share a scaffold and differ at
  some centres; a model converging to its preferred configuration at each
  centre collapses them onto one molecule too. The diastereomer arm should not
  be run before something is shown to make the model honour the requested
  configuration — `--use_potentials` being the candidate, and the cheap test.

n = 5 pairs. The effect is strong and consistent across them, but five
scaffolds is five scaffolds.

## Per-pair gating (dominated by void comparisons)

Each pair against σ measured from its own six replicates. Threshold is
`2σ√(2/n)`, two standard errors of a difference of means. Because 27 of 30
constituent comparisons are void, the Δpred column below mostly measures pose
noise between two copies of one molecule, **not** a stereochemical difference:

| pair | n | σ | threshold | Δpred | Δexp | verdict |
|---|---|---|---|---|---|---|
| CHEMBL3633801… | 6 | 0.142 | 0.164 | −0.028 | **+4.033** | within noise |
| CHEMBL3974102… | 6 | 0.097 | 0.112 | −0.036 | +0.068 | within noise |
| CHEMBL4225519… | 6 | 0.347 | 0.400 | +0.099 | **+3.715** | within noise |
| CHEMBL5428562… | 6 | 0.162 | 0.187 | +0.038 | +0.004 | within noise |
| CHEMBL5911226… | 6 | 0.267 | 0.308 | +0.015 | +0.555 | within noise |

0 of 5 pairs resolve above their own noise, and the thresholds are genuinely
tight — 0.164 for the first pair against a measured effect of 4.033. But the
gate is being applied to a Δpred that, for 27 of 30 constituent replicates,
compares one stereoisomer with itself. So this table does **not** support
"an effect 25× smaller would have been visible": the effect was not present in
the inputs being differenced. The precision is real; the contrast is not.

Supporting figures, native run: mean |Δpred| 0.064 against mean |Δexp| 1.675;
sign accuracy 0.53 (chance); flat fraction 1.00 — all subject to the same
caveat. The reflection run's native arms behave identically at 3 replicates
(mean |Δpred| 0.101, flat fraction 1.00).

To get a usable answer the run must condition on the Checkpoint 3 verdict and
keep only replicates where the two members realized different stereoisomers.
Observed yield is 3/30 = 10%, which invites the arithmetic that ~60 replicates
per arm per pair buys ~6 usable comparisons — about 600 runs, ~22 GPU hours.

**Do not budget from that number.** It treats 10% as a per-draw probability,
and the section above shows the misses are not independent draws: the model
prefers one isomer per scaffold, so yield is a property of the pair rather than
a rate to sample against. For the pair that built one molecule in 12 of 12
runs, the expected yield is at or near zero and no replicate count fixes it.
Scaling replicates would spend most of the GPU time on the pairs least able to
repay it.

The lever is making the model honour the requested configuration, not
out-sampling its preference. `--use_potentials` cut initial-stage flips to 0/18
in the earlier pilot; testing whether that carries to the affinity stage is
cheap, and it gates every experiment downstream of it — including the
diastereomer arm below.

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
channels requires diastereomers: a pair differing at *some but not all*
stereocentres, so that the graph changes without the conformer being a pure
reflection.

**StereoAtlas cannot supply them, and relaxing the filters will not help.** An
earlier revision of this file called that a `shortlist.py` curation filter
rather than new machinery. That was wrong, and wrong in an expensive way: the
filter change it suggests returns an empty set, which looks like a curation
accident rather than a structural limit.

The archive is built from eutomer/distomer pairs, and that relationship means
inversion of the *whole* molecule. Every centre flips together, so a candidate
with five stereocentres is no more likely to yield a diastereomer than one with
a single centre. Checked directly against `classify_pair`, over the 2456 human
candidates in `candidates.csv` with ≥2 stereocentres: the first 80, and a
further random 100 (`sample(100, random_state=0)`, spanning 2–5 stereocentres).

    180 of 180 classified `enantiomers`. Zero diastereomers.

So the graph channel is not measurable on this archive at any sample size. A
diastereomer arm needs epimer pairs assembled from ChEMBL directly — a second
curation path with its own same-assay requirement, not a flag on the existing
one. Budget it as new work.

And budget it *after* the inversion problem, not before: diastereomers share a
scaffold and differ at some centres, so a model that converges on its preferred
configuration per centre collapses them onto one molecule exactly as it does
enantiomers. Curating them before `--use_potentials` is shown to work would buy
a second void table at a higher price.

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
  condition on them, which is why 27 of 30 comparisons are void. See the
  headline section: this is not mild attenuation, it removes the contrast
  from the great majority of the data.
- An earlier revision of this file led with "Boltz-2 does not distinguish
  enantiomers" and cited the gating table as showing a flat response to a
  4-log-unit effect. That claim rested on comparisons where Boltz had built
  the same molecule twice, and is not supported. Corrected above.
