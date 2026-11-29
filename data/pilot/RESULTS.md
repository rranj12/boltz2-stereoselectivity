# PIN1 instrumentation pilot

Single-sequence baseline; three seeds per condition.
Steering applies to initial generation; affinity-stage guidance remains off.
This small, one-target pilot does not establish general stereo or geometry sensitivity.

| Pair | Initial steering | Experimental ΔpAct | Mean predicted ΔpIC50 | SD across seeds | Same affinity stereoisomer |
|---|---|---:|---:|---:|---:|
| FAM_0fc59e0d5e:CHEMBL4688201 | False | 0.76 | -0.018 | 0.051 | 3/3 |
| FAM_0fc59e0d5e:CHEMBL4688201 | True | 0.76 | -0.028 | 0.038 | 2/3 |
| FAM_4615aa7d5f:CHEMBL5328113 | False | 0.96 | -0.007 | 0.033 | 1/3 |
| FAM_4615aa7d5f:CHEMBL5328113 | True | 0.96 | -0.015 | 0.054 | 3/3 |
| FAM_e3f310121f:CHEMBL4688201 | False | 0.03 | -0.031 | 0.052 | 3/3 |
| FAM_e3f310121f:CHEMBL4688201 | True | 0.03 | -0.053 | 0.086 | 3/3 |

Stereo verdicts by initial steering condition:

| Stage | Steering off | Steering on |
|---|---|---|
| parsed_input | {'correct': 18} | {'correct': 18} |
| reference_conformer | {'correct': 18} | {'correct': 18} |
| initial | {'correct': 9, 'flipped': 9} | {'correct': 18} |
| affinity | {'flipped': 9, 'correct': 9} | {'flipped': 10, 'correct': 8} |

Exploratory same-stereoisomer conditional (pooled pairs, seeds and conditions):

- Same stereoisomer = True: n=15, mean |Δpredicted|=0.046.
- Same stereoisomer = False: n=3, mean |Δpredicted|=0.024.

Ambiguous stereo is excluded from this conditional. Matching stereochemistry does not
establish matching poses or upstream representations; these pooled observations are not independent.
The paired score table includes all completed runs, including any ambiguous stereo.

Every run captured both affinity-head inputs and verified that their coordinate arrays matched.
Experimental pairs were qualified from ChEMBL records; construct and primary-publication audits
remain necessary before a benchmark release. Near-zero experimental ordering is not a robust sign target.

Snapshot: 2026-11-26. All 36 reports were independently recomputed from downloaded raw
artifacts on the local machine and matched, including all 72 affinity captures and raw scores.
All reports used identical recorded dependency versions, source revision and checkpoint hashes.
Actual GPU variants recorded in run logs: {'NVIDIA A100-SXM4-40GB': 35, 'NVIDIA A100 80GB PCIe': 1}. Modal was requested to use A100-40GB;
the resumed run received a different A100 variant, so hardware was not uniform.

Detailed CSV tables, raw artifacts and `verification.json` are in local `results/pilot/`
(and raw artifacts in Modal volume `cs279-boltz-stereo-pilot`). Regenerate the analysis
with `python scripts/summarize_pilot.py`; this tracked file is a saved snapshot.
