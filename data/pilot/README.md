# PIN1 instrumentation pilot

Prepared 2026-11-26 from StereoAtlas candidates, ChEMBL activity/assay/target records and
UniProt Q13526. `provenance.json` preserves the selected activity IDs, assay descriptions,
source-document metadata and target records. `manifest.json` records the exact full-length
163-residue canonical sequence and UniProt entry version.

All 36 cases completed on 2026-11-26. See [RESULTS.md](RESULTS.md) for paired deltas,
stage-specific stereo counts, independent local verification and execution limitations.

| Pair | Assay | Endpoint | Eutomer / distomer (nM) | ΔpAct | Role |
|---|---|---|---|---|---|
| FAM_4615aa7d5f | CHEMBL5328113 | Ki | 5,600 / 51,000 | 0.96 | Selective enantiomers |
| FAM_e3f310121f | CHEMBL4688201 | IC50 | 8,500 / 9,090 | 0.03 | Near-zero enantiomers |
| FAM_0fc59e0d5e | CHEMBL4688201 | IC50 | 5,040 / 28,520 | 0.76 | Selective enantiomers |

All six selected records have relation `=`, no validity flag, no potential-duplicate flag,
and assay confidence 9 with human PIN1 assigned as a single-protein target. RDKit confirms
fully specified enantiomer relationships. The Ki pair is indexed from a 2023 Perspective (DOI 10.1021/acs.jmedchem.3c00390),
with a likely original experiment traced in [AUDIT.md](AUDIT.md); final structure and
construct checks remain open. The IC50 pairs are indexed
from the 2020 primary study (DOI 10.1016/j.bmc.2020.115878).
The original concentrations are preserved; deltas
in the manifest use ChEMBL's rounded pChEMBL values. Do not combine Ki and IC50 as absolute
potencies; comparisons are within a pair and assay.

This set validates instrumentation; it is not a final benchmark. No pair reaches the current
1.0-log-unit tail cutoff. Two pairs come from the same assay, and all target the same protein.
The near-zero ordering may be experimental noise. The modeled sequence omits the assay's
His tag; exact constructs and primary publications still require audit before release.
A proposed FKBP12 control was held out because its assay described an unknown origin.

Run design: three seeds (11, 29, 47), two ligands per pair, initial steering off/on = 36 runs.
All runs use Boltz's explicit `msa: empty` single-sequence mode. This provides the same
alignment information within and across pairs, but does not evaluate an MSA-rich workflow.
Affinity-stage guidance remains disabled by the pinned upstream CLI.

Source data retain their upstream licences: StereoAtlas CC BY 4.0, ChEMBL CC BY-SA 3.0,
and UniProt CC BY 4.0. See `../external/SOURCES.md` for the archive provenance.
