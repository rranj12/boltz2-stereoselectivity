# Revised figure design

## Authorized design changes

- Black headers and body text, replacing the blue workflow text. White text
  inside colored markers/bars is retained for contrast.
- Cohesive navy, muted blue, teal, and pale-blue palette. Orange and amber are
  replaced consistently in every data series, legend handle and callout.
  The explicit source-to-output palette is recorded in the JSON audit.
- Formal descriptive panel headers, as requested. Statistics originally embedded
  in headers are retained verbatim as notes below their panels. Every title
  replacement and relocated statistic is listed in the JSON audit.
- Left-aligned headers, consistent Arial typography, thin gray axes, and more
  deliberate panel spacing. The ChEMBL legend uses two columns in source order.
- Figure 3 is substantially taller. Panel B has light horizontal row guides,
  larger target labels, and its circle/square legend directly above the panel.
  All 40 marker positions, paired offsets, min–max ranges and target order are
  unchanged. The existing reference band and zero line are unchanged.
- Workflow boxes have pale blue-gray fills and fine outlines. All original
  arrows, module geometry, text anchors and probe relationships remain intact.
- SVG with live text, PDF with embedded fonts, and 400-dpi PNG for all figures.

## Data fidelity

The original scripts, figures and CSVs remain untouched. Plot artists are
constructed from the original source once, including the original seeded jitter,
then restyled without new statistical calculations, filtering, interpolation,
or changes to data or annotation coordinates.

Automated comparisons preserve every observation coordinate, marker shape/size,
open/filled encoding, error-bar segment, range, median bar, stacked-bar rectangle,
reference band/line, axis scale/limit, tick label, category order, panel order,
and grid proportion. Colors are checked against the explicit approved palette
mapping, not silently excluded. Header replacements and the retained statistic
notes are the only wording changes. Exported PDF text is checked against that
exact authorized revision. Source files are SHA-256 checked before and after.

| Figure | Preserved observations and encodings | Check |
|---|---|---|
| Chirality survival | 3 series × 4 stages; 6 stacked segments including 2 zero-width segments; all counts and callouts | PASS |
| ChEMBL–Boltz-2 | 20 observations; 5 category/validity series; band, guides and 4 callouts | PASS |
| Coordinate probes | 175 scatter observations; 4 median bars; log scale; 0.1 threshold; 40 target means and ranges | PASS |
| Noise and crossover | 48 noise observations; 6 SD ranges; 60 paired contrasts; equality line | PASS |
| Workflow | All modules, 4 probes, arrows, text anchors and process relationships | PASS |

## How to read Figure 3B

Each row is one target. The circle is the mean affinity change after the +20 Å
ligand translation; the square is the mean after in-place reflection. Each
horizontal line spans the four-run minimum–maximum range. The dashed vertical
line is zero change. Positive values indicate increased predicted pIC50. T, M,
and N retain their original tail, middle and near-zero group meanings.

## Review flag

The ChEMBL source PNG differs from its baseline source-code render at 109 pixels,
by at most 2/255 in an RGB channel; its size and PDF text match. This appears
consistent with a raster-rendering difference, but the precise cause was not
established. No data or feature was changed to compensate. The other four
source PNGs reproduce pixel-for-pixel. This audit checks fidelity to the supplied
code/data and does not independently validate the underlying experiments.

## Deliverables

Each figure has SVG, PDF and PNG exports. `fidelity_report.json` lists source
hashes, approved title changes, retained statistics and checks. `fidelity/`
contains original-data and styled artist snapshots. `preview_all_five.png` is a
viewing montage. Run `python3 scripts/restyle_figures.py` to reproduce this pass.
