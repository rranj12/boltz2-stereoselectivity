# Five-figure formatting pass

## Formatting changes only

- Consistent Arial typography across all five figures. Plot titles are 12 pt,
  axis labels 10.5 pt, major ticks and legends 9 pt, and plot notes at least 8.8 pt.
  Existing bold and italic emphasis is retained.
- White backgrounds, lighter gray axes and tick marks, thinner axes, and more
  whitespace between panels and around legends. No gridlines added or removed.
- Plot canvases enlarged 20% horizontally and 23% vertically. Subplot order,
  grid width ratios, equal-aspect crossover panel, and every data limit retained.
- Workflow text reduced uniformly by 6% and box outlines lightened in weight.
  Shapes, arrow endpoints, routing, text anchors, and probe relationships retained.
- Original color palette, color-to-category mappings, open/filled markers,
  marker sizes, line styles, transparency, reference bands and data-line widths
  retained exactly. No data or annotation coordinates moved.
- Editable SVG with live text, vector PDF with embedded TrueType fonts, and
  400-dpi PNG for every figure. Full artwork bounds plus padding are exported.

## Fidelity procedure

The original plotting scripts and their CSV inputs are the authority. The four
plot figures are constructed by the original code, once, with its original
fixed random seeds. The workflow uses the original drawing statements. Original
files are not overwritten. No new statistical calculation or alternative data
processing is introduced. Existing centered values, medians, standard deviations,
seed jitter and offsets are captured as originally drawn and then frozen.

Before styling, rendered PNGs and extracted PDF text are compared with the
supplied originals. Before and after styling, and again after export, complete
scientific-artist snapshots are compared for exact equality. They cover:

- Coordinates and counts of all line and scatter observations, including original
  jitter and paired offsets; marker shapes, sizes, fills, colors and transparency.
- Every error-bar segment, uncertainty range, median bar, stacked-bar rectangle,
  zero-width bar, reference band, equality line and threshold line.
- Axis scales, limits, tick positions and labels, category order, aspect rules,
  subplot ordering and grid proportions.
- Titles, axis labels, annotations, notes, displayed statistics/counts, legend
  wording/order and handle mappings, and annotation anchor coordinates.
- Workflow shape geometry, arrow endpoints/styles, text anchors and callouts.

Final PDF text also matches source PDF text after whitespace normalization.
Source scripts, CSVs and original figure assets are SHA-256 checked before and
after the process. Full snapshots and hashes accompany this report.

## Figure-level checks

| Figure | Preserved content | Result |
|---|---|---|
| Chirality survival / collapse | 3 series × 4 stages; 6 stacked segments including 2 zero-width segments; all counts, callouts and 50% line | PASS |
| ChEMBL–Boltz-2 | 20 observations; 5 category/validity series; reference band, zero/equality guides, 4 callouts and complete legend | PASS |
| Coordinate probes / target response | 175 scatter observations; 4 median bars; log axis and 0.1 threshold; 40 target means and their ranges | PASS |
| Noise floor / crossover | 48 noise observations and 6 SD ranges; 60 paired-contrast observations; equality line, statistics and all legends | PASS |
| Workflow | 1 canvas, 4 probes, all modules, arrows, scientific text and process relationships | PASS |

## Review flags and verification limits

- The original ChEMBL PNG is not bit-for-bit reproduced: 109 pixels differ by
  at most 2/255 in an RGB channel. Its size and source PDF text match exactly.
  This is consistent with a small raster-rendering difference; its precise cause
  was not established. No value or feature was changed to compensate.
- The other four source PNGs reproduce pixel-for-pixel.
- No scientific value or plotted feature remains unverified against the supplied
  code/PDF. This is a figure-fidelity check, not an independent reanalysis or
  validation of the underlying experiments. Hard-coded scientific wording and
  counts in the source are retained verbatim.

## Files

Each figure has `.svg`, `.pdf` and `.png` exports with its original stem.
`preview_all_five.png` is a viewing montage only, not a manuscript figure.
`fidelity_report.json` records checks and source hashes; `fidelity/` holds the
exact scientific-artist snapshots. Reproduce using
`python3 scripts/restyle_figures.py` with Matplotlib, NumPy, pandas, Pillow and
pypdf available. The original plotting scripts and data must remain present.
