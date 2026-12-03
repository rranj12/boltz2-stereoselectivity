# Helvetica publication typography

All five figures are set at 180 mm final width. SVG and PDF carry the final
physical dimensions; PNGs are 600 dpi at those dimensions.

- Helvetica Regular: 5–7 pt general text; 6.5 pt axis labels; 6 pt ticks;
  5.5 pt legends, annotations and values. Workflow body text is 5.5 pt and
  footer text is 5 pt.
- Helvetica Bold: 8 pt lowercase panel letters and 7 pt essential figure
  headings. Panel descriptions and flowchart body labels are regular weight.
- Original mathematical notation is preserved. Math is rendered using the
  registered Helvetica faces; normal superscript sizing is retained.
- Source capitalization is changed only in panel headings, to consistent
  sentence case, and panel identifiers, to lowercase. Terminology is unchanged.
- Original data coordinates, scales, limits, marker encodings, colors, ranges,
  reference elements, annotations and workflow geometry are verified unchanged
  from the approved restyled_v2 series. No new calculations are introduced.
- Figure dimensions and embedded fonts are checked in the PDFs. Text is checked
  against the approved exports, allowing only the listed heading changes.
- The prior baseline flag for 109 small raster-pixel differences in the original
  ChEMBL source render remains documented in restyled_v2; no scientific value
  was changed to compensate.

Use these files at 180 mm width to retain the specified point sizes. Uniformly
shrinking them in a document will also shrink the text. Font files themselves
are not distributed; PDF exports embed font subsets.

`typography_audit.json` records sizes, fonts, content and geometry checks.
Reproduce with `python3 scripts/apply_helvetica_typography.py` on this Mac.
