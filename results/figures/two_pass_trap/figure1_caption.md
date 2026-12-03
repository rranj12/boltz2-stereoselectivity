**Figure 1. Two-pass inference and mechanistic probe design.**
The structure and affinity predictions use separate checkpoints and diffusion
passes. The rank-0 structure from Pass 1 is transferred to the affinity stage
through `pre_affinity_<id>.npz`; the saved CIF is a Pass 1 output. Pass 2 runs
its own trunk and diffusion with steering hard-disabled, selects the highest-ipTM
sample, and supplies its coordinates as `x_pred` to both affinity ensemble
members. The stock affinity writer saves a JSON summary, not these coordinates.
Pass 1 steering is enabled with `--use_potentials` in the illustrated configuration.
Modules and representation icons are schematic; tensor colors are illustrative,
and molecule icons do not depict a particular ligand.

**Probe 1:** a source-level feature-path audit traces the construction of
`ref_chirality` and searches for its consumers in the model. Reference-conformer
geometry (`ref_pos`) is tracked separately through the input encoders.
**Probe 2:** instrumentation captures the selected coordinates at the affinity
module input, assigns their realized stereochemistry, and compares the realized
stereoisomers across paired seeds.
**Probe 3:** an upstream reference-conformer reflection crossover compares
SMILES identity and native versus reflected reference conformers under paired
random seeds. Affinity predictions are compared between the resulting arms. The
annotation is placed at the affinity readout; the reference-conformer
intervention itself occurs upstream.
**Probe 4:** hooks immediately before `AffinityModule.forward` reflect ligand
coordinates about a plane through their centroid or translate them +20 Å along
x, holding protein coordinates and upstream representations fixed. Both ensemble
members are re-scored. These are direct-coordinate sensitivity probes, not
relaxation or redocking experiments.

## Provenance

- Pinned Boltz revision: `b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`.
- [Upstream execution](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/main.py).
- [Sample selection and affinity calls](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/models/boltz2.py).
- Local method sources: `README.mechanistic-arm.md` and
  `src/stereobench/capture.py`.

## Editing and export

- `figure1_two_pass_trap.svg`: editable vector artwork with live text, suitable
  for refinement in Inkscape or Illustrator.
- `figure1_two_pass_trap.pdf`: vector export with embedded TrueType fonts.
- `figure1_two_pass_trap.excalidraw`: native editable elements, with no embedded
  raster images. Excalidraw text weight and arrow rendering can differ from the
  publication exports.
- `figure1_two_pass_trap.png`: 4000 × 1800 pixel preview.
- Regenerate with `python3 scripts/draw_two_pass_trap.py` (Matplotlib required).

Use the SVG/PDF for the manuscript. Check text at the journal's final figure
width before submission; this layout is intended for a full-width figure.
