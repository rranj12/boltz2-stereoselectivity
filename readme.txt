CS279 FINAL PROJECT — SUBMISSION README
=======================================

Does Boltz-2's affinity head respond to stereochemistry?

Repository (full history, same contents as this zip):
  https://github.com/rranj12/boltz2-stereoselectivity


1. WHAT THE PROJECT ASKS
------------------------

Boltz-2 predicts how tightly a small molecule binds a protein. We test whether
its affinity head actually reads 3D geometry, using enantiomers as the probe:
mirror-image molecules with identical atoms, bonds, formula and 2D graph, where
one twin often binds orders of magnitude more tightly than the other. If the
model scores them identically, it is reading the chemical graph, not the shape.

WHAT WE FOUND (read results/crossover_SUMMARY.md first):

Boltz-2 does not build the enantiomer it is asked for. It converges on one
preferred stereoisomer per scaffold and builds that one largely regardless of
the configuration requested — mean modal share 78% against a correct null of
61%, p ~ 2e-4 by Monte Carlo, with one pair producing the same molecule in all
12 runs.

This voided 27 of 30 paired comparisons: both members of the pair realized the
SAME molecule, so the measured prediction difference compares a molecule against
itself. A near-zero result there is arithmetic, not evidence. The
stereoselectivity question is therefore NOT answered by these runs; what is
established is the upstream generation failure and its shape.

We consider the identification of that void a primary result. An earlier draft
of our own summary reported "Boltz-2 does not distinguish enantiomers" from the
same data; that claim is retracted in-place in results/crossover_SUMMARY.md
under "Caveats".


2. WHERE TO START READING
-------------------------

  paper_course_submission/main.pdf    THE WRITE-UP — five pages, then
                                      references and appendices; start here
  README.md                           current state of the project
  results/crossover_SUMMARY.md        the main result and its limits
  results/noise_floor_SUMMARY.md      measured run-to-run variance (the gate)
  STRUCTURAL_CASE.md                  the 3D case study, with the renders in
                                      results/structural_case/
  results/breadth20_SUMMARY.md        the wider 20-target run
  data/pilot/RESULTS.md               earlier 3-pair instrumentation pilot
  FIGURES_AND_PAPERS.md               which figure set is which, and how to
                                      rebuild the manuscripts
  README.mechanistic-arm.md           design rationale (frozen at 2026-11-25)
  NEXT.md                             run order, pipeline map, known traps

README.mechanistic-arm.md and NEXT.md are deliberately frozen at earlier dates
and marked as such at the top; they record the design the runs were built to
test. README.md is the current document.


3. LAYOUT OF THIS ZIP
---------------------

  src/stereobench/          the package (analysis library, no Boltz import)
    stereo.py               CIP labelling, enantiomer/diastereomer
                            classification, requested-vs-realized comparison
    conformer.py            builds and reflects Boltz's ETKDG reference
                            conformer; assembles the 2x2 crossover
    capture.py              hooks Boltz's AffinityModule.forward to record the
                            exact coordinates the affinity head is handed
                            ("Checkpoint 3"), which Boltz never writes to disk
    structure.py            reads the predicted ligand out of a Boltz CIF by
                            atom-name mapping onto a template
    boltz_io.py             Boltz YAML generation, affinity JSON parsing
    metrics.py              paired deltas, sign accuracy, noise floor
    curate.py, chembl.py    pair curation; ChEMBL requalification
    modal_app.py,           GPU execution on Modal
      run_boltz.py, runner_io.py

  scripts/                  entry points; see the pipeline map in NEXT.md
    shortlist.py            StereoAtlas -> candidate pairs
    requalify.py            ChEMBL -> SMILES, assay, qualifier -> pilot.csv
    fetch_sequences.py      ChEMBL target -> UniProt sequence
    fetch_msas.py           one shared MSA per target (cached)
    build_run.py            pairs -> YAMLs, substituted mols, manifest, run.sh
    build_noise_floor.py    replicate inputs for sigma
    preflight.py            catches failures that otherwise appear 20 min into
                            a GPU session
    verify_substitution.py  proves conformer substitution reaches Boltz
    modal_*.py              Modal runners
    analyze.py              outputs -> results tables and metrics
    read_noise_floor.py     outputs -> sigma per arm

  tests/                    230 tests, all passing, ~3 s, no GPU and no network

  data/pairs/
    pilot.csv               261 verified enantiomer pairs over 150 targets;
                            same-assay, uncensored. THE STARTING DATA FILE.
    target_sequences.json   UniProt sequences for those targets
    SCHEMA.md               column contract

  data/pilot/               the earlier 3-pair PIN1 instrumentation pilot:
                            pairs, manifest, provenance, results, source audit

  data/external/SOURCES.md  provenance for the upstream archive (see sec. 4)

  results/                  FINAL OUTPUTS
    noise_floor.csv         48 runs: 3 ligands x 2 arms x 8 replicates
    crossover.csv           5 pairs x 2 native arms x 6 replicates
    reflection_crossover.csv  5 pairs x 4 arms x 3 replicates
    breadth20*.csv          the wider 20-target run
    mirror_probe.csv        the reflection probe
    *_SUMMARY.md            the written analysis of each
    structural_case/        the 3D case study: PyMOL renders of the
                            Checkpoint 2 and Checkpoint 3 poses, plus the
                            .pse sessions. Written up in STRUCTURAL_CASE.md
    figures/two_pass_trap/  the two-pass diagram

  figures/                  generated figure sets. helvetica_publication/ is
                            the current five-figure series; see
                            FIGURES_AND_PAPERS.md

  paper_course_submission/  THE COURSE WRITE-UP: main.pdf, main.tex, its
                            bibliography, style file, figures and build audit
  paper/                    the longer version of the same manuscript

  runs/                     run manifests, generated inputs and per-run
                            reports. Small, and shipped so the reproduction
                            steps in section 5 can be skipped


4. WHAT IS NOT IN THIS ZIP, AND WHERE IT IS
-------------------------------------------

Everything in (a) to (c) below is omitted from this zip for size. All of it IS
in the GitHub repository linked at the top, which was turned into a full
archive in December 2026 and is about 354 MB as a result. So if you would
rather have the complete state than a small bundle, clone the repo; if you only
want to read and run the analysis, this zip is the lighter way in and section 5
works without any of it.

(a) StereoAtlas, the upstream candidate archive — 365 MB.
    Zenodo record 23158759, DOI 10.5281/zenodo.23158759, CC BY 4.0.
    Thangaraj & Murugan, Scientific Data 2026.
    Needed ONLY to regenerate data/pairs/pilot.csv from scratch via
    scripts/shortlist.py. pilot.csv is included here, so nothing in section 5
    requires it. File-level MD5s are recorded in data/external/SOURCES.md.
    Redistribution is permitted by CC BY 4.0, with attribution as recorded
    there.

(b) Raw per-run GPU artifacts — the predicted structures (.cif), captured
    affinity-stage coordinates (.npz) and per-run JSON for every run. These
    live on the Modal volume "cs279-boltz-stereo-pilot" under /data/runs/, are
    retrievable with scripts/download_pilot.py, and are committed to the
    repository under results/pilot/artifacts/. They are intermediate: every
    number we report is already reduced into the CSVs in results/.
    The run MANIFESTS and generated inputs, which are small, ARE in this zip
    under runs/. One worked example of the raw artifacts is included too, in
    results/structural_case/ — that is the case study in STRUCTURAL_CASE.md.

(c) Cached MSAs (data/msa/) — 81 MB, derived, and regenerable with
    scripts/fetch_msas.py. Also committed to the repository.

(d) Boltz-2 itself — a separate install, pinned at v2.2.1, commit
    b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc. https://github.com/jwohlwend/boltz
    This package shells out to the `boltz predict` CLI and never imports it.
    No fork or patch of Boltz is required: the Checkpoint 3 capture in
    src/stereobench/capture.py wraps the module at runtime.


5. HOW TO RUN
-------------

Install and run the test suite (no GPU, no network, ~3 seconds):

    uv venv --python 3.12 .venv
    uv pip install --python .venv/bin/python -e '.[dev]'
    .venv/bin/python -m pytest -q

Expected: 230 passed.

Reproduce the reported analysis from the committed result CSVs (no GPU,
no network, ~1 minute). Each analysis needs the run manifest alongside the
predictions: the manifest holds the pair/arm/replicate metadata, the results
CSV holds only run_name and the prediction. Those manifests are shipped under
runs/, so you can run the two analyze commands directly and skip the build_*
commands above them. The build_* commands are kept because generation is
deterministic — they rebuild byte-identical run_name sets, which we verified —
so they also serve as a check that the manifests match the results.

    # 1. The crossover (the headline result)
    .venv/bin/python scripts/build_run.py \
        --mode native --max-pairs 5 --replicates 6 --out runs/crossover
    .venv/bin/python scripts/analyze.py \
        --manifest runs/crossover/manifest.csv \
        --predictions results/crossover.csv

    # 2. The noise floor
    .venv/bin/python scripts/build_noise_floor.py --out runs/noise_floor
    .venv/bin/python scripts/read_noise_floor.py \
        --manifest runs/noise_floor/manifest.csv \
        --predictions results/noise_floor.csv

Step 1 reproduces the convergence table (mean modal share 78% against a null of
61%, one pair at 100%) and the per-pair gating table (0 of 5 resolved above
their own noise). Step 2 reproduces sigma per arm (native 0.247, substituted
0.271, difference -0.024).

build_run.py will warn that no cached MSA was found and that run.sh would fall
back to --use_msa_server. That warning is about executing a new GPU run, which
these commands do not do; it does not affect the manifest or the analysis.

Check that the analysis can distinguish the competing hypotheses, on
fabricated data where the answer is known (no GPU):

    .venv/bin/python scripts/analyze.py --synthetic conformer
    .venv/bin/python scripts/analyze.py --synthetic smiles
    .venv/bin/python scripts/analyze.py --synthetic flat

Regenerating the GPU runs themselves requires Boltz-2, a GPU and a Modal
account. NEXT.md gives the full run order, including the two steps whose
omission fails silently: alignments must be fetched before any run is built,
and preflight.py must be re-run after Boltz has downloaded its molecule
dictionary.


6. NOTES ON SCOPE AND HONESTY
-----------------------------

Limits we want to state plainly rather than bury:

  - 5 pairs in the crossover, one assay each, all enantiomers, all with a
    single stereocentre. The convergence effect is strong and consistent across
    them, but five scaffolds is five scaffolds.
  - The graph channel was not measured and cannot be on this pair set: for
    single-stereocentre enantiomers, reflecting the conformer and flipping the
    graph are the same manipulation, so those inputs are byte-identical.
    Separating them needs diastereomers, which StereoAtlas structurally cannot
    supply (180 of 180 sampled multi-stereocentre candidates classify as
    enantiomers). That is new curation work, not a filter change.
  - The crossover perturbs two things at once: changing the reference conformer
    also changes the diffusion conditioning, so the pose moves too.
  - pilot.csv pairs are same-assay but not same-lab-protocol verified.

Code licence: MIT. Any vendored dataset keeps its own licence; see
data/external/SOURCES.md.
