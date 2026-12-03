# Figures and manuscript copies

The repository includes plotting sources, generated figures, and two separate manuscript versions.

| Version | Editable source | Compiled PDF | Figure generator |
| --- | --- | --- | --- |
| Full paper | [paper/main.tex](paper/main.tex) | [paper/main.pdf](paper/main.pdf) | [scripts/make_neurips_figures.py](scripts/make_neurips_figures.py) |
| Course submission | [paper_course_submission/main.tex](paper_course_submission/main.tex) | [paper_course_submission/main.pdf](paper_course_submission/main.pdf) | [paper_course_submission/make_figures.py](paper_course_submission/make_figures.py) |

The course version has five pages of main content, references and contributions on page 6, and appendices on pages 7–9. Edit that copy to keep the longer paper intact. Each manuscript directory contains its own bibliography, NeurIPS style file, figures, and build audit.

## Build

From the repository root, install the plotting dependencies in your Python environment:

```bash
python -m pip install -e '.[figures]'
```

The Helvetica registration uses `/System/Library/Fonts/Helvetica.ttc` on macOS. Font files are not distributed. The checked-in PDFs and PNGs can be viewed without installing Python or Helvetica. Exact Helvetica reproduction requires the expected local font; the strict typography script also requires this macOS path.

Generate either figure set from the repository root:

```bash
python scripts/make_neurips_figures.py
python paper_course_submission/make_figures.py
```

With LaTeX and BibTeX installed, build the course paper:

```bash
cd paper_course_submission
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Use `cd paper` instead for the full version. This sharing branch includes plotting code and rendered outputs, but intentionally excludes the three local commits containing the full dataset archive. Regeneration requires the existing project data, including `results/breadth20.csv`, `results/breadth20_targets.csv`, the noise-floor and reflection-crossover run manifests under `runs/`, and the source structural-case render under `results/structural_case/`. Obtain those from the shared project workspace before rerunning. Viewing and editing the manuscript with its checked-in figures does not require those raw inputs.

## Earlier figure series

- `figures/helvetica_publication/` contains the five-figure Helvetica report series as SVG, PDF, and PNG, with a typography audit.
- `scripts/apply_helvetica_typography.py` generates that series using `scripts/restyle_figures.py` and the preserved `figures/restyled_v2/` fidelity baseline.
- `figures/restyled/` and `figures/restyled_v2/` preserve earlier exports and fidelity reports.

LaTeX intermediates, local font caches, and duplicate ZIP/download copies are excluded from Git. Individual figure exports remain versioned.
