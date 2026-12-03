# Course submission copy

`main.pdf` contains five pages of main text, contributions/acknowledgments and references on page 6, and appendices on pages 7–9. `main.tex` is the editable source. The long version in `../paper/` is unchanged.

Changes include removal of the abstract, preservation of the first introduction paragraph, a four-sentence Related Work subsection, shorter methods, a two-paragraph discussion/conclusion, smaller captions with bold figure labels, and removal of the architecture footer. Supporting chirality and control plots and the stratified/probe summary tables are retained in the appendix. All seven tables retain their original cells.

Build from the repository root using an interpreter with Matplotlib, NumPy, pandas, Pillow and fontTools installed.

```bash
python3 paper_course_submission/make_figures.py
cd paper_course_submission
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The current `.venv` lacks Matplotlib, so the verified build used system `python3`. The final LaTeX log has no warnings, overfull/underfull boxes, or unresolved references. Figure generation still emits the previously noted Helvetica font-metadata diagnostics. `build_audit.json` records the page count and fidelity checks.
