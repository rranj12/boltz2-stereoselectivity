"""Restyle existing figure artists; reject changes to scientific content.

Run with the Python environment used for scripts/make_figures.py. Originals and
their data are read-only inputs. Outputs go to figures/restyled_v2/.
"""
from pathlib import Path
import ast
import hashlib
import importlib.util
import io
import json
import os
import zipfile
from collections import Counter

os.environ.setdefault("MPLCONFIGDIR", "/tmp/figure-restyle-mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import Collection, LineCollection, PathCollection
from matplotlib.patches import Patch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba, to_hex
from matplotlib.text import Text, Annotation
from matplotlib.ticker import FixedLocator, FixedFormatter
import numpy as np
from PIL import Image, ImageDraw
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/restyled_v2"
OUT.mkdir(parents=True, exist_ok=True)
AUDIT = OUT / "fidelity"
AUDIT.mkdir(exist_ok=True)
WORKFLOW = "figure1_two_pass_trap"
records = []
PALETTE = {
    "#0072b2": "#183D5A",  # navy: original blue category
    "#d55e00": "#537F9F",  # muted blue: original orange category
    "#009e73": "#5A9EAA",  # teal: original green category
    "#e69f00": "#C5DDE9",  # pale blue: original amber category
    "#cc79a7": "#8C9DB3", "#6b7280": "#7E8993",
    "#d1d5db": "#E4EAF0", "#111827": "#171717",
    "#13366f": "#36566D", "#49617f": "#6B7782",
    "#087e70": "#5A9EAA", "#c43b45": "#537F9F", "#7054aa": "#8C9DB3",
    "#c4e2fa": "#E3EDF3", "#f4f9ff": "#F8FAFC",
    "#9b4549": "#54778F", "#b35a5a": "#7193A9", "#c77170": "#91ADBF",
    "#df9490": "#B9CDDA", "#e8aba1": "#D9E4EC", "#815053": "#7D98AA",
    "#7ce188": "#B2D4D6", "#42b65a": "#7EB4B7", "#9aec89": "#CEE4E4",
    "#f0fdf4": "#F4F8FA", "#eff6ff": "#F4F8FA",
}


def mapped_color(value, text=False):
    rgba = to_rgba(value)
    if text:
        return (1., 1., 1., rgba[3]) if rgba[:3] == (1.,1.,1.) else (*to_rgba("#171717")[:3],rgba[3])
    return (*to_rgba(PALETTE.get(to_hex(rgba).lower(),to_hex(rgba)))[:3],rgba[3])


def normalize_colors(value):
    """Compare colors against the explicit, globally consistent palette remap."""
    if isinstance(value,list):
        return [normalize_colors(v) for v in value]
    if not isinstance(value,dict):
        return value
    result = {}
    for k,v in value.items():
        if k in {"color","facecolor","edgecolor","markerfacecolor","markeredgecolor"}:
            result[k] = list(mapped_color(v, text="text" in value))
        elif k in {"facecolors","edgecolors"}:
            result[k] = [list(mapped_color(c)) for c in v]
        else:
            result[k] = normalize_colors(v)
    return result


def apply_palette(fig):
    for artist in fig.findobj():
        if isinstance(artist,Text):
            artist.set_color(mapped_color(artist.get_color(),text=True))
            if isinstance(artist,Annotation):
                for patch in (artist.arrow_patch,artist.get_bbox_patch()):
                    if patch is not None:
                        patch.set_facecolor(mapped_color(patch.get_facecolor()))
                        patch.set_edgecolor(mapped_color(patch.get_edgecolor()))
        elif isinstance(artist,Line2D):
            color,face,edge = artist.get_color(),artist.get_markerfacecolor(),artist.get_markeredgecolor()
            artist.set_color(mapped_color(color))
            artist.set_markerfacecolor(mapped_color(face))
            artist.set_markeredgecolor(mapped_color(edge))
        elif isinstance(artist,Collection):
            artist.set_facecolors([mapped_color(c) for c in artist.get_facecolors()])
            artist.set_edgecolors([mapped_color(c) for c in artist.get_edgecolors()])
        elif isinstance(artist,Patch):
            artist.set_facecolor(mapped_color(artist.get_facecolor()))
            artist.set_edgecolor(mapped_color(artist.get_edgecolor()))


def formal_titles(fig, stem):
    replacements = {
        "fig1_stereo_funnel_and_collapse": ["A. Chirality Preservation by Inference Stage", "B. Paired-Seed Stereochemical Outcomes"],
        "fig2_chembl_vs_boltz": ["Predicted vs. Experimental Stereoselectivity (20 Targets)"],
        "fig3_xpred_coordinate_probes": ["A. Effect Magnitude by Measurement Type", "B. Coordinate-Perturbation Response by Target"],
        "fig4_noise_floor_and_crossover": ["A. Replicate Variability by Ligand and Input Arm", "B. Perturbed vs. Baseline Affinity Predictions"],
    }
    changes = []
    if stem not in replacements:
        return changes
    old = [ax.get_title() for ax in fig.axes]
    # Preserve statistics from the original headings verbatim as panel notes.
    if stem == "fig2_chembl_vs_boltz":
        fig.axes[0].text(0,-.49,old[0].split("\n",1)[1],transform=fig.axes[0].transAxes,fontsize=8.8,color="#171717")
    elif stem == "fig3_xpred_coordinate_probes":
        fig.axes[1].text(0,-.24,"("+old[1].split("(",1)[1],transform=fig.axes[1].transAxes,fontsize=8.8,color="#171717")
    elif stem == "fig4_noise_floor_and_crossover":
        fig.axes[0].text(0,-.23,old[0].split(": ",1)[1],transform=fig.axes[0].transAxes,fontsize=8.8,color="#171717")
    for ax,title,previous in zip(fig.axes,replacements[stem],old):
        ax.set_title(title)
        changes.append({"original":previous,"revised":title})
    return changes


def plain(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (list, tuple)):
        return [plain(x) for x in value]
    if isinstance(value, dict):
        return {k: plain(v) for k, v in value.items()}
    return value


def path(p):
    return {"vertices": plain(p.vertices), "codes": plain(p.codes)}


def transform_name(transform, ax):
    if transform is ax.transData:
        return "data"
    if transform is ax.transAxes:
        return "axes"
    return type(transform).__name__


def line_record(line, ax):
    return dict(x=plain(line.get_xdata()), y=plain(line.get_ydata()),
                color=plain(line.get_color()), alpha=line.get_alpha(),
                linestyle=line.get_linestyle(), linewidth=line.get_linewidth(),
                marker=line.get_marker(), markersize=line.get_markersize(),
                markerfacecolor=plain(line.get_markerfacecolor()),
                markeredgecolor=plain(line.get_markeredgecolor()),
                markeredgewidth=line.get_markeredgewidth(),
                drawstyle=line.get_drawstyle(), label=line.get_label(),
                transform=transform_name(line.get_transform(), ax),
                visible=line.get_visible(), zorder=line.get_zorder())


def scientific_snapshot(fig, workflow=False):
    """Exclude only typography, axes styling, and layout in physical units."""
    fig.canvas.draw()
    result = []
    for ax in fig.axes:
        collections = []
        for c in ax.collections:
            item = dict(type=type(c).__name__, offsets=plain(c.get_offsets()),
                        paths=[path(p) for p in c.get_paths()], label=c.get_label(),
                        facecolors=plain(c.get_facecolors()), edgecolors=plain(c.get_edgecolors()),
                        alpha=c.get_alpha(), linewidths=plain(c.get_linewidths()),
                        linestyles=plain(c.get_linestyles()), visible=c.get_visible(),
                        zorder=c.get_zorder(), transform=transform_name(c.get_transform(), ax))
            if isinstance(c, PathCollection):
                item["sizes"] = plain(c.get_sizes())
            if isinstance(c, LineCollection):
                item["segments"] = plain(c.get_segments())
            collections.append(item)
        patches = []
        for p in ax.patches:
            item = dict(type=type(p).__name__, facecolor=plain(p.get_facecolor()),
                        edgecolor=plain(p.get_edgecolor()), alpha=p.get_alpha(),
                        hatch=p.get_hatch(), visible=p.get_visible(), zorder=p.get_zorder())
            if isinstance(p, FancyArrowPatch):
                item.update(endpoints=plain(p._posA_posB),
                            arrowstyle=vars(p.get_arrowstyle()),
                            connectionstyle=vars(p.get_connectionstyle()),
                            linewidth=p.get_linewidth())
            else:
                item.update(path=path(p.get_path()),
                            local_transform=plain(p.get_patch_transform().get_matrix()))
                if not workflow:
                    item["linewidth"] = p.get_linewidth()
            patches.append(item)
        texts = []
        for t in [ax.title, ax.xaxis.label, ax.yaxis.label, *ax.texts]:
            position = plain(t.get_position())
            # Axis-label distance from the panel is a renderer/layout coordinate.
            if t is ax.xaxis.label:
                position = {"along_axis": position[0]}
            elif t is ax.yaxis.label:
                position = {"along_axis": position[1]}
            elif t is ax.title:
                position = "panel title layout"
            item = dict(text=t.get_text(), position=position,
                        transform=transform_name(t.get_transform(), ax),
                        color=plain(t.get_color()), weight=t.get_fontweight(),
                        style=t.get_fontstyle(), rotation=t.get_rotation(),
                        ha="title layout" if t is ax.title else t.get_ha(), va=t.get_va(), visible=t.get_visible())
            if isinstance(t, Annotation):
                item.update(xy=plain(t.xy), xycoords=t.xycoords if isinstance(t.xycoords,str) else transform_name(t.xycoords,ax),
                            textcoords=t.anncoords if isinstance(t.anncoords,str) else transform_name(t.anncoords,ax),
                            arrowprops=plain(t.arrowprops))
            texts.append(item)
        ticks = {}
        for name, axis in (("x", ax.xaxis), ("y", ax.yaxis)):
            for minor in (False, True):
                ticks[f"{name}_{'minor' if minor else 'major'}"] = {
                    "locations": plain(axis.get_minorticklocs() if minor else axis.get_majorticklocs()),
                    "labels": [t.get_text() for t in axis.get_ticklabels(minor=minor)]}
        legend = ax.get_legend()
        legend_record = None
        if legend:
            handles, labels = ax.get_legend_handles_labels()
            legend_record = dict(labels=[t.get_text() for t in legend.get_texts()],
                                 source_labels=labels,
                                 source_handle_types=[type(h).__name__ for h in handles])
        spec = ax.get_subplotspec()
        structure = None if spec is None else dict(geometry=spec.get_geometry(),
                    width_ratios=spec.get_gridspec().get_width_ratios(),
                    height_ratios=spec.get_gridspec().get_height_ratios())
        result.append(dict(xlim=plain(ax.get_xlim()), ylim=plain(ax.get_ylim()),
                           xscale=ax.get_xscale(), yscale=ax.get_yscale(),
                           aspect=ax.get_aspect(), adjustable=ax.get_adjustable(),
                           axis_on=ax.axison, structure=plain(structure), ticks=ticks,
                           lines=[line_record(l,ax) for l in ax.lines],
                           collections=collections, patches=patches, texts=texts,
                           legend=legend_record,
                           containers=[type(c).__name__ for c in ax.containers]))
    return plain(result)


def freeze_ticks(fig):
    fig.canvas.draw()
    for ax in fig.axes:
        if not ax.axison:
            continue
        for axis in (ax.xaxis, ax.yaxis):
            if axis.get_offset_text().get_text():
                raise RuntimeError("Nonempty offset text needs explicit preservation")
            for minor in (False, True):
                locs = axis.get_minorticklocs() if minor else axis.get_majorticklocs()
                labels = [t.get_text() for t in axis.get_ticklabels(minor=minor)]
                setter = axis.set_minor_locator if minor else axis.set_major_locator
                formatter = axis.set_minor_formatter if minor else axis.set_major_formatter
                setter(FixedLocator(locs))
                formatter(FixedFormatter(labels))


def style(fig, workflow, stem):
    apply_palette(fig)
    for t in fig.findobj(Text):
        t.set_fontfamily("Arial")
    fig.set_facecolor("white")
    if workflow:
        # Keep every shape, arrow, callout and text anchor in exactly its source position.
        for ax in fig.axes:
            for p in ax.patches:
                if not isinstance(p, FancyArrowPatch) and p.get_linewidth() > 1:
                    p.set_linewidth(.95)
            for t in ax.texts:
                t.set_fontsize(t.get_fontsize() * .94)
        return
    sizes = {"fig1_stereo_funnel_and_collapse":(12.6,5.0),
             "fig2_chembl_vs_boltz":(8.6,6.1),
             "fig3_xpred_coordinate_probes":(13.8,7.8),
             "fig4_noise_floor_and_crossover":(12.8,5.5)}
    fig.set_size_inches(*sizes[stem])
    for ax in fig.axes:
        ax.set_facecolor("white")
        ax.title.set_fontsize(12)
        ax.title.set_x(0)
        ax.title.set_ha("left")
        for label in (ax.xaxis.label, ax.yaxis.label):
            label.set_fontsize(10.5)
        ax.tick_params(axis="both", which="major", labelsize=9, width=.6, length=3.2, color="#909AA5")
        ax.tick_params(axis="both", which="minor", labelsize=8.5, width=.5, length=2, color="#A6AFB9")
        for spine in ax.spines.values():
            spine.set_color("#A2ACB5")
            spine.set_linewidth(.65)
        for t in ax.texts:
            t.set_fontsize(max(8.8, t.get_fontsize()))
        legend = ax.get_legend()
        if legend:
            for t in legend.get_texts():
                t.set_fontsize(9)
    if stem == "fig2_chembl_vs_boltz":
        handles,labels=fig.axes[0].get_legend_handles_labels()
        legend = fig.axes[0].legend(handles,labels,ncol=2,loc="upper left",
                                   bbox_to_anchor=(0,-.19),fontsize=9,
                                   columnspacing=1.8,handletextpad=.7,frameon=False)
        for t in legend.get_texts():
            t.set_fontfamily("Arial")
            t.set_color("#171717")
        fig.tight_layout(pad=1.4)
    elif stem == "fig3_xpred_coordinate_probes":
        for ax in fig.axes:
            ax.set_title(ax.get_title(),pad=52)
            ax.title.set_x(0)
            ax.title.set_ha("left")
        legend=fig.axes[1].get_legend()
        legend._set_loc(3)  # Matplotlib 3.7: lower left; public setter is newer.
        legend.set_bbox_to_anchor((0,1.01))
        fig.axes[1].yaxis.grid(True,color="#E6EBEF",linewidth=.55,zorder=0)
        fig.axes[1].set_axisbelow(True)
        fig.axes[1].tick_params(axis="y",labelsize=9.2,length=0)
        fig.tight_layout(pad=1.4,w_pad=4.0)
    else:
        fig.tight_layout(pad=1.5,w_pad=3.4)


def process(fig, stem, workflow=False):
    source_dir = ROOT / ("results/figures/two_pass_trap" if workflow else "figures")
    source_png = source_dir / f"{stem}.png"
    buf = io.BytesIO()
    kwargs = {"dpi": 200, "bbox_inches": None} if workflow else {}
    fig.savefig(buf, format="png", **kwargs)
    buf.seek(0)
    a = np.array(Image.open(source_png).convert("RGB"))
    b = np.array(Image.open(buf).convert("RGB"))
    same_shape = a.shape == b.shape
    different_pixels = int(np.any(a != b, axis=2).sum()) if same_shape else None
    max_channel_difference = int(np.abs(a.astype(int)-b.astype(int)).max()) if same_shape else None
    baseline_pdf = io.BytesIO()
    fig.savefig(baseline_pdf, format="pdf", **kwargs)
    baseline_pdf.seek(0)
    supplied_text = PdfReader(source_dir / f"{stem}.pdf").pages[0].extract_text()
    source_text = PdfReader(baseline_pdf).pages[0].extract_text()
    if supplied_text != source_text:
        raise RuntimeError(f"{stem}: source PDF text does not match supplied figure")
    original = scientific_snapshot(fig, workflow)
    title_changes = formal_titles(fig,stem)
    before = scientific_snapshot(fig, workflow)
    retained_statistics = []
    for old_axis,new_axis in zip(original,before):
        assert {k:v for k,v in old_axis.items() if k != "texts"} == {k:v for k,v in new_axis.items() if k != "texts"}
        assert old_axis["texts"][1:] == new_axis["texts"][1:len(old_axis["texts"])]
        retained_statistics.extend(t["text"] for t in new_axis["texts"][len(old_axis["texts"]):])
    freeze_ticks(fig)
    assert scientific_snapshot(fig, workflow) == before, f"{stem}: tick freeze changed content"
    style(fig, workflow, stem)
    after = scientific_snapshot(fig, workflow)
    if normalize_colors(before) != normalize_colors(after):
        (AUDIT / f"{stem}_before.json").write_text(json.dumps(before, indent=2))
        (AUDIT / f"{stem}_after.json").write_text(json.dumps(after, indent=2))
        raise RuntimeError(f"{stem}: scientific fidelity mismatch; see audit snapshots")
    for suffix in ("before", "after"):
        diagnostic = AUDIT / f"{stem}_{suffix}.json"
        if diagnostic.exists():
            diagnostic.unlink()
    (AUDIT / f"{stem}.json").write_text(json.dumps(before, indent=2) + "\n")
    (AUDIT / f"{stem}_styled.json").write_text(json.dumps(after, indent=2) + "\n")
    for ext in ("svg", "pdf", "png"):
        fig.savefig(OUT / f"{stem}.{ext}", format=ext, dpi=400,
                    bbox_inches="tight", pad_inches=.16, facecolor="white")
    # Export calls can trigger layout and tick updates; compare again afterwards.
    assert normalize_colors(scientific_snapshot(fig, workflow)) == normalize_colors(before), f"{stem}: export changed content"
    final_text = PdfReader(OUT / f"{stem}.pdf").pages[0].extract_text()
    normalize = lambda s: "".join(s.split())
    final_text_match = normalize(final_text) == normalize(source_text)
    expected_text = normalize(source_text)
    for change in title_changes:
        old_title = normalize(change["original"])
        assert old_title in expected_text
        expected_text = expected_text.replace(old_title,normalize(change["revised"]),1)
    expected_text += "".join(normalize(t) for t in retained_statistics)
    authorized_text_match = Counter(normalize(final_text)) == Counter(expected_text)
    assert authorized_text_match, f"{stem}: exported text differs beyond approved titles"
    records.append(dict(figure=stem, panels=len(fig.axes),
                        original_png_pixel_identical=different_pixels == 0,
                        different_source_render_pixels=different_pixels,
                        max_source_render_channel_difference=max_channel_difference,
                        original_pdf_text_identical=True,
                        final_pdf_text_identical_ignoring_whitespace=final_text_match,
                        final_pdf_text_matches_authorized_revision=authorized_text_match,
                        scientific_artist_snapshot_matches_authorized_style_and_titles=True,
                        title_changes=title_changes,
                        statistics_moved_from_headers_to_notes=retained_statistics,
                        source_png_sha256=hashlib.sha256(source_png.read_bytes()).hexdigest(),
                        artist_snapshot_sha256=hashlib.sha256(json.dumps(before,sort_keys=True).encode()).hexdigest(),
                        scatter_observations=sum(len(c.get_offsets()) for ax in fig.axes for c in ax.collections if isinstance(c,PathCollection)),
                        line_artists=sum(len(ax.lines) for ax in fig.axes),
                        patch_artists=sum(len(ax.patches) for ax in fig.axes)))
    print(stem, "PASS: data intact; approved palette/titles only; source differing pixels:", different_pixels, flush=True)
    plt.close(fig)


def main():
    inputs = [ROOT / "scripts/make_figures.py", ROOT / "scripts/draw_two_pass_trap.py",
              *[ROOT / "results" / f for f in ("breadth20.csv", "breadth20_targets.csv", "noise_floor.csv", "reflection_crossover.csv")],
              ROOT / "runs/noise_floor/manifest.csv", ROOT / "runs/reflection_crossover/manifest.csv"]
    inputs += sorted((ROOT / "figures").glob("*.png")) + sorted((ROOT / "figures").glob("*.pdf"))
    inputs += sorted((ROOT / "results/figures/two_pass_trap").glob("figure1_two_pass_trap.*"))
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    spec = importlib.util.spec_from_file_location("source_figures", ROOT / "scripts/make_figures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module._save = process  # Capture fully constructed original artists; no source edits.
    with matplotlib.rc_context():
        module.main()
    p = ROOT / "scripts/draw_two_pass_trap.py"
    tree = ast.parse(p.read_text())
    # Execute only original drawing statements, excluding its file-writing suffix.
    cut = next(n.lineno for n in tree.body if isinstance(n,ast.Assign)
               and any(isinstance(t,ast.Name) and t.id == "scene" for t in n.targets))
    with matplotlib.rc_context():
        matplotlib.rcdefaults()
        ns = {"__file__": str(p)}
        exec(compile("\n".join(p.read_text().splitlines()[:cut-1]),str(p),"exec"),ns)
        process(ns["fig"], WORKFLOW, True)
    assert hashes == {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    (OUT / "fidelity_report.json").write_text(json.dumps({"source_sha256":hashes,"authorized_palette":PALETTE,"figures":records},indent=2)+"\n")
    (OUT / "CHANGELOG_AND_FIDELITY.md").write_text("""# Revised figure design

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
""")
    montage = Image.new("RGB", (1800,1800), "#F1F3F5")
    for i, r in enumerate(records):
        im = Image.open(OUT / (r["figure"]+".png")).convert("RGB")
        im.thumbnail((880,550))
        x, y = (i%2)*900, (i//2)*600
        montage.paste(im,(x+(900-im.width)//2,y+28))
        ImageDraw.Draw(montage).text((x+15,y+6),r["figure"],fill="#25364A")
    montage.save(OUT / "preview_all_five.png")
    with zipfile.ZipFile(OUT / "all_five_restyled.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUT.rglob("*")):
            if p.is_file() and p.suffix != ".zip":
                z.write(p,p.relative_to(OUT))


if __name__ == "__main__":
    plt.rcParams.update({"svg.fonttype":"none", "pdf.fonttype":42})
    main()
