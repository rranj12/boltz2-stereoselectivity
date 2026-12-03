"""Apply final-size Helvetica typography to the five approved report figures."""
from pathlib import Path
import ast
from collections import Counter
import hashlib
import importlib.util
import io
import json
import os
import re
import zipfile

os.environ.setdefault("MPLCONFIGDIR", "/tmp/figure-restyle-mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.text import Text
from fontTools.ttLib import TTCollection
from PIL import Image, ImageDraw
from pypdf import PdfReader, PdfWriter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/helvetica_publication"
OUT.mkdir(parents=True, exist_ok=True)
spec = importlib.util.spec_from_file_location("restyle", ROOT / "scripts/restyle_figures.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
WIDTH_MM = 180
HEIGHT_MM = {"fig1_stereo_funnel_and_collapse": 82,
             "fig2_chembl_vs_boltz": 108,
             "fig3_xpred_coordinate_probes": 122,
             "fig4_noise_floor_and_crossover": 88,
             base.WORKFLOW: 81}
report = []


def prepare_fonts():
    destination = Path("/tmp/report-helvetica-fonts")
    destination.mkdir(exist_ok=True)
    collection = TTCollection("/System/Library/Fonts/Helvetica.ttc")
    paths = {}
    for face in collection.fonts:
        subfamily = face["name"].getDebugName(2)
        if subfamily in ("Regular", "Bold"):
            path = destination / f"Helvetica-{subfamily}.ttf"
            face.save(path)
            fm.fontManager.addfont(str(path))
            paths[subfamily] = str(path)
    assert set(paths) == {"Regular", "Bold"}
    return paths


FONTS = prepare_fonts()


def set_font(text, final_pt, scale, bold=False):
    text.set_fontproperties(fm.FontProperties(fname=FONTS["Bold" if bold else "Regular"],
        family="Helvetica", weight="bold" if bold else "normal", style="normal",
        size=final_pt / scale))
    text.set_linespacing(1.2)


def data_content(snapshot):
    # Typography and panel heading layout are authorized changes; data are not.
    result = json.loads(json.dumps(snapshot))
    for ax in result:
        ax.pop("texts")
    return result


def text_content(t):
    return {k:v for k,v in t.items() if k not in {"weight", "style", "position", "ha", "va"}}


def process(fig, stem, workflow=False):
    base.formal_titles(fig, stem)
    base.freeze_ticks(fig)
    base.style(fig, workflow, stem)
    before = base.scientific_snapshot(fig, workflow)
    approved = json.loads((ROOT / "figures/restyled_v2/fidelity" / f"{stem}_styled.json").read_text())
    assert base.normalize_colors(before) == base.normalize_colors(approved), "Approved figure baseline changed"
    scale = WIDTH_MM / 25.4 / fig.get_figwidth()
    fig.set_figheight(HEIGHT_MM[stem] / 25.4 / scale)
    plt.rcParams.update({"font.family":"Helvetica", "font.sans-serif":["Helvetica"],
        "font.weight":"normal", "mathtext.fontset":"custom", "mathtext.rm":"Helvetica",
        "mathtext.it":"Helvetica", "mathtext.bf":"Helvetica:bold", "mathtext.sf":"Helvetica",
        "mathtext.fallback":None, "svg.fonttype":"none", "pdf.fonttype":42})
    headings = []
    letters = []
    for text in fig.findobj(Text):
        set_font(text, 5.5, scale)
    for ax in fig.axes:
        if workflow:
            for t in ax.texts:
                if t.get_text().startswith("Figure 1"):
                    set_font(t,7,scale,bold=True)
                elif t.get_text().startswith("Boltz-2 execution"):
                    set_font(t,6,scale)
                elif t.get_position()[1] >= 840:
                    set_font(t,5,scale)
            continue
        old_title = ax.title.get_text()
        match = re.match(r"([A-Z])\.\s+(.*)",old_title)
        if match:
            letter, heading = match.group(1).lower(), match.group(2)
            # Sentence capitalization changes only; preserve names and notation.
            sentence = {
                "Chirality Preservation by Inference Stage":"Chirality preservation by inference stage",
                "Paired-Seed Stereochemical Outcomes":"Paired-seed stereochemical outcomes",
                "Effect Magnitude by Measurement Type":"Effect magnitude by measurement type",
                "Coordinate-Perturbation Response by Target":"Coordinate-perturbation response by target",
                "Replicate Variability by Ligand and Input Arm":"Replicate variability by ligand and input arm",
                "Perturbed vs. Baseline Affinity Predictions":"Perturbed vs. baseline affinity predictions",
            }[heading]
            ax.title.set_text(sentence)
            set_font(ax.title,6.5,scale)
            letter_text = ax.text(0,1.0,letter,transform=ax.transAxes,ha="left",va="baseline",color="#171717")
            set_font(letter_text,8,scale,bold=True)
            letter_text.set_in_layout(False)
            letters.append((ax,letter_text))
        else:
            ax.title.set_text(old_title.replace("Experimental Stereoselectivity (20 Targets)","experimental stereoselectivity (20 targets)"))
            set_font(ax.title,7,scale,bold=True)
        headings.append({"original":old_title,"heading":ax.title.get_text(),
                         "panel":match.group(1).lower() if match else None})
        ax.title.set_ha("left")
        ax.title.set_x(.055 if match else 0)
        set_font(ax.xaxis.label,6.5,scale)
        set_font(ax.yaxis.label,6.5,scale)
        for axis in (ax.xaxis,ax.yaxis):
            for minor in (False,True):
                for t in axis.get_ticklabels(minor=minor):
                    set_font(t,6,scale)
        legend=ax.get_legend()
        if legend:
            for t in legend.get_texts():
                set_font(t,5.5,scale)
    if not workflow:
        # Existing notes and annotation anchors remain unchanged. Allocate margin for them.
        fig.tight_layout(pad=1.6,w_pad=3.8,h_pad=1.4)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for ax,letter in letters:
        title_box=ax.title.get_window_extent(renderer)
        title_xy=ax.transAxes.inverted().transform((title_box.x0,title_box.y0))
        letter.set_position((0,title_xy[1]))
    fig.canvas.draw()
    after=base.scientific_snapshot(fig,workflow)
    assert data_content(before)==data_content(after), f"{stem}: data/geometry changed"
    for old_axis,new_axis in zip(before,after):
        # Only the heading and appended lowercase panel letter may alter text content.
        old_text=old_axis["texts"][1:]
        new_text=new_axis["texts"][1:1+len(old_text)]
        assert [text_content(t) for t in old_text]==[text_content(t) for t in new_text]
        # Original annotation positions remain unchanged.
        assert [t["position"] for t in old_text[2:]]==[t["position"] for t in new_text[2:]]
    all_text=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text()]
    for t in all_text:
        point_size=t.get_fontsize()*scale
        assert 5-1e-8 <= point_size <= 8+1e-8
        assert t.get_fontproperties().get_name()=="Helvetica"
    # Validate full text bounds against the fixed-size page, without tight cropping.
    check_text=[]
    for ax in fig.axes:
        check_text += [ax.title,ax.xaxis.label,ax.yaxis.label,*ax.texts]
        if ax.axison:
            for axis in (ax.xaxis, ax.yaxis):
                low, high = sorted(axis.get_view_interval())
                for minor in (False, True):
                    check_text += [t for loc, t in zip(axis.get_ticklocs(minor=minor),
                                   axis.get_ticklabels(minor=minor)) if low <= loc <= high]
        if ax.get_legend(): check_text += ax.get_legend().get_texts()
    clipped=[]
    for t in check_text:
        if not t.get_visible() or not t.get_text(): continue
        box=t.get_window_extent(fig.canvas.get_renderer())
        if box.x0<0 or box.y0<0 or box.x1>fig.bbox.width or box.y1>fig.bbox.height:
            clipped.append(t.get_text())
    if clipped:
        raise RuntimeError(f"{stem}: text outside page: {clipped}")
    png=OUT/f"{stem}.png"
    with matplotlib.rc_context({"savefig.bbox":None}):
        fig.savefig(png,dpi=600*scale,bbox_inches=None,facecolor="white")
        # Raster pixel count reflects final physical size; write the final 600-dpi tag.
        im=Image.open(png)
        im.save(png,dpi=(600,600))
        buf=io.BytesIO()
        fig.savefig(buf,format="pdf",bbox_inches=None)
        buf.seek(0)
        page=PdfReader(buf).pages[0]
        page.scale_by(scale)
        writer=PdfWriter()
        writer.add_page(page)
        with (OUT/f"{stem}.pdf").open("wb") as f: writer.write(f)
        svg=io.StringIO()
        fig.savefig(svg,format="svg",bbox_inches=None)
        content=svg.getvalue()
        content=re.sub(r'(<svg[^>]*?)width="[^"]+" height="[^"]+"',
                       lambda m:m.group(1)+f'width="{WIDTH_MM}mm" height="{HEIGHT_MM[stem]}mm"',content,count=1)
        (OUT/f"{stem}.svg").write_text(content)
    # Compare all exported text with the approved text plus the explicitly listed heading changes.
    old_pdf=PdfReader(ROOT/"figures/restyled_v2"/f"{stem}.pdf").pages[0].extract_text()
    normalize=lambda s:"".join(s.split())
    expected=normalize(old_pdf)
    for h in headings:
        original=normalize(h["original"])
        assert original in expected
        expected=expected.replace(original,normalize(h["heading"])+(h["panel"] or ""),1)
    final_pdf=PdfReader(OUT/f"{stem}.pdf")
    assert Counter(normalize(final_pdf.pages[0].extract_text()))==Counter(expected), f"{stem}: exported text changed"
    page=final_pdf.pages[0]
    assert abs(float(page.mediabox.width)*25.4/72-WIDTH_MM)<1e-5
    embedded_fonts=[]
    for ref in page["/Resources"]["/Font"].values():
        font=ref.get_object()
        embedded_fonts.append(str(font["/BaseFont"]))
    assert all("Helvetica" in name for name in embedded_fonts), embedded_fonts
    info={"figure":stem,"width_mm":WIDTH_MM,"height_mm":HEIGHT_MM[stem],
          "headers":headings,"data_geometry_identical":True,"text_verified":True,
          "fonts":embedded_fonts,"text_sizes_pt":sorted(set(round(t.get_fontsize()*scale,3) for t in all_text)),
          "text_clipping":clipped,"png_dpi":600}
    report.append(info)
    print(stem,"PASS",info["text_sizes_pt"],embedded_fonts,flush=True)
    plt.close(fig)


def main():
    source_files=[ROOT/"scripts/make_figures.py",ROOT/"scripts/draw_two_pass_trap.py",
                  *sorted((ROOT/"figures/restyled_v2").glob("*.pdf"))]
    hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files}
    spec=importlib.util.spec_from_file_location("source",ROOT/"scripts/make_figures.py")
    source=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(source)
    source._save=process
    with matplotlib.rc_context(): source.main()
    p=ROOT/"scripts/draw_two_pass_trap.py"
    tree=ast.parse(p.read_text())
    cut=next(n.lineno for n in tree.body if isinstance(n,ast.Assign)
             and any(isinstance(t,ast.Name) and t.id=="scene" for t in n.targets))
    with matplotlib.rc_context():
        matplotlib.rcdefaults()
        ns={"__file__":str(p)}
        exec(compile("\n".join(p.read_text().splitlines()[:cut-1]),str(p),"exec"),ns)
        process(ns["fig"],base.WORKFLOW,True)
    assert hashes=={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files}
    (OUT/"typography_audit.json").write_text(json.dumps({"source_hashes":hashes,"figures":report},indent=2)+"\n")
    (OUT/"README.md").write_text("""# Helvetica publication typography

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
""")
    canvas=Image.new("RGB",(1800,1900),"white")
    for i,r in enumerate(report):
        im=Image.open(OUT/(r["figure"]+".png")).convert("RGB")
        im.thumbnail((880,595))
        x,y=(i%2)*900,(i//2)*630
        canvas.paste(im,(x+(900-im.width)//2,y))
    canvas.save(OUT/"preview_all_five.png")
    with zipfile.ZipFile(OUT/"all_five_helvetica.zip","w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUT.iterdir()):
            if p.is_file() and p.suffix!=".zip": z.write(p,p.name)


if __name__=="__main__": main()
