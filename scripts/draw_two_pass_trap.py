"""Create Figure 1 as editable Excalidraw elements and vector/raster exports."""
from pathlib import Path
import json
import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/two-pass-trap-mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Ellipse, FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parents[1] / "results/figures/two_pass_trap"
OUT.mkdir(parents=True, exist_ok=True)
W, H = 2000, 900
INK, MUTED = "#13366F", "#49617F"
GREEN, RED, PURPLE = "#087E70", "#C43B45", "#7054AA"
BLUE = "#2166A5"
elements = []
plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42})
fig = plt.figure(figsize=(W / 100, H / 100), dpi=100, facecolor="white")
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
ax.axis("off")


def element(kind, x, y, w, h, color=INK, fill="transparent", sw=2, **extra):
    i = len(elements) + 1
    e = dict(id=f"trap-{i:03}", type=kind, x=x, y=y, width=w, height=h,
             angle=0, strokeColor=color, backgroundColor=fill, fillStyle="solid",
             strokeWidth=sw, strokeStyle="solid", roughness=0, opacity=100,
             groupIds=[], frameId=None, roundness=None, seed=i * 193,
             version=1, versionNonce=i * 307, isDeleted=False, boundElements=None,
             updated=1, link=None, locked=False)
    e.update(extra)
    elements.append(e)
    return e


def box(x, y, w, h, color=INK, fill="white", sw=2.5, rounded=True):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=18", facecolor=fill, edgecolor=color, linewidth=sw * .72) if rounded else Rectangle((x, y), w, h, facecolor=fill, edgecolor=color, linewidth=sw * .72)
    ax.add_patch(patch)
    element("rectangle", x, y, w, h, color, fill, sw, roundness={"type": 3} if rounded else None)


def text(x, y, content, size=24, color=INK, bold=False, align="left"):
    artist = ax.text(x, y, content, fontsize=size * .72, color=color,
                     weight="bold" if bold else "normal", ha=align, va="top",
                     linespacing=1.3)
    fig.canvas.draw()
    bounds = artist.get_window_extent(fig.canvas.get_renderer())
    width = max(bounds.width, 1)
    x0 = x - (width / 2 if align == "center" else width if align == "right" else 0)
    element("text", x0, y, width, size * 1.3 * len(content.splitlines()), color,
            fontSize=size, fontFamily=2, text=content, originalText=content,
            textAlign=align, verticalAlign="top", containerId=None,
            autoResize=True, lineHeight=1.3)


def line(points, color=INK, width=2, arrow=False, dashed=False):
    xs, ys = zip(*points)
    if len(points) > 2 or not arrow:
        p = points[:-1] if arrow else points
        ax.plot(*zip(*p), color=color, linewidth=width * .72,
                linestyle=(0, (6, 5)) if dashed else "-", solid_capstyle="round")
    if arrow:
        ax.add_patch(FancyArrowPatch(points[-2], points[-1], arrowstyle="-|>",
                     mutation_scale=18, color=color, linewidth=width * .72,
                     linestyle=(0, (6, 5)) if dashed else "-", shrinkA=0, shrinkB=0))
    element("arrow" if arrow else "line", xs[0], ys[0], max(xs)-min(xs), max(ys)-min(ys),
            color, sw=width, points=[[x-xs[0], y-ys[0]] for x, y in points],
            startBinding=None, endBinding=None, startArrowhead=None,
            endArrowhead="triangle" if arrow else None,
            strokeStyle="dashed" if dashed else "solid", elbowed=False)


def badge(x, y, n, color):
    ax.add_patch(Ellipse((x, y), 38, 38, facecolor=color, edgecolor="white", linewidth=1.8))
    element("ellipse", x-19, y-19, 38, 38, "white", color, 2)
    text(x, y-13, str(n), 24, "white", True, "center")



def tensor(x, y, size=64):
    # Schematic representation icon, not experimental data.
    colors = ["#9B4549", "#B35A5A", "#C77170", "#DF9490", "#E8ABA1"]
    cell = size / 6
    for r in range(6):
        for c in range(6):
            box(x+c*cell, y+r*cell, cell, cell, "#815053",
                colors[(r*7+c*3+r*c) % len(colors)], .3, False)
    box(x, y, size, size, INK, "none", 1, False)
    for c in range(6):
        box(x+c*cell, y-13, cell, 9, INK,
            ["#7CE188", "#42B65A", "#9AEC89"][c%3], .4, False)


def molecule(x, y, color=INK, mirror=False):
    points = [(-26, -24), (0, -32), (25, -10), (19, 24), (-13, 31), (-33, 3)]
    if mirror:
        points = [(-a, b) for a, b in points]
    pts = [(x+a, y+b) for a,b in points]
    for a,b in [(0,1),(1,2),(2,3),(3,4),(4,5),(5,0),(1,4)]:
        line([pts[a],pts[b]],color,1.5)
    for px,py in pts:
        ax.add_patch(Ellipse((px,py),9,9,facecolor=color,edgecolor=color))
        element("ellipse",px-4.5,py-4.5,9,9,color,color,1)


text(55, 36, "Figure 1  |  Two-pass inference and probe design", 36, INK, True)
text(55, 89, "Boltz-2 execution path and mechanistic probes", 27, MUTED)

# The upstream reference-conformer route remains distinct from scored x_pred.
line([(300,390),(300,282),(1025,282),(1025,320)],PURPLE,2.5,True)
text(585,240,"Reference-conformer route (ref_pos)",27,PURPLE,align="center")
line([(650,282),(650,320)],PURPLE,2,True)

# Probe 1 audits the feature path from input to model consumers.
line([(175,426),(175,240)],RED,1.5,dashed=True)
text(55,164,"Feature-path audit",29,RED,True)
text(55,207,"Trace ref_chirality consumers",25,RED)

# Native modules: repeated trunk + diffusion, followed by a two-member affinity head.
for x,w,title in [(460,400,"Pass 1 · Structure"),(935,420,"Pass 2 · Affinity")]:
    box(x,320,w,245,INK,"#F4F9FF",2.5)
    text(x+w/2,337,title,30,INK,True,"center")
box(210,390,180,110,INK,"#C4E2FA")
text(300,428,"Featurizer",29,INK,True,"center")
text(85,421,"SMILES",28,INK,True,"center")
line([(145,445),(210,445)],INK,2.5,True)
# Repaint the probe badge over the connector.
badge(175,445,1,RED)
line([(390,445),(490,445)],INK,2.5,True)
for trunk_x,tensor_x,diff_x in [(490,632,714),(960,1110,1195)]:
    box(trunk_x,390,125,110,INK,"#C4E2FA")
    text(trunk_x+62.5,429,"Trunk",28,INK,True,"center")
    line([(trunk_x+125,445),(tensor_x,445)],INK,2,True)
    tensor(tensor_x,414,64)
    line([(tensor_x+64,445),(diff_x,445)],INK,2,True)
    box(diff_x,390,130,110,INK,"#C4E2FA")
    text(diff_x+65,414,"Denoising\ndiffusion",27,INK,True,"center")
# Rank-0 geometry is passed via pre_affinity_<id>.npz, rather than reusing CIF as score input.
line([(844,445),(960,445)],INK,2.5,True)
text(901,396,"rank-0",25,MUTED,align="center")
text(660,586,"Steering ON",29,GREEN,True,"center")
text(660,625,"--use_potentials",24,MUTED,align="center")
text(1145,586,"Steering OFF",29,RED,True,"center")
text(1145,625,"Hard-disabled; re-diffuses",24,RED,align="center")

# Head input: a selected pose from the second diffusion pass, not a written structure.
line([(1325,445),(1385,445)],INK,2.5,True)
line([(1470,445),(1550,445)],INK,2.5,True)
molecule(1432,445,INK,True)
text(1432,350,"x_pred",29,INK,True,"center")
text(1432,505,"Best ipTM sample\n(unwritten)",24,MUTED,align="center")
box(1550,320,300,245,INK,"#F4F9FF",2.5)
text(1700,337,"AffinityModule",30,INK,True,"center")
line([(1550,445),(1590,445)],INK,2,True)
box(1590,390,220,110,INK,"#C4E2FA")
text(1700,412,"Affinity\nhead",28,INK,True,"center")
text(1700,523,"×2 ensemble",25,INK,align="center")
line([(1850,445),(1902,445)],INK,2.5,True)
text(1940,405,"Affinity\nJSON",26,INK,True,"center")
text(1700,586,"Calibrated affinity",27,INK,align="center")

# Probe 3 is an upstream crossover with its matched-pair readout at the head boundary.
badge(1270,177,3,PURPLE)
text(1302,161,"ref_pos reflection crossover",29,PURPLE,True)
text(1248,207,"SMILES × reference conformer",27,INK,True)
text(1248,247,"Native / reflected; paired seeds",25,MUTED)
line([(1700,286),(1700,320)],PURPLE,1.8,dashed=True)

# Written structure output branches from Pass 1.
line([(885,445),(885,675),(770,675)],INK,2.5,True)
molecule(710,714,GREEN)
text(770,696,"Saved .cif",29,INK,True)
text(770,737,"Structure output",28,GREEN,True)
text(595,788,"Pass 1 coordinates",25,MUTED)

# Probe 2 captures the head's actual input coordinates.
badge(1380,445,2,RED)
line([(1380,464),(1380,678),(1020,678)],RED,1.5,dashed=True)
text(1020,704,"Scored-pose capture",30,RED,True)
text(1020,748,"Assign realized stereochemistry",26,INK)
text(1020,788,"Compare paired-seed stereoisomers",24,MUTED)

# Probe 4 is the literal AffinityModule.forward boundary intervention.
badge(1516,445,4,RED)
line([(1516,464),(1516,678),(1560,678)],RED,1.5,dashed=True)
text(1560,702,"x_pred hooks",29,RED,True)
text(1560,745,"Mirror ligand / +20 Å",28,INK,True)
text(1560,787,"Fixed protein + representations",24,MUTED)

text(55,700,"Two-stage inference",28,INK,True)
text(55,745,"Separate model checkpoints\nand diffusion passes",26,MUTED)
line([(55,843),(1945,843)],"#C6D4E4",1)
text(55,861,"Solid arrows: execution / feature flow · Dashed leaders: probe locations",24,MUTED)
text(1945,861,"Boltz-2 · b1ebfc4",24,MUTED,align="right")

scene = dict(type="excalidraw", version=2, source="https://excalidraw.com", elements=elements,
             appState={"viewBackgroundColor": "#ffffff", "gridSize": None}, files={})
(OUT / "figure1_two_pass_trap.excalidraw").write_text(json.dumps(scene, indent=2) + "\n")
for ext in ("svg", "pdf", "png"):
    fig.savefig(OUT / f"figure1_two_pass_trap.{ext}", dpi=200, facecolor="white")
print(f"Saved {len(elements)} editable elements and SVG/PDF/PNG exports to {OUT}")
