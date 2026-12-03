"""Generate publication-crisp NeurIPS 2026 figures with Helvetica typography.

Reads verified experimental outputs in `results/` and writes vector PDF and
600 DPI PNG figures sized cleanly for the NeurIPS 5.5 in (139.7 mm) text block
into `paper/figures/`:

  1. fig1_architecture        Two-pass Boltz-2 inference and four probe sites
  2. fig2_stereo_funnel       Stage-wise chirality survival (single-panel; paired
                              collapse moved to Table 2)
  3. fig3_structural_case     PORCN 3D structural case (cropped header from
                              results/structural_case/structural_case_figure.png)
  4. fig4_chembl_vs_boltz     Experimental vs. predicted stereoselectivity (20 targets)
  5. fig5_coordinate_probes   Magnitude ladder and per-target signed x_pred probes
  6. fig6_noise_and_crossover Seed noise floor and 2x2 reflection crossover

Usage:
    .venv/bin/python scripts/make_neurips_figures.py
"""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/neurips-figures-mpl")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
RUNS = ROOT / "runs"
OUT_DIR = ROOT / "paper" / "figures"

# Cohesive publication palette (muted steel / slate / teal, colorblind-safe)
C_NAVY = "#133658"
C_STEEL = "#4A749A"
C_TEAL = "#4A939E"
C_LIGHT_BLUE = "#B8D4E3"
C_SLATE = "#64748B"
C_CORAL = "#C85A4A"
C_AMBER = "#C98A2E"
C_GRID = "#E2E8F0"
C_BAND = "#EEF2F6"
C_TEXT = "#111827"
C_MUTED = "#4B5563"

TARGET_SHORT_NAMES = {
    "CHEMBL3714079": "GPR84",
    "CHEMBL340": "CYP3A4",
    "CHEMBL1250344": "SPTLC2",
    "CHEMBL1255163": "PORCN",
    "CHEMBL1825": "TNF",
    "CHEMBL236": "OPRD1",
    "CHEMBL301": "CDK2",
    "CHEMBL2007625": "IDH1",
    "CHEMBL224": "HTR2A",
    "CHEMBL1744525": "NAMPT",
    "CHEMBL1255137": "Wnt-3a",
    "CHEMBL3371": "HTR6",
    "CHEMBL227": "AGTR1",
    "CHEMBL2083": "FABP4",
    "CHEMBL3988583": "SPR",
    "CHEMBL4805": "P2RX7",
    "CHEMBL249": "NK1R",
    "CHEMBL332": "MMP1",
    "CHEMBL1741186": r"ROR$\gamma$",
    "CHEMBL1075115": "DYRK4",
}


def _register_helvetica() -> None:
    ttc = Path("/System/Library/Fonts/Helvetica.ttc")
    if not ttc.exists():
        return
    try:
        from fontTools.ttLib import TTCollection
    except ImportError:
        return
    dest = Path("/tmp/neurips-helvetica-fonts")
    dest.mkdir(parents=True, exist_ok=True)
    collection = TTCollection(str(ttc))
    for face in collection.fonts:
        subfamily = face["name"].getDebugName(2)
        if subfamily in ("Regular", "Bold", "Oblique", "Bold Oblique"):
            out = dest / f"Helvetica-{subfamily.replace(' ', '')}.ttf"
            if not out.exists():
                face.save(str(out))
            fm.fontManager.addfont(str(out))


def _set_style() -> None:
    _register_helvetica()
    plt.rcParams.update(
        {
            "font.family": "Helvetica",
            "font.sans-serif": ["Helvetica"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Helvetica",
            "mathtext.it": "Helvetica",
            "mathtext.bf": "Helvetica:bold",
            "mathtext.sf": "Helvetica",
            "mathtext.fallback": None,
            "font.size": 8.5,
            "axes.titlesize": 9.0,
            "axes.titleweight": "normal",
            "axes.labelsize": 8.5,
            "axes.edgecolor": "#94A3B8",
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
            "xtick.color": C_TEXT,
            "ytick.color": C_TEXT,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "legend.fontsize": 7.6,
            "legend.frameon": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 600,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _save(fig: plt.Figure, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", dpi=600, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    print(f"wrote {OUT_DIR / (stem + '.pdf')} (+ .png)")


def _panel_header(ax: plt.Axes, letter: str, title: str, pad: float = 8.0) -> None:
    ax.set_title(f"   {title}", loc="left", pad=pad, fontsize=9.0, color=C_TEXT, fontweight="normal")
    ax.text(
        0.0,
        1.0,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=10.5,
        fontweight="bold",
        color=C_TEXT,
        xycoords="axes fraction",
        clip_on=False,
    ) if False else None
    # Place bold lowercase panel letter aligned cleanly with title baseline
    ax.annotate(
        letter,
        xy=(0.0, 1.0),
        xycoords="axes fraction",
        xytext=(0, pad),
        textcoords="offset points",
        ha="left",
        va="baseline",
        fontsize=10.2,
        fontweight="bold",
        color=C_TEXT,
    )


# ---------------------------------------------------------------------------
# Figure 1: Two-Pass Inference Architecture and Four Mechanistic Probes
# ---------------------------------------------------------------------------
def make_fig1_architecture() -> None:
    W, H = 2000, 790
    fig = plt.figure(figsize=(7.2, 7.2 * H / W), dpi=150, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.axis("off")

    BOX_FILL = "#E8F0F6"
    STAGE_FILL = "#F8FAFC"
    INK = C_NAVY
    LINE = "#3B5B7C"

    def rbox(x, y, w, h, edge=LINE, fill=BOX_FILL, lw=1.4, rad=16):
        ax.add_patch(
            FancyBboxPatch(
                (x, y),
                w,
                h,
                boxstyle=f"round,pad=0,rounding_size={rad}",
                facecolor=fill,
                edgecolor=edge,
                linewidth=lw,
            )
        )

    def label(x, y, s, size=7.8, color=C_TEXT, bold=False, ha="left", va="top"):
        ax.text(
            x,
            y,
            s,
            fontsize=size,
            color=color,
            weight="bold" if bold else "normal",
            ha=ha,
            va=va,
            linespacing=1.25,
        )

    def conn(pts, color=LINE, lw=1.3, arrow=False, dashed=False):
        style = (0, (4.5, 3.5)) if dashed else "-"
        if len(pts) > 2 or not arrow:
            sub = pts[:-1] if arrow else pts
            ax.plot(*zip(*sub), color=color, lw=lw, ls=style, solid_capstyle="round")
        if arrow:
            ax.add_patch(
                FancyArrowPatch(
                    pts[-2],
                    pts[-1],
                    arrowstyle="-|>",
                    mutation_scale=9.5,
                    color=color,
                    lw=lw,
                    ls=style,
                    shrinkA=0,
                    shrinkB=0,
                )
            )

    def badge(x, y, num, fill=C_STEEL):
        ax.add_patch(Ellipse((x, y), 38, 38, facecolor=fill, edgecolor="white", lw=1.2, zorder=6))
        ax.text(x, y + 1, str(num), fontsize=7.6, color="white", weight="bold", ha="center", va="center", zorder=7)

    def tensor_icon(x, y, size=62):
        shades = ["#5D7C99", "#7492AE", "#8EA8C0", "#AEC3D5", "#D1DFEA"]
        cell = size / 6
        for r in range(6):
            for c in range(6):
                ax.add_patch(
                    Rectangle(
                        (x + c * cell, y + r * cell),
                        cell,
                        cell,
                        facecolor=shades[(r * 7 + c * 3 + r * c) % len(shades)],
                        edgecolor="white",
                        lw=0.25,
                    )
                )
        ax.add_patch(Rectangle((x, y), size, size, facecolor="none", edgecolor=LINE, lw=0.7))
        for c in range(6):
            ax.add_patch(
                Rectangle(
                    (x + c * cell, y - 12),
                    cell,
                    8,
                    facecolor=["#7EB2B9", "#4A939E", "#A7CFD4"][c % 3],
                    edgecolor=LINE,
                    lw=0.3,
                )
            )

    def mol_icon(x, y, color=INK, mirror=False):
        pts = [(-24, -22), (0, -29), (23, -9), (17, 22), (-12, 28), (-30, 3)]
        if mirror:
            pts = [(-a, b) for a, b in pts]
        pts = [(x + a, y + b) for a, b in pts]
        for a, b in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (1, 4)]:
            ax.plot([pts[a][0], pts[b][0]], [pts[a][1], pts[b][1]], color=color, lw=1.0)
        for px, py in pts:
            ax.add_patch(Ellipse((px, py), 8, 8, facecolor=color, edgecolor=color))

    # Top reference-conformer route (ref_pos)
    conn([(300, 290), (300, 185), (1025, 185), (1025, 222)], C_SLATE, 1.3, arrow=True)
    conn([(655, 185), (655, 222)], C_SLATE, 1.2, arrow=True)
    label(565, 146, r"Reference conformer route ($r_{\mathrm{ref}}$)", size=7.8, color=C_TEXT, ha="center")

    # Probe 1 (Feature-path audit)
    conn([(165, 326), (165, 130)], C_STEEL, 1.1, dashed=True)
    label(45, 58, "Feature-path audit", size=8.0, color=C_NAVY, bold=True)
    label(45, 92, "Trace ref_chirality consumers", size=7.4, color=C_MUTED)

    # Probe 3 (ref_pos reflection crossover) routed directly to the ref_pos horizontal path
    badge(1025, 185, 3, C_SLATE)
    conn([(1025, 165), (1025, 118), (1145, 118)], C_SLATE, 1.1, dashed=True)
    label(1160, 56, r"$r_{\mathrm{ref}}$ reflection crossover", size=8.0, color=C_NAVY, bold=True)
    label(1160, 90, r"SMILES $\times$ reference conformer", size=7.4, color=C_TEXT)
    label(1160, 122, "Native and reflected paired seeds", size=7.2, color=C_MUTED)

    # Pass 1 & Pass 2 containers (wider gap for rank-0 and wider gap for x_pred)
    for x0, w0, title in [(445, 390, "Pass 1, Structure"), (945, 390, "Pass 2, Affinity")]:
        rbox(x0, 222, w0, 240, edge=LINE, fill=STAGE_FILL, lw=1.35)
        label(x0 + w0 / 2, 240, title, size=8.2, color=C_NAVY, bold=True, ha="center")

    # Featurizer & SMILES input
    rbox(205, 290, 175, 110, edge=LINE, fill=BOX_FILL, lw=1.3)
    label(292, 333, "Featurizer", size=8.0, color=C_TEXT, ha="center")
    label(75, 333, "SMILES", size=8.0, color=C_TEXT, ha="center")
    conn([(128, 345), (205, 345)], LINE, 1.4, arrow=True)
    badge(165, 345, 1, C_STEEL)
    conn([(380, 345), (470, 345)], LINE, 1.4, arrow=True)

    # Trunks + pair tensors + denoising diffusion
    for trunk_x, tensor_x, diff_x in [(470, 608, 688), (970, 1108, 1188)]:
        rbox(trunk_x, 290, 118, 110, edge=LINE, fill=BOX_FILL, lw=1.2)
        label(trunk_x + 59, 333, "Trunk", size=7.8, color=C_TEXT, ha="center")
        conn([(trunk_x + 118, 345), (tensor_x, 345)], LINE, 1.2, arrow=True)
        tensor_icon(tensor_x, 314, 62)
        conn([(tensor_x + 62, 345), (diff_x, 345)], LINE, 1.2, arrow=True)
        rbox(diff_x, 290, 128, 110, edge=LINE, fill=BOX_FILL, lw=1.2)
        label(diff_x + 64, 322, "Denoising\ndiffusion", size=7.1, color=C_TEXT, ha="center")

    # Pass 1 -> Pass 2 connector with clean whitespace around rank-0
    conn([(816, 345), (970, 345)], LINE, 1.4, arrow=True)
    label(890, 298, "rank-0", size=7.0, color=C_MUTED, ha="center")

    # Steering annotations beneath Pass 1 and Pass 2
    label(640, 482, "Steering ON", size=8.0, color=C_TEAL, bold=True, ha="center")
    label(640, 514, "use_potentials enabled", size=7.2, color=C_MUTED, ha="center")
    label(1140, 482, "Steering OFF", size=8.0, color=C_CORAL, bold=True, ha="center")
    label(1140, 514, "Hard-disabled, re-diffuses", size=7.2, color=C_MUTED, ha="center")

    # x_pred + AffinityModule (generous gap between badges 2 and 4)
    conn([(1316, 345), (1410, 345)], LINE, 1.4, arrow=True)
    conn([(1498, 345), (1592, 345)], LINE, 1.4, arrow=True)
    mol_icon(1456, 345, INK, mirror=True)
    label(1456, 260, r"$x_{\mathrm{pred}}$", size=8.4, color=C_NAVY, bold=True, ha="center")
    label(1456, 412, "Best ipTM\n(unwritten)", size=6.7, color=C_MUTED, ha="center")

    rbox(1592, 222, 268, 240, edge=LINE, fill=STAGE_FILL, lw=1.35)
    label(1726, 240, "AffinityModule", size=8.2, color=C_NAVY, bold=True, ha="center")
    conn([(1592, 345), (1624, 345)], LINE, 1.2, arrow=True)
    rbox(1624, 290, 204, 110, edge=LINE, fill=BOX_FILL, lw=1.2)
    label(1726, 320, "Affinity\nhead", size=7.8, color=C_TEXT, ha="center")
    label(1726, 422, r"$\times$2 ensemble", size=7.4, color=C_MUTED, ha="center")
    conn([(1860, 345), (1905, 345)], LINE, 1.4, arrow=True)
    label(1948, 318, "Affinity\nJSON", size=7.6, color=C_TEXT, ha="center")
    label(1726, 482, "Calibrated affinity", size=7.6, color=C_TEXT, ha="center")

    # Saved .cif branch from Pass 1
    conn([(890, 345), (890, 578), (770, 578)], LINE, 1.35, arrow=True)
    mol_icon(710, 618, C_TEAL, mirror=False)
    label(770, 594, "Saved .cif", size=8.0, color=C_NAVY, bold=True)
    label(770, 628, "Pass 1 coordinates", size=7.4, color=C_MUTED)

    # Probe 2 (Scored-pose capture) cleanly left of Best ipTM
    badge(1358, 345, 2, C_STEEL)
    conn([(1358, 365), (1358, 578), (1025, 578)], C_STEEL, 1.1, dashed=True)
    label(1025, 594, "Scored-pose capture", size=8.0, color=C_NAVY, bold=True)
    label(1025, 628, "Assign realized stereochemistry", size=7.4, color=C_TEXT)
    label(1025, 660, "Compare paired-seed stereoisomers", size=7.2, color=C_MUTED)

    # Probe 4 (x_pred hooks) cleanly right of Best ipTM
    badge(1554, 345, 4, C_STEEL)
    conn([(1554, 365), (1554, 578), (1592, 578)], C_STEEL, 1.1, dashed=True)
    label(1592, 594, r"$x_{\mathrm{pred}}$ coordinate probes", size=8.0, color=C_NAVY, bold=True)
    label(1592, 628, "In-place mirror and +20 \u00c5 shift", size=7.4, color=C_TEXT)
    label(1592, 660, "Fixed protein and trunk tensors", size=7.2, color=C_MUTED)

    # Left bottom summary + clean footer (zero colons)
    label(45, 594, "Two-stage inference", size=8.0, color=C_NAVY, bold=True)
    label(45, 628, "Separate model checkpoints\nand diffusion passes", size=7.4, color=C_MUTED)

    ax.plot([45, 1955], [728, 728], color="#CBD5E1", lw=0.7)
    label(
        45,
        744,
        "Solid arrows denote execution and feature flow   |   Dashed leaders mark probe sites",
        size=7.0,
        color=C_MUTED,
    )
    label(1955, 744, "Boltz-2 v2.2.1 (b1ebfc4)", size=7.0, color=C_MUTED, ha="right")

    _save(fig, "fig1_architecture")


# ---------------------------------------------------------------------------
# Figure 2: Single-Panel Stage-Wise Chirality Funnel (Panel b moved to Table 2)
# ---------------------------------------------------------------------------
def make_fig2_stereo_funnel() -> None:
    b20 = pd.read_csv(RESULTS / "breadth20.csv")
    stages = [
        ("Parsed\ninput", "stereo_parsed_input"),
        ("Reference\nconformer", "stereo_reference_conformer"),
        ("Pass 1 CIF\n(Ckpt 2)", "stereo_initial"),
        ("Affinity head\n(Ckpt 3)", "realized_stereo"),
    ]
    b20_pct = [100.0 * (b20[col] == "correct").mean() for _, col in stages]
    pin1_off = [100.0, 100.0, 50.0, 50.0]
    pin1_on = [100.0, 100.0, 100.0, 100.0 * 8 / 18]

    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    x = np.arange(len(stages))

    ax.axhline(50.0, color="#94A3B8", ls=":", lw=1.0, zorder=1)
    ax.text(0.03, 52.5, "50% (chance)", fontsize=7.5, color=C_MUTED)

    ax.plot(
        x, pin1_on, "-o", color=C_TEAL, lw=2.0, ms=5.8, zorder=4,
        label="PIN1 pilot, steering ON (n = 18)"
    )
    ax.plot(
        x, pin1_off, "--s", color=C_LIGHT_BLUE, lw=1.8, ms=5.2, zorder=3,
        label="PIN1 pilot, steering OFF (n = 18)"
    )
    ax.plot(
        x, b20_pct, "-D", color=C_NAVY, lw=2.1, ms=5.5, zorder=5,
        label="Breadth20, steering OFF (n = 80)"
    )

    ax.annotate(
        "Steering rescues Pass 1 (100%)\nbut is disabled in Pass 2 (44.4%)",
        xy=(2.97, pin1_on[3] - 0.8),
        xytext=(0.55, 20.0),
        fontsize=7.3,
        color=C_TEXT,
        arrowprops={"arrowstyle": "->", "color": C_TEAL, "lw": 1.1, "connectionstyle": "arc3,rad=0.16"},
        bbox={"boxstyle": "round,pad=0.32", "fc": "white", "ec": C_TEAL, "lw": 0.8},
    )
    ax.annotate(
        f"Breadth20 {100 - b20_pct[3]:.1f}% flipped\n({b20_pct[3]:.1f}% preserved at Ckpt 3)",
        xy=(3.00, b20_pct[3] + 3.0),
        xytext=(2.20, 92.0),
        fontsize=7.1,
        color=C_TEXT,
        arrowprops={"arrowstyle": "->", "color": C_NAVY, "lw": 1.1, "connectionstyle": "arc3,rad=-0.15"},
        bbox={"boxstyle": "round,pad=0.32", "fc": "white", "ec": C_NAVY, "lw": 0.8},
    )

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _ in stages])
    ax.set_xlim(-0.22, 3.45)
    ax.set_ylim(0, 116)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Requested chirality preserved (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.22), ncol=2, columnspacing=1.4)

    fig.tight_layout()
    _save(fig, "fig2_stereo_funnel")


# ---------------------------------------------------------------------------
# Figure 3: PORCN 3D Structural Case (Crop baked-in header for NeurIPS caption)
# ---------------------------------------------------------------------------
def make_fig3_structural_case() -> None:
    src = RESULTS / "structural_case" / "structural_case_figure.png"
    if not src.exists():
        print(f"skipping fig3_structural_case (missing {src})")
        return
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    im = Image.open(src).convert("RGB")
    w, h = im.size
    # Trim the top baked-in title/subtitle banner (top ~13% of 1280px = 162px)
    crop_top = int(round(h * 0.126))
    cropped = im.crop((0, crop_top, w, h))
    cropped.save(OUT_DIR / "fig3_structural_case.png", dpi=(600, 600))
    cropped.save(OUT_DIR / "fig3_structural_case.pdf", resolution=600.0)
    print(f"wrote {OUT_DIR / 'fig3_structural_case.pdf'} (+ .png)")


# ---------------------------------------------------------------------------
# Figure 4: ChEMBL vs. Boltz-2 Stereoselectivity (20 Targets)
# ---------------------------------------------------------------------------
def make_fig4_chembl_vs_boltz() -> None:
    targets = pd.read_csv(RESULTS / "breadth20_targets.csv")
    fig, ax = plt.subplots(figsize=(5.5, 3.55))

    ax.axhspan(
        -0.25, 0.25, color=C_BAND, zorder=0,
        label=r"$\pm 0.25\ \mathrm{pIC}_{50}$ reference band"
    )
    ax.axhline(0.0, color="#94A3B8", ls="--", lw=0.9, zorder=1)
    xs = np.linspace(0, 1.0, 40)
    ax.plot(xs, xs, color="#94A3B8", ls=":", lw=1.0, zorder=1, label=r"Identity ($\Delta_{\mathrm{pred}} = \Delta_{\mathrm{exp}}$)")

    palette = {"tail": C_STEEL, "middle": C_NAVY, "near_zero": C_TEAL}
    grp_labels = {
        "tail": r"Tail cliff ($\Delta_{\mathrm{exp}} \geq 1.0$)",
        "middle": r"Middle ($0.3\mathrm{-}1.0$)",
        "near_zero": r"Near-zero ($\leq 0.3$)",
    }

    for grp in ("tail", "middle", "near_zero"):
        sub = targets[targets["group"] == grp]
        collapsed = sub[sub["valid"] == 0]
        distinct = sub[sub["valid"] > 0]
        if len(collapsed):
            ax.scatter(
                collapsed["delta_exp"], collapsed["delta_pred"],
                s=46, facecolors="white", edgecolors=palette[grp], lw=1.6, zorder=3,
                label=f"{grp_labels[grp]}, collapsed",
            )
        if len(distinct):
            ax.scatter(
                distinct["delta_exp"], distinct["delta_pred"],
                s=50, facecolors=palette[grp], edgecolors=C_TEXT, lw=0.8, zorder=4,
                label=f"{grp_labels[grp]}, distinct seed",
            )

    # Exact target callouts with non-crossing leader lines
    callouts = [
        ("CHEMBL1825", "TNF (5.11)", (4.20, 0.65)),
        ("CHEMBL249", "NK1R (4.10)", (4.18, 0.43)),
        ("CHEMBL1255163", "PORCN (4.03)", (3.12, 0.36)),
        ("CHEMBL3714079", "GPR84 (4.70)", (4.52, -0.37)),
    ]
    for tid, text, xytext in callouts:
        row = targets[targets["target_chembl_id"] == tid].iloc[0]
        ax.annotate(
            text,
            xy=(row["delta_exp"], row["delta_pred"]),
            xytext=xytext,
            fontsize=7.3,
            color=C_TEXT,
            arrowprops={"arrowstyle": "-", "color": C_SLATE, "lw": 0.75, "shrinkA": 2, "shrinkB": 4},
        )

    ax.set_xlim(-0.25, 5.45)
    ax.set_ylim(-0.52, 1.08)
    ax.set_xlabel(r"Experimental stereoselectivity $\Delta\mathrm{pAct}$ (ChEMBL, same assay)")
    ax.set_ylabel(r"Predicted $\Delta\mathrm{pIC}_{50}$ (2-seed mean)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=2, columnspacing=1.2, handletextpad=0.5)

    fig.tight_layout()
    _save(fig, "fig4_chembl_vs_boltz")


# ---------------------------------------------------------------------------
# Figure 5: Coordinate-Perturbation Probes (Symmetric 2-Panel Layout)
# ---------------------------------------------------------------------------
def make_fig5_coordinate_probes() -> None:
    b20 = pd.read_csv(RESULTS / "breadth20.csv")
    targets = pd.read_csv(RESULTS / "breadth20_targets.csv")
    nf = pd.read_csv(RESULTS / "noise_floor.csv")
    nf_m = pd.read_csv(RUNS / "noise_floor" / "manifest.csv")
    nf_all = nf.merge(nf_m[["run_name", "ligand_index", "arm"]], on="run_name")
    nf_sigmas = nf_all.groupby(["ligand_index", "arm"])["pred_pic50"].std().values

    tail_exp = targets[targets["group"] == "tail"]["delta_exp"].values
    mir_abs = b20["delta_pic50_mirrored"].abs().values
    far_abs = b20["delta_pic50_far"].abs().values

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.6, 4.35), gridspec_kw={"width_ratios": [1.10, 1.24], "wspace": 0.36}
    )

    # Panel a: Consistent median-labeled magnitude ladder
    rng = np.random.default_rng(42)
    cats = [
        ("ChEMBL tail\n" + r"$\Delta_{\mathrm{exp}}$" + "\n(n = 9)", tail_exp, C_STEEL),
        ("Seed noise\n" + r"$\sigma$" + "\n(n = 6)", nf_sigmas, C_SLATE),
        (r"$x_{\mathrm{pred}}$" + " +20 \u00c5\nshift\n(n = 80)", far_abs, C_NAVY),
        (r"$x_{\mathrm{pred}}$ mirror" + "\nin place\n(n = 80)", mir_abs, C_TEAL),
    ]
    positions = np.arange(len(cats))
    for i, (_, vals, col) in enumerate(cats):
        jitter = rng.uniform(-0.15, 0.15, size=len(vals))
        ax1.scatter(np.full_like(vals, i, dtype=float) + jitter, vals, s=16, alpha=0.68, color=col, edgecolors="none", zorder=3)
        med = float(np.median(vals))
        ax1.hlines(med, i - 0.28, i + 0.28, color=C_TEXT, lw=1.8, zorder=5)
        y_lbl = max(vals) * (2.2 if i >= 2 else 1.45)
        ax1.text(i, y_lbl, f"med {med:.3f}", ha="center", va="bottom", fontsize=7.0, color=C_TEXT)

    ax1.set_yscale("log")
    ax1.set_ylim(2.5e-4, 14.0)
    ax1.axhline(0.1, color=C_STEEL, ls="--", lw=0.85, alpha=0.8, zorder=2)
    ax1.text(-0.35, 0.115, r"0.1 $\mathrm{pIC}_{50}$ (1.26$\times$)", ha="left", va="bottom", fontsize=7.0, color=C_NAVY)

    ax1.set_xticks(positions)
    ax1.set_xticklabels([c[0] for c in cats], fontsize=7.2)
    ax1.set_ylabel(r"Magnitude $|\Delta|$ or $\sigma$ ($\mathrm{pAct}$ or $\mathrm{pIC}_{50}$, log)")
    ax1.text(
        0.34, 0.84,
        "80/80 mirror runs below 0.1\nBlack bars show medians\nUpstream tensors fixed",
        transform=ax1.transAxes, fontsize=6.9, color=C_MUTED, linespacing=1.28,
    )
    _panel_header(ax1, "a", "Effect magnitude by measurement type", pad=9)

    # Panel b: Per-target signed shifts with readable gene/protein names
    ordered = targets.sort_values("far_mean", ascending=True).reset_index(drop=True)
    y = np.arange(len(ordered))
    ax2.axvline(0.0, color=C_TEXT, ls="--", lw=0.8, zorder=1)
    ax2.axvspan(-0.1, 0.1, color=C_BAND, zorder=0)

    far_err = np.vstack([ordered["far_mean"] - ordered["far_min"], ordered["far_max"] - ordered["far_mean"]])
    mir_err = np.vstack([ordered["mirror_mean"] - ordered["mirror_min"], ordered["mirror_max"] - ordered["mirror_mean"]])

    ax2.errorbar(
        ordered["far_mean"], y + 0.16, xerr=far_err, fmt="o", ms=3.5, lw=0.95,
        color=C_NAVY, ecolor=C_NAVY, alpha=0.88, label="+20 \u00c5 shift (mean and range)", zorder=4,
    )
    ax2.errorbar(
        ordered["mirror_mean"], y - 0.16, xerr=mir_err, fmt="s", ms=3.2, lw=0.9,
        color=C_TEAL, ecolor=C_TEAL, alpha=0.88, label="In-place mirror (mean and range)", zorder=3,
    )

    short_labels = [
        f"{TARGET_SHORT_NAMES.get(row['target_chembl_id'], row['target_chembl_id'])} ({row['group'][0].upper()})"
        for _, row in ordered.iterrows()
    ]
    ax2.set_yticks(y)
    ax2.set_yticklabels(short_labels, fontsize=7.0)
    ax2.set_xlim(-0.165, 0.125)
    ax2.set_xlabel(r"Signed $\Delta\mathrm{pIC}_{50}$ (perturbed minus original)")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=1)
    _panel_header(ax2, "b", "Coordinate-perturbation response by target", pad=9)

    fig.subplots_adjust(left=0.09, right=0.98, top=0.91, bottom=0.22, wspace=0.38)
    _save(fig, "fig5_coordinate_probes")


# ---------------------------------------------------------------------------
# Figure 6: Seed Noise Floor and 2x2 Reflection Crossover (Symmetric 2-Panel)
# ---------------------------------------------------------------------------
def make_fig6_noise_and_crossover() -> None:
    nf = pd.read_csv(RESULTS / "noise_floor.csv")
    nf_m = pd.read_csv(RUNS / "noise_floor" / "manifest.csv")
    nf_all = nf.merge(nf_m[["run_name", "ligand_index", "arm"]], on="run_name")

    rc = pd.read_csv(RESULTS / "reflection_crossover.csv")
    rc_m = pd.read_csv(RUNS / "reflection_crossover" / "manifest.csv")
    rc_all = rc.merge(rc_m[["run_name", "pair_id", "arm_id", "replicate"]], on="run_name")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.4, 3.45), gridspec_kw={"width_ratios": [1.12, 1.0], "wspace": 0.28}
    )

    # Panel a: Centered replicate variability
    lig_names = {0: "nf0\n(Wnt-3a)", 1: "nf1\n(IDH1)", 2: "nf2\n(SPR)"}
    rng = np.random.default_rng(7)
    ax1.axhline(0.0, color="#94A3B8", ls="--", lw=0.85)

    for lig in (0, 1, 2):
        for offset, arm, col in ((-0.17, "native", C_NAVY), (0.17, "substituted", C_STEEL)):
            sub = nf_all[(nf_all["ligand_index"] == lig) & (nf_all["arm"] == arm)]
            centered = sub["pred_pic50"] - sub["pred_pic50"].mean()
            sig = float(sub["pred_pic50"].std())
            xpos = lig + offset + rng.uniform(-0.04, 0.04, size=len(centered))
            lbl = arm.capitalize() if lig == 0 else None
            ax1.scatter(xpos, centered, s=26, color=col, alpha=0.82, edgecolors="white", lw=0.4, label=lbl, zorder=3)
            ax1.errorbar(lig + offset, 0.0, yerr=sig, fmt="none", ecolor=C_TEXT, elinewidth=1.4, capsize=3.5, zorder=4)
            ax1.text(lig + offset, centered.max() + 0.07, rf"$\sigma$={sig:.3f}", ha="center", va="bottom", fontsize=7.0, color=C_TEXT)

    ax1.set_xticks([0, 1, 2])
    ax1.set_xticklabels([lig_names[i] for i in (0, 1, 2)])
    ax1.set_ylim(-0.72, 1.18)
    ax1.set_ylabel(r"Centered replicate $\mathrm{pIC}_{50}$ (score minus arm mean)")
    ax1.set_xlabel("Eight seeds per ligand and arm (bars show 1 SD)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.26), ncol=2)
    _panel_header(ax1, "a", "Replicate variability by ligand and input arm", pad=9)

    # Panel b: 2x2 Reflection crossover
    piv = rc_all.pivot_table(index=["pair_id", "replicate"], columns="arm_id", values="pred_pic50").dropna()
    same_conf_x = np.concatenate([piv["a_crossed"].values, piv["a_native"].values])
    same_conf_y = np.concatenate([piv["b_native"].values, piv["b_crossed"].values])
    diff_conf_x = np.concatenate([piv["a_native"].values, piv["b_native"].values])
    diff_conf_y = np.concatenate([piv["a_crossed"].values, piv["b_crossed"].values])

    lo = min(same_conf_x.min(), diff_conf_x.min()) - 0.14
    hi = max(same_conf_x.max(), diff_conf_x.max()) + 0.14
    ax2.plot([lo, hi], [lo, hi], color="#94A3B8", ls="--", lw=0.9, zorder=1)
    ax2.scatter(
        diff_conf_x, diff_conf_y, s=28, color=C_STEEL, alpha=0.78, edgecolors="white", lw=0.4, zorder=3,
        label=rf"Mirror $r_{{\mathrm{{ref}}}}$, fixed graph (mean $|\Delta|$ = {np.abs(diff_conf_y - diff_conf_x).mean():.3f})",
    )
    ax2.scatter(
        same_conf_x, same_conf_y, s=25, facecolors="none", edgecolors=C_NAVY, lw=1.15, zorder=4,
        label=rf"Flip R/S label, fixed $r_{{\mathrm{{ref}}}}$ (max $|\Delta|$ = {np.abs(same_conf_y - same_conf_x).max():.6f})",
    )
    ax2.set_xlim(lo, hi)
    ax2.set_ylim(lo, hi)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel(r"Baseline arm predicted $\mathrm{pIC}_{50}$")
    ax2.set_ylabel(r"Perturbed arm predicted $\mathrm{pIC}_{50}$")
    ax2.text(
        0.04, 0.95,
        f"{np.count_nonzero(same_conf_x == same_conf_y)}/{len(same_conf_x)} exact matches\n5 pairs, 3 seeds, 2 contrasts",
        transform=ax2.transAxes, va="top", fontsize=7.2, color=C_TEXT, linespacing=1.25,
    )
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.26), ncol=1)
    _panel_header(ax2, "b", "Perturbed vs. baseline affinity predictions", pad=9)

    fig.subplots_adjust(left=0.09, right=0.98, top=0.90, bottom=0.28, wspace=0.28)
    _save(fig, "fig6_noise_and_crossover")


def main() -> None:
    _set_style()
    make_fig1_architecture()
    make_fig2_stereo_funnel()
    make_fig3_structural_case()
    make_fig4_chembl_vs_boltz()
    make_fig5_coordinate_probes()
    make_fig6_noise_and_crossover()


if __name__ == "__main__":
    main()
