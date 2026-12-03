"""Generate publication-ready figures for the CS279 Boltz-2 stereoselectivity report.

Reads the verified CSV outputs in `results/` and writes 300 DPI PNG and vector
PDF figures into `figures/`:

  1. fig1_stereo_funnel_and_collapse   4-stage chirality survival + 92.5% pair collapse
  2. fig2_chembl_vs_boltz              Experimental ΔpAct vs. Boltz-2 ΔpIC50 (20 targets)
  3. fig3_xpred_coordinate_probes      Effect-size ladder + signed +20 A / mirror shifts
  4. fig4_noise_floor_and_crossover    14x target noise spread + bit-exact 0.0 graph test

Usage:
    .venv/bin/python scripts/make_figures.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
RUNS = ROOT / "runs"
FIG_DIR = ROOT / "figures"

# Colorblind-safe publication palette (Okabe-Ito inspired)
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_AMBER = "#E69F00"
C_GRAY = "#6B7280"
C_LIGHT = "#D1D5DB"
C_DARK = "#111827"


def _set_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "axes.edgecolor": "#374151",
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.2,
            "legend.frameon": False,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
        }
    )


def _save(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out)
    plt.close(fig)
    print(f"wrote {FIG_DIR / (stem + '.png')} (+ .pdf)")


# ---------------------------------------------------------------------------
# Figure 1: 4-Stage Chirality Survival Funnel + Paired-Seed Collapse
# ---------------------------------------------------------------------------
def make_fig1() -> None:
    b20 = pd.read_csv(RESULTS / "breadth20.csv")
    stages = [
        ("Parsed\nInput", "stereo_parsed_input"),
        ("Ref.\nConformer", "stereo_reference_conformer"),
        ("Pass 1 CIF\n(Ckpt 2)", "stereo_initial"),
        ("Affinity Head\n(Ckpt 3)", "realized_stereo"),
    ]
    b20_pct = [100.0 * (b20[col] == "correct").mean() for _, col in stages]

    # PIN1 instrumentation pilot counts from data/pilot/RESULTS.md (n = 18 per arm)
    pin1_off = [100.0, 100.0, 100.0 * 9 / 18, 100.0 * 9 / 18]
    pin1_on = [100.0, 100.0, 100.0 * 18 / 18, 100.0 * 8 / 18]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.4, 4.1), gridspec_kw={"width_ratios": [1.35, 1.0]}
    )

    x = np.arange(len(stages))
    ax1.plot(x, pin1_on, "-o", color=C_TEAL, lw=2.2, ms=6.5, label="PIN1 pilot — steering ON (n=18)")
    ax1.plot(x, pin1_off, "--s", color=C_AMBER, lw=1.8, ms=5.5, label="PIN1 pilot — steering OFF (n=18)")
    ax1.plot(x, b20_pct, "-D", color=C_BLUE, lw=2.4, ms=6.5, label="Breadth20 — steering OFF (n=80)")

    ax1.axhline(50.0, color=C_GRAY, ls=":", lw=1.1, zorder=0)
    ax1.text(0.05, 52.2, "50% (coin flip)", color=C_GRAY, fontsize=8, style="italic")

    # Direct callout on the Pass 1 -> Pass 2 drop with steering ON
    ax1.annotate(
        "Steering rescues Pass 1 (100%)\nbut is hard-disabled in Pass 2 (44%)",
        xy=(3, pin1_on[3]),
        xytext=(0.75, 24),
        fontsize=8,
        color=C_DARK,
        arrowprops={"arrowstyle": "->", "color": C_TEAL, "lw": 1.2, "connectionstyle": "arc3,rad=0.18"},
        bbox={"boxstyle": "round,pad=0.3", "fc": "#F0FDF4", "ec": C_TEAL, "lw": 0.8},
    )
    ax1.annotate(
        f"Breadth20: {100 - b20_pct[3]:.1f}% flipped\n({b20_pct[3]:.1f}% preserved at Ckpt 3)",
        xy=(3, b20_pct[3]),
        xytext=(1.55, 72),
        fontsize=8,
        color=C_DARK,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 1.2, "connectionstyle": "arc3,rad=-0.15"},
        bbox={"boxstyle": "round,pad=0.3", "fc": "#EFF6FF", "ec": C_BLUE, "lw": 0.8},
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels([label for label, _ in stages])
    ax1.set_ylim(0, 112)
    ax1.set_ylabel("Requested Chirality Preserved (%)")
    ax1.set_title("A. Chirality Survival Through Both Passes")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, -0.24))

    # Panel B: Paired-seed collapse breakdown
    cohorts = ["5-Target Native\n(n = 30 pairs)", "Breadth20 Native\n(n = 40 pairs)"]
    void_pct = np.array([100.0 * 27 / 30, 100.0 * 37 / 40])
    swapped_pct = np.array([100.0 * 3 / 30, 100.0 * 3 / 40])
    both_ok_pct = np.array([0.0, 0.0])

    y = np.arange(len(cohorts))
    ax2.barh(y, void_pct, height=0.52, color=C_ORANGE, label="Void: collapsed to same enantiomer")
    ax2.barh(y, swapped_pct, left=void_pct, height=0.52, color=C_AMBER, label="Valid but both inverted (swapped)")
    ax2.barh(y, both_ok_pct, left=void_pct + swapped_pct, height=0.52, color=C_TEAL, label="Valid: both requested correct (0%)")

    for i, (vp, sp, count) in enumerate(zip(void_pct, swapped_pct, ("27/30", "37/40"))):
        ax2.text(vp / 2, i, f"{count} collapsed\n({vp:.1f}%)", ha="center", va="center", color="white", fontweight="bold", fontsize=9)
        ax2.text(vp + sp / 2, i, f"{sp:.1f}%", ha="center", va="center", color=C_DARK, fontsize=8)
    ax2.text(50, 0.5, "Both requested correct: 0/30 and 0/40", ha="center", fontsize=8.5)

    ax2.set_yticks(y)
    ax2.set_yticklabels(cohorts)
    ax2.set_xlim(0, 105)
    ax2.set_xlabel("Percentage of Paired-Seed Comparisons (%)")
    ax2.set_title("B. Paired Collapse at the Affinity Head")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.24), ncol=1)

    fig.tight_layout()
    _save(fig, "fig1_stereo_funnel_and_collapse")


# ---------------------------------------------------------------------------
# Figure 2: Experimental ΔpAct vs. Predicted ΔpIC50 across 20 Targets
# ---------------------------------------------------------------------------
def make_fig2() -> None:
    targets = pd.read_csv(RESULTS / "breadth20_targets.csv")
    fig, ax = plt.subplots(figsize=(6.8, 4.6))

    # Reference noise band from noise floor (~0.25 pAct)
    ax.axhspan(-0.25, 0.25, color=C_LIGHT, alpha=0.45, zorder=0, label="±0.25 pIC50 reference band (not a target-specific test)")
    ax.axhline(0.0, color=C_GRAY, ls="--", lw=1.0, zorder=1)

    # Ideal y = x guide clipped to visible region
    xs = np.linspace(0, 1.0, 50)
    ax.plot(xs, xs, color=C_GRAY, ls=":", lw=1.1, zorder=1, label="Equal numerical effect (Δpred = Δexp)")

    palette = {"tail": C_ORANGE, "middle": C_BLUE, "near_zero": C_TEAL}
    labels = {"tail": "Tail chiral cliff (Δexp ≥ 1.0)", "middle": "Middle (0.3–1.0)", "near_zero": "Near-zero control (≤ 0.3)"}

    for grp in ("tail", "middle", "near_zero"):
        sub = targets[targets["group"] == grp]
        collapsed = sub[sub["valid"] == 0]
        has_valid = sub[sub["valid"] > 0]
        if len(collapsed):
            ax.scatter(
                collapsed["delta_exp"], collapsed["delta_pred"],
                s=58, facecolors="white", edgecolors=palette[grp], lw=1.8,
                zorder=3, label=f"{labels[grp]} (collapsed)"
            )
        if len(has_valid):
            ax.scatter(
                has_valid["delta_exp"], has_valid["delta_pred"],
                s=64, facecolors=palette[grp], edgecolors=C_DARK, lw=0.8,
                zorder=4, label=f"{labels[grp]} (≥1 distinct seed)"
            )

    # Annotate standout tail cliffs
    callouts = [
        ("CHEMBL1825", "TNF\n(Δexp=5.11)", (-0.85, 0.22)),
        ("CHEMBL3714079", "GPR84\n(4.70)", (-0.15, -0.34)),
        ("CHEMBL1255163", "PORCN\n(4.03)", (-0.55, -0.34)),
        ("CHEMBL249", "NK1R\n(4.10)", (0.12, 0.24)),
    ]
    for tid, text, (dx, dy) in callouts:
        row = targets[targets["target_chembl_id"] == tid].iloc[0]
        ax.annotate(
            text,
            xy=(row["delta_exp"], row["delta_pred"]),
            xytext=(row["delta_exp"] + dx, row["delta_pred"] + dy),
            fontsize=7.8,
            color=C_DARK,
            arrowprops={"arrowstyle": "-", "color": C_GRAY, "lw": 0.8},
        )

    ax.set_xlim(-0.25, 5.45)
    ax.set_ylim(-0.55, 1.05)
    ax.set_xlabel("Experimental Stereoselectivity ΔpAct (ChEMBL, same-assay)")
    ax.set_ylabel("Boltz-2 Mean Predicted ΔpIC50 (2 seeds)")
    non_ties = targets[targets["delta_exp"] != 0]
    sign_correct = (np.sign(non_ties["delta_pred"]) == np.sign(non_ties["delta_exp"])).sum()
    ax.set_title(f"ChEMBL vs. Boltz-2 Across 20 Targets\nSign accuracy: {sign_correct}/{len(non_ties)} = {100 * sign_correct / len(non_ties):.1f}% (experimental ties excluded)")
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.18), fontsize=7.6, ncol=1)

    fig.tight_layout()
    _save(fig, "fig2_chembl_vs_boltz")


# ---------------------------------------------------------------------------
# Figure 3: Coordinate Insensitivity — Effect-Size Ladder + Signed +20 A Shifts
# ---------------------------------------------------------------------------
def make_fig3() -> None:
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
        1, 2, figsize=(11.2, 4.8), gridspec_kw={"width_ratios": [1.05, 1.25]}
    )

    # Panel A: Log-scale magnitude comparison across all 5 regimes
    rng = np.random.default_rng(42)
    cats = [
        ("ChEMBL Tail\nΔexp (n=9)", tail_exp, C_ORANGE),
        ("Seed Noise σ\n(n=6 arms)", nf_sigmas, C_GRAY),
        ("x_pred +20 Å\nShift (n=80)", far_abs, C_BLUE),
        ("x_pred Mirror\nIn-Place (n=80)", mir_abs, C_TEAL),
    ]
    positions = np.arange(len(cats))
    for i, (_, vals, col) in enumerate(cats):
        jitter = rng.uniform(-0.16, 0.16, size=len(vals))
        ax1.scatter(np.full_like(vals, i, dtype=float) + jitter, vals, s=22, alpha=0.65, color=col, edgecolors="none")
        med = float(np.median(vals))
        ax1.hlines(med, i - 0.28, i + 0.28, color=C_DARK, lw=2.2, zorder=5)
        stat = f"mean={np.mean(vals):.3f}" if i >= 2 else f"med={med:.3f}"
        ax1.text(i, max(vals) * (2.5 if i == 3 else 1.5), stat, ha="center", va="bottom", fontsize=7.8, color=C_DARK)

    ax1.set_yscale("log")
    ax1.set_ylim(2e-4, 15.0)
    ax1.axhline(0.1, color=C_ORANGE, ls="--", lw=0.9, alpha=0.7)
    ax1.text(-0.3, 0.112, "0.1 pIC50 (1.26×)", ha="left", va="bottom", fontsize=7.5, color=C_ORANGE)

    ax1.set_xticks(positions)
    ax1.set_xticklabels([c[0] for c in cats], fontsize=8)
    ax1.set_ylabel("Magnitude |Δ| or σ (pAct / pIC50, log scale)")
    ax1.set_title("A. Coordinate Probes vs. Experimental Cliffs")
    ax1.text(
        0.36, 0.83,
        f"{(mir_abs < 0.1).sum()}/{len(mir_abs)} mirror runs below 0.1 pIC50\nBlack bars: medians\nUpstream representations fixed for probes",
        transform=ax1.transAxes, fontsize=7.3, style="italic", color=C_GRAY,
    )

    # Panel B: Per-target signed +20 A translation & mirror shifts (sorted by far_mean)
    ordered = targets.sort_values("far_mean", ascending=True).reset_index(drop=True)
    y = np.arange(len(ordered))
    ax2.axvline(0.0, color=C_DARK, ls="--", lw=0.9, zorder=1)
    ax2.axvspan(-0.1, 0.1, color=C_LIGHT, alpha=0.35, zorder=0)

    # Error bars showing min-max range across the 4 runs per target
    far_err = np.vstack([ordered["far_mean"] - ordered["far_min"], ordered["far_max"] - ordered["far_mean"]])
    mir_err = np.vstack([ordered["mirror_mean"] - ordered["mirror_min"], ordered["mirror_max"] - ordered["mirror_mean"]])

    ax2.errorbar(
        ordered["far_mean"], y + 0.15, xerr=far_err, fmt="o", ms=4.5, lw=1.1,
        color=C_BLUE, ecolor=C_BLUE, alpha=0.85, label="+20 Å pocket shift (mean & range)"
    )
    ax2.errorbar(
        ordered["mirror_mean"], y - 0.15, xerr=mir_err, fmt="s", ms=4.0, lw=1.0,
        color=C_TEAL, ecolor=C_TEAL, alpha=0.85, label="In-place mirror (mean & range)"
    )

    short_labels = [
        f"{row['target_chembl_id']} ({row['group'][0].upper()})" for _, row in ordered.iterrows()
    ]
    ax2.set_yticks(y)
    ax2.set_yticklabels(short_labels, fontsize=7.5)
    ax2.set_xlim(-0.17, 0.13)
    ax2.set_xlabel("Signed ΔpIC50 (perturbed − original)")
    ax2.set_title("B. Signed Response by Target (11/20 Shift Means > 0)")
    ax2.legend(loc="upper left", bbox_to_anchor=(0, -0.14), fontsize=7.8)
    ax1.text(0, -0.24, "T = tail; M = middle; N = near-zero. Ranges span four runs per target.\nThe 0.1 threshold is descriptive; experimental pAct spans activity types.", transform=ax1.transAxes, fontsize=7.3, color=C_GRAY)

    fig.tight_layout()
    _save(fig, "fig3_xpred_coordinate_probes")


# ---------------------------------------------------------------------------
# Figure 4: Noise Floor (14x Target Spread) + Bit-Exact Graph Degeneracy
# ---------------------------------------------------------------------------
def make_fig4() -> None:
    nf = pd.read_csv(RESULTS / "noise_floor.csv")
    nf_m = pd.read_csv(RUNS / "noise_floor" / "manifest.csv")
    nf_all = nf.merge(nf_m[["run_name", "ligand_index", "arm"]], on="run_name")

    rc = pd.read_csv(RESULTS / "reflection_crossover.csv")
    rc_m = pd.read_csv(RUNS / "reflection_crossover" / "manifest.csv")
    rc_all = rc.merge(rc_m[["run_name", "pair_id", "arm_id", "replicate"]], on="run_name")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.4, 4.2), gridspec_kw={"width_ratios": [1.15, 1.0]}
    )

    # Panel A: Centered replicate scatter for Native vs Substituted
    lig_names = {0: "nf0\n(Wnt-3a)", 1: "nf1\n(IDH1)", 2: "nf2\n(SPR)"}
    rng = np.random.default_rng(7)
    ax1.axhline(0.0, color=C_GRAY, ls="--", lw=0.9)

    for lig in (0, 1, 2):
        for offset, arm, col in ((-0.17, "native", C_BLUE), (0.17, "substituted", C_ORANGE)):
            sub = nf_all[(nf_all["ligand_index"] == lig) & (nf_all["arm"] == arm)]
            centered = sub["pred_pic50"] - sub["pred_pic50"].mean()
            sig = float(sub["pred_pic50"].std())
            xpos = lig + offset + rng.uniform(-0.045, 0.045, size=len(centered))
            lbl = arm.capitalize() if lig == 0 else None
            ax1.scatter(xpos, centered, s=36, color=col, alpha=0.8, edgecolors="white", lw=0.5, label=lbl, zorder=3)
            ax1.errorbar(lig + offset, 0.0, yerr=sig, fmt="none", ecolor=C_DARK, elinewidth=1.8, capsize=4, zorder=4)
            ax1.text(lig + offset, centered.max() + 0.07, f"σ={sig:.3f}", ha="center", va="bottom", fontsize=7.5, color=C_DARK)

    ax1.set_xticks([0, 1, 2])
    ax1.set_xticklabels([lig_names[i] for i in (0, 1, 2)])
    ax1.set_ylim(-0.75, 1.2)
    ax1.set_ylabel("Centered Replicate pIC50 (pIC50 − Arm Mean)")
    sigmas = nf_all.groupby(["ligand_index", "arm"])["pred_pic50"].std()
    ax1.set_title(f"A. Seed Noise: {sigmas.max() / sigmas.min():.1f}× Spread Across Ligand/Arm Groups")
    ax1.set_xlabel("Eight seeds per ligand and arm; bars show ±1 SD")
    ax1.legend(loc="upper right")

    # Panel B: Reflection crossover — bit-exact graph equality vs conformer shift
    piv = rc_all.pivot_table(index=["pair_id", "replicate"], columns="arm_id", values="pred_pic50").dropna()
    same_conf_x = np.concatenate([piv["a_crossed"].values, piv["a_native"].values])
    same_conf_y = np.concatenate([piv["b_native"].values, piv["b_crossed"].values])
    diff_conf_x = np.concatenate([piv["a_native"].values, piv["b_native"].values])
    diff_conf_y = np.concatenate([piv["a_crossed"].values, piv["b_crossed"].values])

    lo = min(same_conf_x.min(), diff_conf_x.min()) - 0.15
    hi = max(same_conf_x.max(), diff_conf_x.max()) + 0.15
    ax2.plot([lo, hi], [lo, hi], color=C_GRAY, ls="--", lw=1.0, zorder=1)
    ax2.scatter(
        diff_conf_x, diff_conf_y, s=38, color=C_ORANGE, alpha=0.75, edgecolors="white", lw=0.5,
        label=f"Mirror ref_pos, fixed graph (mean |Δ|={np.abs(diff_conf_y - diff_conf_x).mean():.3f})", zorder=3
    )
    ax2.scatter(
        same_conf_x, same_conf_y, s=32, facecolors="none", edgecolors=C_BLUE, lw=1.3,
        label=f"Flip R/S label, fixed ref_pos (max |Δ|={np.abs(same_conf_y - same_conf_x).max():.6f})", zorder=4
    )
    ax2.set_xlim(lo, hi)
    ax2.set_ylim(lo, hi)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("Baseline Arm Predicted pIC50")
    ax2.set_ylabel("Perturbed Arm Predicted pIC50")
    ax2.set_title("B. Crossover: Equal Scores at Fixed ref_pos")
    ax2.text(0.04, 0.96, f"{np.count_nonzero(same_conf_x == same_conf_y)}/{len(same_conf_x)} exact score matches\n5 enantiomer pairs\n× 3 seeds × 2 contrasts", transform=ax2.transAxes, va="top", fontsize=8)
    ax2.legend(loc="upper right", bbox_to_anchor=(1, -0.18), fontsize=7.6)

    fig.tight_layout()
    _save(fig, "fig4_noise_floor_and_crossover")


def main() -> None:
    _set_style()
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()


if __name__ == "__main__":
    main()
