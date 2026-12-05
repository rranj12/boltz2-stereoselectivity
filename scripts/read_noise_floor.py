"""Read a finished noise-floor run and report sigma.

`scripts/build_noise_floor.py` builds the replicate inputs and says what sigma
means, but nothing read them back: `scripts/analyze.py` groups by `pair_id` and
`arm_id`, which the noise-floor manifest does not have. The gate had inputs and
no readout. This is the readout.

Sigma is the standard deviation of predicted affinity across replicates of ONE
identical input, so it is computed per (ligand, arm) group and only then
aggregated. Pooling every prediction into one standard deviation would mix
between-ligand differences -- real chemistry -- into a number that is supposed
to measure the measurement.

The two arms answer different questions and are never averaged together:

  substituted   reference conformer pinned, so only Boltz's own stochasticity
                varies. This is the floor the crossover arm is read against.

  native        plain SMILES, so Boltz re-embeds its own conformer and ETKDG's
                unseeded randomness is in here too.

native - substituted is the unseeded conformer's own contribution, which is the
quantity the mechanistic arm exists to measure.

Nothing here runs Boltz or needs a GPU.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from stereobench.boltz_io import read_affinity_pic50
from stereobench.metrics import noise_sigma

# A sigma from two replicates is a number, not an estimate. Report it, flag it.
MIN_TRUSTWORTHY_REPLICATES = 4


def load_predictions(manifest: pd.DataFrame, out_root: Path) -> pd.DataFrame:
    """Attach a pred_pic50 column, dropping runs that produced no output."""
    table = manifest.copy()
    table["pred_pic50"] = [
        read_affinity_pic50(out_root, name) for name in table.run_name
    ]
    return table.dropna(subset=["pred_pic50"])


def load_predictions_csv(manifest: pd.DataFrame, path: Path) -> pd.DataFrame:
    """Take predictions from a results table instead of a local run directory.

    `scripts/modal_mechanistic.py` writes that table, so a run executed on
    Modal is read by exactly this code rather than by a second implementation.
    """
    results = pd.read_csv(path)
    missing = {"run_name", "pred_pic50"} - set(results.columns)
    if missing:
        raise SystemExit(f"{path} is missing column(s): {', '.join(sorted(missing))}")
    merged = manifest.merge(
        results[["run_name", "pred_pic50"]], on="run_name", how="left"
    )
    return merged.dropna(subset=["pred_pic50"])


def sigma_table(table: pd.DataFrame) -> pd.DataFrame:
    """One row per (ligand_index, arm): replicate count, sigma, spread.

    Groups with a single replicate are kept with sigma NaN rather than dropped
    or silently zeroed. A missing floor must read as missing; zero would make
    every later difference look significant.
    """
    rows = []
    for (ligand, arm), group in table.groupby(["ligand_index", "arm"]):
        values = list(group.pred_pic50)
        rows.append(
            {
                "ligand_index": ligand,
                "arm": arm,
                "n_replicates": len(values),
                "sigma": noise_sigma(values) if len(values) >= 2 else float("nan"),
                "mean_pic50": sum(values) / len(values),
                "range_pic50": max(values) - min(values),
            }
        )
    return pd.DataFrame(rows).sort_values(["arm", "ligand_index"])


def per_arm_sigma(sigmas: pd.DataFrame) -> dict[str, float]:
    """Mean sigma within each arm, over the groups that have one."""
    usable = sigmas.dropna(subset=["sigma"])
    return {arm: float(g.sigma.mean()) for arm, g in usable.groupby("arm")}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", default="runs/noise_floor/manifest.csv", type=Path)
    ap.add_argument(
        "--out-root",
        default="runs/noise_floor/outputs",
        type=Path,
        help="the run script's OUT_ROOT, not a boltz --out_dir",
    )
    ap.add_argument("--table", default="runs/noise_floor/sigma.csv", type=Path)
    ap.add_argument(
        "--predictions",
        type=Path,
        default=None,
        help="results CSV from modal_mechanistic.py, instead of --out-root",
    )
    args = ap.parse_args()

    manifest = pd.read_csv(args.manifest)
    if args.predictions:
        table = load_predictions_csv(manifest, args.predictions)
        source = args.predictions
    else:
        table = load_predictions(manifest, args.out_root)
        source = args.out_root
    missing = len(manifest) - len(table)
    print(f"predictions found : {len(table)} of {len(manifest)} (missing {missing})")
    if table.empty:
        raise SystemExit(
            f"no predictions from {source} -- has the run finished, and is this "
            "the run script's OUT_ROOT (or the results CSV)?"
        )

    sigmas = sigma_table(table)
    args.table.parent.mkdir(parents=True, exist_ok=True)
    sigmas.to_csv(args.table, index=False)

    print()
    print(sigmas.to_string(index=False))

    by_arm = per_arm_sigma(sigmas)
    if not by_arm:
        raise SystemExit(
            "no group has 2+ replicates, so there is no floor to report. Sigma is "
            "undefined here, NOT zero."
        )

    print("\n--- sigma by arm (pAct) ---")
    for arm, value in sorted(by_arm.items()):
        print(f"{arm:14s} {value:.3f}   flat threshold 2s = {2 * value:.3f}")

    thin = sigmas[sigmas.n_replicates < MIN_TRUSTWORTHY_REPLICATES]
    if len(thin):
        print(
            f"\nWARNING: {len(thin)} group(s) have under {MIN_TRUSTWORTHY_REPLICATES} "
            "replicates. Those sigmas are too thin to set a threshold from."
        )

    if {"substituted", "native"} <= set(by_arm):
        gap = by_arm["native"] - by_arm["substituted"]
        print(f"\nnative - substituted = {gap:+.3f} pAct")
        print("  This is the unseeded reference conformer's own contribution.")
        # Read the gap against the larger arm's own sigma: a gap well inside it
        # is not a contribution at all, whatever its sign.
        scale = max(by_arm["native"], by_arm["substituted"])
        if gap > scale / 2:
            print(
                "  Re-embedding dominates the noise, so substituted inputs\n"
                "  are required for any paired comparison."
            )
        else:
            print(
                f"  That is inside the arms' own spread (max sigma {scale:.3f}),\n"
                "  so the unseeded conformer contributes nothing measurable and\n"
                "  pinning it is NOT required for a paired comparison."
            )
    else:
        print(
            f"\nonly one arm present ({', '.join(sorted(by_arm))}); the arm gap needs "
            "both."
        )

    print(f"\nwrote {args.table}")
    print(
        "\nCompare 2s against the effects being chased before spending GPU time on\n"
        "anything else. If they are the same size, the experiment cannot see them."
    )


if __name__ == "__main__":
    main()
