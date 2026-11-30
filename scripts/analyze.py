"""Collect a Boltz-2 run into the pilot table and the summary metrics.

Produces the chain the project is after, one row per pair per replicate:

    requested stereo -> reference conformer -> realized pose stereo
    -> predicted affinity -> experimental affinity

Checkpoint 3 (the affinity-stage geometry) is absent by construction: Boltz
never writes it. See the README's finding 2.

The `--synthetic` mode fabricates outputs under an explicit hypothesis so the
whole path can be exercised without a GPU. That is not a toy: it is a power
check. If the analysis cannot separate `conformer` from `smiles` on fabricated
data where the answer is known, it will not separate them on real data either,
and that is worth finding out before spending GPU hours.
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

import pandas as pd

from rdkit import Chem

from stereobench.boltz_io import find_structure_cif, read_affinity_pic50
from stereobench.conformer import named_template
from stereobench.metrics import Pair, noise_sigma, summarize
from stereobench.stereo import mol_from_3d
from stereobench.structure import ligand_from_cif, verify_prediction

SYNTHETIC_MODES = ("flat", "conformer", "smiles", "noise_only")


def synthesize(manifest: pd.DataFrame, mode: str, sigma: float, seed: int) -> dict:
    """Fabricate one affinity per run under a stated hypothesis.

    - flat        : the head ignores stereochemistry entirely
    - conformer   : the head follows the reference conformer's handedness
    - smiles      : the head follows the molecular graph
    - noise_only  : no signal at all, only the noise floor
    """
    rng = random.Random(seed)
    out = {}
    for row in manifest.itertuples():
        base = 1.0
        if mode == "conformer":
            base += 0.8 if row.conformer_source == "a" else -0.8
        elif mode == "smiles":
            base += 0.8 if row.graph_source == "a" else -0.8
        elif mode == "flat":
            base += 0.05 * (1 if row.graph_source == "a" else -1)
        out[row.run_name] = base + rng.gauss(0.0, sigma)
    return out


def load_predictions(manifest: pd.DataFrame, out_dir: Path) -> dict:
    """Read affinity_<name>.json for every run that produced one.

    `out_dir` is the run script's OUT_ROOT. Boltz nests `boltz_results_<stem>`
    inside each `--out_dir`, so the lookup goes through
    `boltz_io.read_affinity_pic50` rather than assuming one fixed layout.
    """
    predictions = {}
    for row in manifest.itertuples():
        pic50 = read_affinity_pic50(out_dir, row.run_name)
        if pic50 is not None:
            predictions[row.run_name] = pic50
    return predictions


def load_stereo(manifest: pd.DataFrame, out_root: Path) -> pd.DataFrame:
    """Read back what Boltz actually built, per run.

    Adds two columns, and the project needs both:

      realized_stereo   the requested-vs-realized verdict, which says whether
                        this member came out as asked;
      realized_smiles   canonical isomeric SMILES of the built stereoisomer,
                        which is what `Pair.same_realized_stereochemistry`
                        compares. The verdicts cannot stand in for it -- two
                        `correct` members of an enantiomeric pair are mirror
                        images, not a match.

    A run with no structure on disk, or one whose ligand cannot be recovered
    from it, is left `ambiguous` with an empty SMILES so that it is excluded
    rather than scored. Reading stereochemistry back is best-effort by nature:
    the CIF is a prediction, not an input.

    The template comes from `conformer.named_template`, not from
    `Chem.MolFromSmiles`. `ligand_from_cif` joins template atoms onto the CIF
    by Boltz's atom names, and a bare `MolFromSmiles` mol carries none, so it
    raises for every run and the `ambiguous` fallback below swallows it. That
    failure is indistinguishable in the output from a run whose structure was
    genuinely unreadable, which is why it has to be ruled out here.
    """
    verdicts, smiles_out = [], []
    for row in manifest.itertuples():
        verdict, realized = "ambiguous", ""
        cif = find_structure_cif(out_root, row.run_name)
        if cif is not None and isinstance(row.smiles, str):
            try:
                template = named_template(row.smiles)
                verdict = verify_prediction(cif, template).status
                realized = Chem.MolToSmiles(
                    mol_from_3d(ligand_from_cif(cif, template))
                )
            except (ValueError, RuntimeError):
                verdict, realized = "ambiguous", ""
        verdicts.append(verdict)
        smiles_out.append(realized)

    table = manifest.copy()
    table["realized_stereo"] = verdicts
    table["realized_smiles"] = smiles_out
    return table


def build_pairs(table: pd.DataFrame) -> list[Pair]:
    """One `metrics.Pair` per (pair_id, replicate), eutomer vs distomer.

    Within a replicate the two members are the two NATIVE arms -- that is the
    chemistry comparison. The crossed arms are the mechanistic control and are
    analysed separately by `crossover_effect`.
    """
    pairs = []
    for (pair_id, replicate), group in table.groupby(["pair_id", "replicate"]):
        native = group[~group.is_crossed]
        by_source = {r.graph_source: r for r in native.itertuples()}
        if set(by_source) != {"a", "b"}:
            continue
        a, b = by_source["a"], by_source["b"]
        pairs.append(
            Pair(
                pair_id=f"{pair_id}__r{replicate}",
                exp_eutomer=a.eutomer_pact,
                exp_distomer=a.distomer_pact,
                pred_eutomer=a.pred_pic50,
                pred_distomer=b.pred_pic50,
                stereo_eutomer=getattr(a, "realized_stereo", "ambiguous"),
                stereo_distomer=getattr(b, "realized_stereo", "ambiguous"),
                realized_eutomer=getattr(a, "realized_smiles", ""),
                realized_distomer=getattr(b, "realized_smiles", ""),
                conformer_eutomer=a.conformer_source,
                conformer_distomer=b.conformer_source,
            )
        )
    return pairs


def crossover_effect(table: pd.DataFrame) -> dict:
    """Which input does the affinity follow -- the graph or the conformer?

    Holds one channel fixed and varies the other, which is the only way to
    attribute a response. Reported as mean |delta| in pAct units, directly
    comparable to the noise floor.
    """
    rows = []
    for pair_id, group in table.groupby("pair_id"):
        by_arm = group.groupby("arm_id").pred_pic50.mean().to_dict()
        if not {"a_native", "a_crossed", "b_native", "b_crossed"} <= set(by_arm):
            continue
        rows.append(
            {
                "pair_id": pair_id,
                # Same graph, conformer flipped.
                "conformer_effect_a": by_arm["a_crossed"] - by_arm["a_native"],
                "conformer_effect_b": by_arm["b_crossed"] - by_arm["b_native"],
                # Same conformer, graph flipped -- the graph channel. Two such
                # comparisons exist, one on each conformer, and both are taken:
                # the conformer channel is already averaged over its two, so
                # using one here would compare a two-sample mean against a
                # one-sample one and bias the verdict by construction.
                # Both are oriented graph a - graph b.
                #   on conformer b: a_crossed and b_native share coordinates
                #   on conformer a: a_native and b_crossed share coordinates
                "graph_effect_on_b": by_arm["a_crossed"] - by_arm["b_native"],
                "graph_effect_on_a": by_arm["a_native"] - by_arm["b_crossed"],
            }
        )
    if not rows:
        return {"n_pairs": 0}

    effects = pd.DataFrame(rows)
    conformer = pd.concat(
        [effects.conformer_effect_a, effects.conformer_effect_b]
    ).abs()
    graph = pd.concat([effects.graph_effect_on_a, effects.graph_effect_on_b]).abs()
    return {
        "n_pairs": len(effects),
        "mean_abs_conformer_effect": float(conformer.mean()),
        "mean_abs_graph_effect": float(graph.mean()),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", default="runs/pilot/manifest.csv", type=Path)
    ap.add_argument("--out-dir", default="runs/pilot/out", type=Path)
    ap.add_argument("--table", default="runs/pilot/pilot_table.csv", type=Path)
    ap.add_argument(
        "--predictions",
        type=Path,
        default=None,
        help="results CSV from modal_mechanistic.py, instead of --out-dir",
    )
    ap.add_argument("--synthetic", choices=SYNTHETIC_MODES)
    ap.add_argument("--synthetic-sigma", type=float, default=0.15)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    manifest = pd.read_csv(args.manifest)

    if args.synthetic:
        print(f"SYNTHETIC DATA, hypothesis = {args.synthetic!r}. Not a result.\n")
        predictions = synthesize(
            manifest, args.synthetic, args.synthetic_sigma, args.seed
        )
        # No structures exist, so stereochemistry stays unread and every pair
        # is excluded from the paired metrics. The crossover arm below does not
        # depend on it, and that is what the synthetic modes exercise.
        manifest = manifest.assign(realized_stereo="ambiguous", realized_smiles="")
    elif args.predictions:
        # A Modal run already carries Checkpoint 3 verdicts, read off the
        # coordinates the affinity head was handed. Those are strictly better
        # than re-reading the CIF, which is only the ranked structure.
        results = pd.read_csv(args.predictions).set_index("run_name")
        predictions = results.pred_pic50.to_dict()
        for column, default in (("realized_stereo", "ambiguous"), ("realized_smiles", "")):
            mapped = manifest.run_name.map(results[column]) if column in results else None
            manifest = manifest.assign(
                **{column: default if mapped is None else mapped.fillna(default)}
            )
        read = int((manifest.realized_stereo != "ambiguous").sum())
        print(f"checkpoint 3 verdicts : {read} of {len(manifest)}")
    else:
        predictions = load_predictions(manifest, args.out_dir)
        manifest = load_stereo(manifest, args.out_dir)
        read = int((manifest.realized_stereo != "ambiguous").sum())
        print(f"structures read back  : {read} of {len(manifest)}")

    table = manifest.copy()
    table["pred_pic50"] = table.run_name.map(predictions)
    missing = table.pred_pic50.isna().sum()
    table = table.dropna(subset=["pred_pic50"])
    print(f"runs with a prediction: {len(table)} (missing {missing})")
    if table.empty:
        print("nothing to analyse")
        return

    args.table.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.table, index=False)

    # The noise floor, measured from replicates of identical inputs. Every
    # threshold below is derived from it rather than chosen.
    sigmas = [
        noise_sigma(list(group.pred_pic50))
        for _, group in table.groupby(["pair_id", "arm_id"])
        if len(group) >= 2
    ]
    if not sigmas:
        raise SystemExit(
            "no input group has 2+ replicates, so there is no noise floor. Sigma is "
            "undefined here, NOT zero: a zero floor would make every difference "
            "below read as significant. Run with --replicates > 1, or measure the "
            "floor first with scripts/build_noise_floor.py + read_noise_floor.py."
        )
    sigma = float(pd.Series(sigmas).mean())
    threshold = 2 * sigma

    print(f"\nnoise floor sigma : {sigma:.3f} pAct  (from {len(sigmas)} input groups)")
    print(f"flat threshold 2s : {threshold:.3f}")

    pairs = build_pairs(table)
    if pairs:
        print("\n--- paired metrics (native arms) ---")
        for key, value in summarize(pairs, threshold).items():
            print(f"{key:35s} {value}")

    print("\n--- crossover: which input drives affinity? ---")
    effect = crossover_effect(table)
    for key, value in effect.items():
        print(f"{key:35s} {value}")

    if effect.get("n_pairs"):
        conformer_effect = effect["mean_abs_conformer_effect"]
        graph_effect = effect["mean_abs_graph_effect"]
        print("\nreading:")
        if max(conformer_effect, graph_effect) < threshold:
            print("  Neither channel moves affinity beyond the noise floor.")
            print("  Stereochemistry has no route to the head except the pose,")
            print("  and the original key conditional is clean as written.")
        elif conformer_effect > graph_effect:
            print("  Affinity tracks the REFERENCE CONFORMER more than the graph.")
            print("  The key conditional is confounded; conformers must be held")
            print("  fixed in every paired comparison.")
        else:
            print("  Affinity tracks the MOLECULAR GRAPH more than the conformer.")
            print("  Something downstream of ref_pos carries stereochemistry.")

    print(f"\nwrote {args.table}")


if __name__ == "__main__":
    main()
