"""Collect a Boltz-2 run into the pilot table and the summary metrics.

Produces the chain the project is after, one row per pair per replicate:

    requested stereo -> reference conformer -> realized pose stereo
    -> predicted affinity -> experimental affinity

Checkpoint 3 (the affinity-stage geometry) is reached by `capture.verify_run`,
which hooks `AffinityModule.forward` and records the coordinates the head is
actually handed. Boltz still never writes them, so `--out-dir` runs fall back
to re-reading the output CIF -- that is Checkpoint 2, a near-miss. Prefer
`--predictions`, whose verdicts come from the capture. The distinction is not
academic: on the noise floor the two agreed on only 27 of 48 runs.

The `--synthetic` mode fabricates outputs under an explicit hypothesis so the
whole path can be exercised without a GPU. That is not a toy: it is a power
check. If the analysis cannot separate `conformer` from `smiles` on fabricated
data where the answer is known, it will not separate them on real data either,
and that is worth finding out before spending GPU hours.
"""

from __future__ import annotations

import argparse
import json
import math
import random
from collections import Counter
from pathlib import Path

import pandas as pd

from rdkit import Chem

from stereobench.boltz_io import find_structure_cif, read_affinity_pic50
from stereobench.conformer import named_template
from stereobench.metrics import (
    Pair,
    gate_by_pair,
    noise_sigma,
    pooled_sigma,
    summarize,
)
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
                # Unsuffixed, so per-pair gating can pool this pair's replicates.
                chemistry_id=str(pair_id),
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


def null_modal_share(n_runs: int) -> float:
    """Expected modal share when each run inverts independently, fair coin.

    The baseline a reader reaches for is 0.5, and it is wrong. `modal_share` is
    a maximum over the two counts, so it is biased above 0.5 even when there is
    no preference whatever: at 12 runs a fair coin averages 0.61. Scoring the
    observed share against 0.5 therefore reads ordinary sampling noise as
    convergence, and the margin it invents is roughly the size of the real
    effect -- which is how this measure would have produced a confident wrong
    answer rather than a quiet one.

    Exact rather than simulated, so the number does not move between runs.
    """
    if n_runs <= 0:
        return float("nan")
    total = 2**n_runs
    return (
        sum(math.comb(n_runs, k) * max(k, n_runs - k) for k in range(n_runs + 1))
        / total
        / n_runs
    )


def isomer_convergence(table: pd.DataFrame) -> pd.DataFrame:
    """Per pair: how many distinct stereoisomers Boltz actually built.

    The per-member `realized_stereo` verdict says whether one run matched its
    own request. It cannot distinguish the two ways a pair fails, and they call
    for different conclusions:

      * independent inversion -- each run flips with some probability, so the
        realized isomers scatter and a pair's runs split near evenly;
      * convergence -- the model has a preferred isomer for the scaffold and
        builds it whatever was requested, so a pair's runs pile onto one
        molecule and the requested configuration barely participates.

    Both show up as "flipped about half the time" when verdicts are pooled
    across runs, which is how the first reading of this data was written. They
    are told apart by counting distinct realized molecules per pair, which is
    what this does. A modal share near 1.0 is convergence; near 0.5 is scatter.

    Native arms only. A crossed arm is given a reflected reference conformer on
    purpose, so including it would mix a deliberate manipulation into a measure
    of the model's own behaviour.

    Runs whose structure could not be read back are counted and excluded rather
    than dropped silently: they would otherwise shrink the denominator and push
    the modal share up, manufacturing convergence out of missing data.
    """
    rows = []
    native = table[~table.is_crossed] if "is_crossed" in table else table
    for pair_id, group in native.groupby("pair_id"):
        realized = group.get("realized_smiles", pd.Series(dtype=str))
        readable = [s for s in realized if isinstance(s, str) and s]
        unreadable = len(group) - len(readable)
        counts = Counter(readable)
        modal = max(counts.values()) if counts else 0
        rows.append(
            {
                "pair_id": pair_id,
                "n_runs": len(group),
                "n_unreadable": unreadable,
                "n_distinct_isomers": len(counts),
                "n_modal": modal,
                # Share of READABLE runs that built the single most common
                # isomer. 1.0 means every run agreed regardless of request.
                "modal_share": modal / len(readable) if readable else float("nan"),
                # What a fair coin would average at this many runs. Not
                # 0.5: see null_modal_share.
                "modal_share_null": null_modal_share(len(readable)),
            }
        )
    return pd.DataFrame(rows)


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
        # DEGENERACY. For a pair with ONE stereocentre -- which is every pair
        # in pilot.csv -- the two members are enantiomers, so reflecting member
        # a's conformer reproduces member b's conformer exactly. `a_crossed`
        # and `b_native` then carry identical coordinates and are the SAME
        # model input; so are `a_native` and `b_crossed`. The graph comparison
        # below is a tautology for such a pair, zero by construction rather
        # than by measurement, and reporting it as "no graph effect" would
        # claim a mechanistic result from a definitional identity.
        #
        # Detected on the predictions rather than the chemistry: identical
        # inputs give bit-identical outputs, and the manifest does not carry a
        # stereocentre count. Separating the two channels needs diastereomers,
        # where a reflection is not the other member; more enantiomer pairs
        # cannot fix it.
        per_replicate = group.pivot_table(
            index="replicate", columns="arm_id", values="pred_pic50"
        )
        degenerate = bool(
            per_replicate["a_crossed"].equals(per_replicate["b_native"])
            and per_replicate["a_native"].equals(per_replicate["b_crossed"])
        )
        rows.append(
            {
                "pair_id": pair_id,
                "graph_comparison_degenerate": degenerate,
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
        # How many pairs' graph comparison is zero by construction. Where this
        # equals n_pairs the graph channel was not measured at all.
        "n_graph_comparison_degenerate": int(effects.graph_comparison_degenerate.sum()),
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
    # threshold below is derived from it rather than chosen. Kept per pair as
    # well as pooled: the measured floor varies by more than 10x between
    # ligands, so the pooled number is an average over targets that behave
    # nothing alike and masks the quiet ones.
    sigma_by_arm = {
        key: noise_sigma(list(group.pred_pic50))
        for key, group in table.groupby(["pair_id", "arm_id"])
        if len(group) >= 2
    }
    if not sigma_by_arm:
        raise SystemExit(
            "no input group has 2+ replicates, so there is no noise floor. Sigma is "
            "undefined here, NOT zero: a zero floor would make every difference "
            "below read as significant. Run with --replicates > 1, or measure the "
            "floor first with scripts/build_noise_floor.py + read_noise_floor.py."
        )
    sigma_by_pair: dict[str, list[float]] = {}
    for (pair_id, _arm), value in sigma_by_arm.items():
        sigma_by_pair.setdefault(str(pair_id), []).append(value)
    sigma_by_pair = {k: pooled_sigma(v) for k, v in sigma_by_pair.items()}

    sigma = pooled_sigma(list(sigma_by_arm.values()))
    threshold = 2 * sigma

    print(f"\nnoise floor sigma : {sigma:.3f} pAct  (from {len(sigma_by_arm)} input groups)")
    print(f"flat threshold 2s : {threshold:.3f}  (single run)")

    pairs = build_pairs(table)
    if pairs:
        print("\n--- paired metrics, pooled floor (native arms) ---")
        for key, value in summarize(pairs, threshold).items():
            print(f"{key:35s} {value}")

    gates = gate_by_pair(pairs, sigma_by_pair) if pairs else []
    if gates:
        print("\n--- per-pair gating: each pair against its OWN noise ---")
        print(
            f"{'pair':46s} {'n':>2s} {'sigma':>6s} {'thresh':>7s} "
            f"{'d_pred':>7s} {'d_exp':>7s}  verdict"
        )
        for gate in gates:
            if not gate.resolved:
                verdict = "within noise"
            elif gate.sign_correct is None:
                verdict = "resolved, experiment flat"
            else:
                verdict = "resolved, sign " + ("MATCHES" if gate.sign_correct else "WRONG")
            print(
                f"{gate.chemistry_id[:46]:46s} {gate.n_replicates:2d} "
                f"{gate.sigma:6.3f} {gate.threshold:7.3f} "
                f"{gate.delta_pred:+7.3f} {gate.delta_exp:+7.3f}  {verdict}"
            )

        resolved = [g for g in gates if g.resolved]
        signed = [g for g in resolved if g.sign_correct is not None]
        print(f"\nresolved above own noise : {len(resolved)} of {len(gates)}")
        if signed:
            hits = sum(1 for g in signed if g.sign_correct)
            print(f"sign accuracy (resolved) : {hits}/{len(signed)}")
        else:
            print("sign accuracy (resolved) : undefined, no resolved pair has a "
                  "non-zero experimental delta")
        # A pooled gate would have judged these against the pooled threshold.
        # Printing the disagreement is the point of keeping both views.
        differs = [g for g in gates if g.resolved != (abs(g.delta_pred) > threshold)]
        if differs:
            print(
                f"\n{len(differs)} pair(s) are called differently by the two gates "
                "-- their own floor disagrees with the pooled one:"
            )
            for gate in differs:
                side = "only per-pair" if gate.resolved else "only pooled"
                print(
                    f"  {gate.chemistry_id[:46]:46s} {side:14s} "
                    f"own {gate.threshold:.3f} vs pooled {threshold:.3f}"
                )

        gate_path = args.table.with_name(args.table.stem + "_pair_gates.csv")
        pd.DataFrame(
            [
                {
                    "chemistry_id": g.chemistry_id,
                    "n_replicates": g.n_replicates,
                    "sigma": g.sigma,
                    "threshold": g.threshold,
                    "delta_pred": g.delta_pred,
                    "delta_exp": g.delta_exp,
                    "resolved": g.resolved,
                    "sign_correct": g.sign_correct,
                }
                for g in gates
            ]
        ).to_csv(gate_path, index=False)
        print(f"\nwrote {gate_path}")

    convergence = isomer_convergence(table)
    if not convergence.empty and convergence.n_modal.sum():
        print("\n--- which stereoisomer did Boltz actually build? ---")
        print(
            "Native arms only. A pair requests two different molecules, so "
            "distinct=1\nmeans every run built one isomer whatever was asked "
            "for."
        )
        for row in convergence.itertuples():
            flag = "  <- total convergence" if row.n_distinct_isomers == 1 else ""
            unread = f" unreadable={row.n_unreadable}" if row.n_unreadable else ""
            print(
                f"  {str(row.pair_id)[:40]:42s} runs={row.n_runs:3d} "
                f"distinct={row.n_distinct_isomers} "
                f"modal={row.modal_share:.0%}{unread}{flag}"
            )
        pooled = convergence.modal_share.mean()
        null = convergence.modal_share_null.mean()
        print(f"\n  mean modal share {pooled:.0%} against a null of {null:.0%}")
        print(
            "  The null is NOT 50%. Modal share is a maximum over two counts,\n"
            "  so independent fair-coin inversion already averages well above\n"
            "  half at these run counts; scoring against 50% would read\n"
            "  sampling noise as a preference."
        )
        if pooled > null:
            print(
                "  Above the null means the model prefers one isomer per\n"
                "  scaffold and the requested configuration has little\n"
                "  influence -- which is why paired comparisons so often end up\n"
                "  comparing a molecule with itself."
            )

    print("\n--- crossover: which input drives affinity? ---")
    effect = crossover_effect(table)
    for key, value in effect.items():
        print(f"{key:35s} {value}")

    if effect.get("n_pairs"):
        conformer_effect = effect["mean_abs_conformer_effect"]
        graph_effect = effect["mean_abs_graph_effect"]
        degenerate = effect.get("n_graph_comparison_degenerate", 0)
        print("\nreading:")
        if degenerate:
            print(f"  {degenerate} of {effect['n_pairs']} pair(s) have a DEGENERATE graph")
            print("  comparison: reflecting one member's conformer reproduces the")
            print("  other member exactly, so the two arms are the same model input")
            print("  and their difference is zero by construction. For those pairs")
            print("  the graph channel was NOT measured, and the figure above is a")
            print("  tautology rather than a result. Separating the channels needs")
            print("  diastereomers; more enantiomer pairs cannot do it.")
            print("  What the identical predictions DO show: declared graph")
            print("  stereochemistry has no effect on the score once coordinates")
            print("  are fixed -- the two inputs differ only in their CIP labels")
            print("  and the predictions agree bit for bit.")
        if degenerate == effect["n_pairs"]:
            pass
        elif max(conformer_effect, graph_effect) < threshold:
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
