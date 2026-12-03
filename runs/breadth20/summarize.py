"""Reproduce the breadth20 tables from completed predictions and report JSONs.

Run from the repository root with .venv/bin/python runs/breadth20/summarize.py.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "runs/breadth20"
RESULTS = ROOT / "results"
MIR = "delta_pic50_mirrored"
FAR = "delta_pic50_far"


def canonical(smiles):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, smiles
    return Chem.MolToSmiles(mol)


def fraction(n, total):
    return f"{n}/{total} ({100 * n / total:.1f}%)" if total else "0/0 (not estimable)"


def accuracy(frame):
    non_ties = frame[frame.delta_exp != 0]
    correct = (np.sign(non_ties.delta_pred) == np.sign(non_ties.delta_exp)).sum()
    return fraction(int(correct), len(non_ties))


def markdown_table(frame):
    # Avoid a dependency on tabulate for this standalone report.
    rows = [[str(x).replace("|", "\\|") for x in row] for row in frame.itertuples(index=False, name=None)]
    return "\n".join([
        "| " + " | ".join(frame.columns) + " |",
        "| " + " | ".join(["---"] * len(frame.columns)) + " |",
        *["| " + " | ".join(row) + " |" for row in rows],
    ])


def main():
    manifest = pd.read_csv(RUN / "manifest.csv")
    pairs = pd.read_csv(RUN / "pairs.csv")
    predictions = pd.read_csv(RESULTS / "breadth20.csv")
    assert len(manifest) == len(predictions) == 80
    assert set(manifest.run_name) == set(predictions.run_name)
    table = manifest.merge(predictions, on="run_name", validate="one_to_one")
    assert table.target_chembl_id.nunique() == 20
    assert table.groupby("pair_id").size().eq(4).all()
    assert np.isfinite(table[["pred_pic50", MIR, FAR]]).all().all()

    initial_smiles = []
    for row in table.itertuples():
        report = json.loads((RUN / "reports" / f"{row.run_name}.json").read_text())
        assert report["affinity_ensemble_coordinate_match"]
        assert report["affinity"]["status"] == row.realized_stereo
        assert report["initial"]["status"] == row.stereo_initial
        assert canonical(report["affinity"]["realized_smiles"]) == canonical(row.realized_smiles)
        assert np.isclose(report["pic50"], row.pred_pic50)
        calls = report["mirror_probe"]["calls"]
        assert len(calls) == 2
        for key, pred in [(MIR, "pred_mirrored"), (FAR, "pred_far")]:
            expected = np.mean([1.03525938 * (c["pred_orig"] - c[pred]) for c in calls])
            assert np.isclose(expected, getattr(row, key), atol=1e-8)
        initial_smiles.append(canonical(report["initial"]["realized_smiles"]))
    table["initial_smiles"] = initial_smiles
    table["realized_smiles"] = table.realized_smiles.map(canonical)
    table["checkpoint_agreement"] = table.initial_smiles == table.realized_smiles

    replicate_rows = []
    for (pair_id, replicate), g in table.groupby(["pair_id", "replicate"], sort=False):
        assert set(g.arm_id) == {"a_native", "b_native"}
        a = g[g.arm_id == "a_native"].iloc[0]
        b = g[g.arm_id == "b_native"].iloc[0]
        assert a.boltz_seed == b.boltz_seed
        known = a.realized_stereo in ("correct", "flipped") and b.realized_stereo in ("correct", "flipped")
        state = "unresolved" if not known else ("void" if a.realized_smiles == b.realized_smiles else "valid")
        replicate_rows.append(dict(pair_id=pair_id, target_chembl_id=a.target_chembl_id,
            group=a.group, replicate=replicate, delta_exp=a.delta_pact,
            delta_pred=a.pred_pic50-b.pred_pic50, stereo_pair=state,
            both_correct=a.realized_stereo == b.realized_stereo == "correct",
            both_flipped=a.realized_stereo == b.realized_stereo == "flipped"))
    replicates = pd.DataFrame(replicate_rows)
    assert len(replicates) == 40
    output = []
    for pair in pairs.itertuples():
        g = table[table.pair_id == pair.pair_id]
        r = replicates[replicates.pair_id == pair.pair_id].sort_values("replicate")
        output.append(dict(pair_id=pair.pair_id, target_chembl_id=pair.target_chembl_id,
            target_name=pair.target_name, group=pair.group, delta_exp=pair.delta_pact,
            delta_pred=r.delta_pred.mean(), delta_pred_r0=r.delta_pred.iloc[0],
            delta_pred_r1=r.delta_pred.iloc[1], void=int((r.stereo_pair=="void").sum()),
            valid=int((r.stereo_pair=="valid").sum()), unresolved=int((r.stereo_pair=="unresolved").sum()),
            flipped=int((g.realized_stereo=="flipped").sum()),
            checkpoint_agreement=int(g.checkpoint_agreement.sum()),
            mirror_mean_abs=g[MIR].abs().mean(), mirror_mean=g[MIR].mean(),
            mirror_min=g[MIR].min(), mirror_max=g[MIR].max(),
            far_mean_abs=g[FAR].abs().mean(), far_mean=g[FAR].mean(),
            far_min=g[FAR].min(), far_max=g[FAR].max(),
            mirror_all_under_01=bool(g[MIR].abs().lt(.1).all()),
            far_any_positive=bool(g[FAR].gt(0).any()), far_all_positive=bool(g[FAR].gt(0).all())))
    targets = pd.DataFrame(output)
    targets.to_csv(RESULTS / "breadth20_targets.csv", index=False)
    replicates.to_csv(RESULTS / "breadth20_replicate_pairs.csv", index=False)
    table.to_csv(RESULTS / "breadth20_verified_runs.csv", index=False)

    native = pd.DataFrame({"Target": targets.target_chembl_id, "Name": targets.target_name,
        "Group": targets.group, "Δexp": targets.delta_exp.map(lambda x:f"{x:.4f}"),
        "Δpred r0": targets.delta_pred_r0.map(lambda x:f"{x:+.4f}"),
        "Δpred r1": targets.delta_pred_r1.map(lambda x:f"{x:+.4f}"),
        "Mean Δpred": targets.delta_pred.map(lambda x:f"{x:+.4f}"),
        "Void / valid / unresolved": targets.apply(lambda r:f"{r.void} / {r.valid} / {r.unresolved}",axis=1)})
    probes = pd.DataFrame({"Target": targets.target_chembl_id,
        "Mean abs mirror": targets.mirror_mean_abs.map(lambda x:f"{x:.4f}"),
        "Mirror signed range": targets.apply(lambda r:f"[{r.mirror_min:+.4f}, {r.mirror_max:+.4f}]",axis=1),
        "Mean abs far": targets.far_mean_abs.map(lambda x:f"{x:.4f}"),
        "Mean signed far": targets.far_mean.map(lambda x:f"{x:+.4f}"),
        "Far signed range": targets.apply(lambda r:f"[{r.far_min:+.4f}, {r.far_max:+.4f}]",axis=1)})
    states = replicates.stereo_pair.value_counts()
    lines = ["# Breadth20: native benchmark and frozen-representation coordinate probes", "",
        "Completed: 80/80 runs; 20 distinct targets and protein sequences; one enantiomer pair per target; two arms × two paired seeds (1000, 1001).", "",
        f"The coordinate probes produced small score changes in this selected benchmark: mean absolute reflection Δ = {table[MIR].abs().mean():.4f} pIC50 and mean absolute translation Δ = {table[FAR].abs().mean():.4f} pIC50. All {int(table[MIR].abs().lt(.1).sum())}/80 reflection effects were below 0.1 pIC50. Diffusion collapsed {states.get('void',0)}/40 paired-seed comparisons onto the same stereoisomer. Together, these observations support weak direct sensitivity to the tested coordinate interventions with upstream representations fixed; they do not establish complete geometry blindness or correct stereoselectivity.", "",
        "## Selection and execution", "",
        "Source: `data/pairs/pilot.csv`. Required a known sequence of at most 700 residues, `within_recommended_atoms == True`, and `suspicious_cutoff == False`. Selected 9 tail, 8 near-zero, and 3 middle targets: only three middle targets passed the filters. All five previous targets and both other locally cached targets were prioritized. This is a stratified convenience sample, not a random sample of ChEMBL.", "",
        "All four inputs per target used the same cached MSA. Native SMILES inputs, steering off, pinned Boltz commit `b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`, mirror probe enabled, and up to four A100-40GB containers. Each run evaluates original, reflected, and +20 Å ligand coordinates for both affinity ensemble members. Protein coordinates and upstream representations remain fixed within each probe.", "",
        "## ChEMBL native benchmark", "",
        f"- Checkpoint 3 full-flip rate: **{fraction(int((table.realized_stereo=='flipped').sum()),80)}**. Status counts: {table.realized_stereo.value_counts().to_dict()}.",
        f"- Checkpoint 2 vs. 3 exact stereoisomer agreement: **{fraction(int(table.checkpoint_agreement.sum()),80)}**, using canonical realized isomeric SMILES. Verdict-label agreement: {fraction(int((table.stereo_initial==table.realized_stereo).sum()),80)}.",
        f"- Of 40 paired-seed comparisons: **{states.get('void',0)} void/collapsed**, **{states.get('valid',0)} valid/distinct**, **{states.get('unresolved',0)} unresolved**. Distinct pairs include {int(replicates.both_correct.sum())} with both requested configurations correct and {int(replicates.both_flipped.sum())} with both configurations reversed.",
        f"- Sign accuracy using each target's mean Δpred: **{accuracy(targets)}**; experimental ties excluded ({int((targets.delta_exp==0).sum())} targets). Replicate-level accuracy: {accuracy(replicates)}.",
        f"- Tail-target sign accuracy: **{accuracy(targets[targets.group=='tail'])}**. Middle: {accuracy(targets[targets.group=='middle'])}. Near-zero, excluding exact ties: {accuracy(targets[targets.group=='near_zero'])}.",
        f"- Sign accuracy within distinct/valid replicate-pairs: {accuracy(replicates[replicates.stereo_pair=='valid'])}; within collapsed/void replicate-pairs: {accuracy(replicates[replicates.stereo_pair=='void'])}.", "",
        "Δpred = predicted pIC50(eutomer input) − predicted pIC50(distomer input). Δexp = experimental pAct(eutomer) − pAct(distomer). Positive Δpred matches experimental ordering when Δexp > 0; a predicted tie is not counted as correct. Near-zero experimental ordering is a weak benchmark. 'Void' means the two runs realized the same stereoisomer, not identical poses. 'Valid' means distinct resolved stereoisomers, not guaranteed correct stereoisomer assignment or physically valid binding geometry. Native sign accuracy remains descriptive when diffusion collapses or swaps the configurations.", "", markdown_table(native), "",
        "## x_pred mirror and +20 Å probes", "",
        "Deltas are perturbed minus original pIC50; positive means stronger predicted affinity. Raw head differences are multiplied by the pinned calibration coefficient 1.03525938 and averaged over both ensemble members. Molecular-weight and bias terms cancel. Each per-target mean uses all four runs.", ""]
    for label,key in [("Reflection",MIR),("+20 Å translation",FAR)]:
        x=table[key]
        lines.append(f"- {label}: overall mean absolute Δ **{x.abs().mean():.4f}**, median absolute Δ {x.abs().median():.4f}, mean signed Δ {x.mean():+.4f}; signed range **[{x.min():+.4f}, {x.max():+.4f}]** pIC50. Positive: {int((x>0).sum())}/80; negative: {int((x<0).sum())}/80.")
    lines += [f"- Targets with **mean absolute mirror Δ < 0.1**: **{int((targets.mirror_mean_abs<.1).sum())}/20**. Stricter criterion, all four runs below 0.1: **{int(targets.mirror_all_under_01.sum())}/20**. Individual runs below 0.1: {int(table[MIR].abs().lt(.1).sum())}/80.",
        f"- Targets with **positive mean signed +20 Å Δ**: **{int((targets.far_mean>0).sum())}/20**. Any positive run: {int(targets.far_any_positive.sum())}/20; all four runs positive: {int(targets.far_all_positive.sum())}/20.", "", markdown_table(probes), "",
        "## Interpretation limits", "",
        "Nonzero mirror deltas establish a score response to the coordinate intervention, not correct biological stereoselectivity. Reflection changes protein–ligand contacts and can introduce clashes. A +20 Å x-translation is a displacement control; it is not guaranteed to remove every contact with the protein. Neither perturbation relaxes or redocks the ligand. Fixed upstream representations can retain information about the original complex. These results describe the direct coordinate pathway under that constraint and cannot establish whole-model geometry blindness.", "",
        "Two seeds per arm provide limited precision; 80 runs are not 80 independent targets. The 0.1 pIC50 threshold is descriptive, not a significance test. No identical-coordinate repeat control was run to measure numerical repeatability. Canonical stereoisomer identity does not establish matching conformations or protein contacts. Experimental measurements may span activity types and are not all directly calibrated IC50 values.", "",
        "## Reproducibility", "",
        "- [Modal batch](https://modal.com/apps/rishabh12ranjan/main/ap-AdJIN9moKvxjWAinQaCd3J): launched detached with four containers; local default restored to one afterward.",
        "- Selection: `runs/breadth20/pairs.csv`, `runs/breadth20/selection.json`.",
        "- Inputs and paired seeds: `runs/breadth20/manifest.csv`.",
        "- Raw predictions: `results/breadth20.csv`; remote per-run reports downloaded to `runs/breadth20/reports/`.",
        "- Audited run table: `results/breadth20_verified_runs.csv`; paired-seed table: `results/breadth20_replicate_pairs.csv`; target table: `results/breadth20_targets.csv`.",
        "- Regenerate: `.venv/bin/python runs/breadth20/summarize.py`.", ""]
    destination = RESULTS / "breadth20_SUMMARY.md"
    destination.write_text("\n".join(lines))
    print(destination)
    print('Checkpoint statuses:',table.realized_stereo.value_counts().to_dict())
    print('Pair states:',states.to_dict())
    print('Target sign accuracy:',accuracy(targets))
    print('Mean absolute probes:',table[[MIR,FAR]].abs().mean().to_dict())


if __name__ == "__main__":
    main()
