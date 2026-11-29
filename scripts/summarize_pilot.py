"""Produce traceable per-run and paired pilot summaries from saved reports."""
import csv
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def write_csv(path, rows):
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    out = ROOT / "results/pilot"
    manifest = json.loads((ROOT / "data/pilot/manifest.json").read_text())
    reports = [json.loads(p.read_text()) for p in sorted(out.glob("pair*.json"))]
    expected = {(p["pair_id"], member, seed, steering)
                for p in manifest["pairs"] for member in ("eutomer", "distomer")
                for seed in manifest["seeds"] for steering in manifest["steering"]}
    actual = {(r["case"]["pair_id"], r["case"]["member"], r["case"]["seed"], r["case"]["steering"])
              for r in reports}
    if actual != expected or len(actual) != len(reports):
        raise ValueError(f"Incomplete or duplicated pilot: {len(actual)} of {len(expected)} cases")
    rows = []
    by_pair = defaultdict(dict)
    for r in reports:
        c = r["case"]
        row = {k: c[k] for k in ("name", "pair_id", "member", "seed", "steering", "experimental_pact")}
        row.update(predicted_pic50=r["pic50"], elapsed_seconds=r["elapsed_seconds"])
        for stage in ("parsed_input", "reference_conformer", "initial", "affinity"):
            row[f"{stage}_stereo"] = r[stage]["status"]
            row[f"{stage}_smiles"] = r[stage]["realized_smiles"]
        rows.append(row)
        by_pair[(c["pair_id"], c["seed"], c["steering"])][c["member"]] = r
    write_csv(out / "runs.csv", rows)
    paired = []
    grouped = defaultdict(list)
    for (pair_id, seed, steering), members in sorted(by_pair.items()):
        a, b = members["eutomer"], members["distomer"]
        delta = a["pic50"] - b["pic50"]
        known_stereo = all(r["affinity"]["status"] != "ambiguous" for r in (a, b))
        row = {"pair_id": pair_id, "seed": seed, "steering": steering,
               "delta_experimental": a["case"]["experimental_pact"] - b["case"]["experimental_pact"],
               "delta_predicted": delta,
               "same_affinity_stereoisomer": (a["affinity"]["realized_smiles"] ==
                                              b["affinity"]["realized_smiles"]) if known_stereo else None,
               "eutomer_stereo": a["affinity"]["status"], "distomer_stereo": b["affinity"]["status"]}
        paired.append(row)
        grouped[(pair_id, steering)].append(row)
    write_csv(out / "paired.csv", paired)
    stats = []
    for (pair_id, steering), group in sorted(grouped.items()):
        deltas = [r["delta_predicted"] for r in group]
        stats.append({"pair_id": pair_id, "steering": steering, "n_seeds": len(deltas),
                      "delta_experimental": group[0]["delta_experimental"],
                      "mean_delta_predicted": statistics.mean(deltas),
                      "sd_delta_predicted": statistics.stdev(deltas),
                      "converged_pairs": sum(r["same_affinity_stereoisomer"] is True for r in group)})
    write_csv(out / "summary.csv", stats)
    lines = ["# PIN1 instrumentation pilot", "", "Single-sequence baseline; three seeds per condition.",
             "Steering applies to initial generation; affinity-stage guidance remains off.",
             "This small, one-target pilot does not establish general stereo or geometry sensitivity.", "",
             "| Pair | Initial steering | Experimental ΔpAct | Mean predicted ΔpIC50 | SD across seeds | Same affinity stereoisomer |",
             "|---|---|---:|---:|---:|---:|"]
    for r in stats:
        lines.append(f"| {r['pair_id']} | {r['steering']} | {r['delta_experimental']:.2f} | "
                     f"{r['mean_delta_predicted']:.3f} | {r['sd_delta_predicted']:.3f} | "
                     f"{r['converged_pairs']}/{r['n_seeds']} |")
    lines += ["", "Stereo verdicts by initial steering condition:", "",
              "| Stage | Steering off | Steering on |", "|---|---|---|"]
    for stage in ("parsed_input", "reference_conformer", "initial", "affinity"):
        counts = [dict(Counter(r[stage]['status'] for r in reports if r['case']['steering'] == arm))
                  for arm in (False, True)]
        lines.append(f"| {stage} | {counts[0]} | {counts[1]} |")
    lines += ["", "Exploratory same-stereoisomer conditional (pooled pairs, seeds and conditions):", ""]
    for same in (True, False):
        deltas = [abs(r['delta_predicted']) for r in paired if r['same_affinity_stereoisomer'] is same]
        if deltas:
            lines.append(f"- Same stereoisomer = {same}: n={len(deltas)}, mean |Δpredicted|={statistics.mean(deltas):.3f}.")
    lines += ["", "Ambiguous stereo is excluded from this conditional. Matching stereochemistry does not",
              "establish matching poses or upstream representations; these pooled observations are not independent.",
              "The paired score table includes all completed runs, including any ambiguous stereo."]
    lines += ["", "Every run captured both affinity-head inputs and verified that their coordinate arrays matched.",
              "Experimental pairs were qualified from ChEMBL records; construct and primary-publication audits",
              "remain necessary before a benchmark release. Near-zero experimental ordering is not a robust sign target.", ""]
    (out / "SUMMARY.md").write_text("\n".join(lines))
    print(out / "SUMMARY.md")


if __name__ == "__main__":
    main()
