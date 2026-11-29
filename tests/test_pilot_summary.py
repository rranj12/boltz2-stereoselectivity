import csv
import json

import pytest

from scripts import summarize_pilot


@pytest.fixture
def pilot(tmp_path, monkeypatch):
    monkeypatch.setattr(summarize_pilot, "ROOT", tmp_path)
    data = tmp_path / "data/pilot"
    data.mkdir(parents=True)
    manifest = {"pairs": [{"pair_id": "test"}], "seeds": [11, 29, 47], "steering": [False, True]}
    (data / "manifest.json").write_text(json.dumps(manifest))
    out = tmp_path / "results/pilot"
    out.mkdir(parents=True)
    for seed, delta in zip(manifest["seeds"], [0.1, 0.2, 0.3]):
        for steering in manifest["steering"]:
            for member in ("eutomer", "distomer"):
                name = f"pair0_{member}_{seed}_{steering}"
                case = dict(name=name, pair_id="test", member=member, seed=seed,
                            steering=steering, experimental_pact=6 if member == "eutomer" else 5)
                # Identical unspecified strings must not establish stereo convergence.
                stage = {"status": "ambiguous" if steering else "correct",
                         "realized_smiles": "CC(O)C(=O)O" if steering else "C[C@H](O)C(=O)O"}
                report = {s: stage for s in ("parsed_input", "reference_conformer", "initial", "affinity")}
                report.update(case=case, pic50=5 + delta if member == "eutomer" else 5,
                              elapsed_seconds=100)
                (out / f"{name}.json").write_text(json.dumps(report))
    return out


def test_paired_summary_and_ambiguous_conditional(pilot):
    summarize_pilot.main()
    with (pilot / "summary.csv").open() as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 2
    assert float(rows[0]["mean_delta_predicted"]) == pytest.approx(0.2)
    assert float(rows[0]["sd_delta_predicted"]) == pytest.approx(0.1)
    assert [int(r["converged_pairs"]) for r in rows] == [3, 0]
    with (pilot / "paired.csv").open() as fh:
        paired = list(csv.DictReader(fh))
    assert all(r["same_affinity_stereoisomer"] == "" for r in paired if r["steering"] == "True")
    assert "Same stereoisomer = True: n=3" in (pilot / "SUMMARY.md").read_text()


@pytest.mark.parametrize("duplicate", [False, True])
def test_incomplete_or_duplicate_reports_are_rejected(pilot, duplicate):
    report = next(pilot.glob("pair*.json"))
    if duplicate:
        (pilot / "pair_duplicate.json").write_text(report.read_text())
    else:
        report.unlink()
    with pytest.raises(ValueError, match="Incomplete or duplicated"):
        summarize_pilot.main()
