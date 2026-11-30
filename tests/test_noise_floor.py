"""Tests for reading a noise-floor run back.

The bug these exist to prevent is silent: when the output path is wrong, every
reader finds zero predictions and reports an empty analysis rather than an
error. So these fabricate outputs at the exact path the generated `run.sh`
produces and assert that the readers find them.
"""

from __future__ import annotations

import json
import math

import pandas as pd
import pytest

from read_noise_floor import load_predictions, per_arm_sigma, sigma_table
from stereobench.boltz_io import find_structure_cif, read_affinity_pic50

# pIC50 = 6 - affinity_pred_value, so these are 5.0 and 5.4.
VALUES = {"r0": 1.0, "r1": 0.6}


def write_affinity(out_root, run_name, pred_value):
    """Write affinity JSON where run.sh + Boltz put it.

    run.sh passes `--out_dir <OUT_ROOT>/<run_name>`, and Boltz nests its own
    `boltz_results_<input stem>` inside that. Both levels are load-bearing.
    """
    directory = (
        out_root / run_name / f"boltz_results_{run_name}" / "predictions" / run_name
    )
    directory.mkdir(parents=True)
    (directory / f"affinity_{run_name}.json").write_text(
        json.dumps(
            {"affinity_pred_value": pred_value, "affinity_probability_binary": 0.5}
        )
    )
    return directory


@pytest.fixture
def manifest():
    rows = []
    for ligand in (0, 1):
        for arm in ("substituted", "native"):
            for replicate, _ in enumerate(VALUES):
                rows.append(
                    {
                        "run_name": f"nf{ligand}__{arm}__r{replicate}",
                        "ligand_index": ligand,
                        "arm": arm,
                        "replicate": replicate,
                    }
                )
    return pd.DataFrame(rows)


def test_predictions_are_found_at_the_run_scripts_own_layout(tmp_path, manifest):
    out_root = tmp_path / "outputs"
    for row in manifest.itertuples():
        write_affinity(out_root, row.run_name, VALUES[f"r{row.replicate}"])

    table = load_predictions(manifest, out_root)
    assert len(table) == len(manifest)
    assert set(table.pred_pic50) == {5.0, 5.4}


def test_a_missing_run_is_dropped_not_guessed(tmp_path, manifest):
    out_root = tmp_path / "outputs"
    for row in list(manifest.itertuples())[1:]:
        write_affinity(out_root, row.run_name, VALUES[f"r{row.replicate}"])

    table = load_predictions(manifest, out_root)
    assert len(table) == len(manifest) - 1


def test_sigma_is_computed_within_a_group_not_across_them(tmp_path, manifest):
    """Pooling arms or ligands would mix real differences into the floor."""
    out_root = tmp_path / "outputs"
    for row in manifest.itertuples():
        # Ligand 1 sits a full pAct unit away from ligand 0. That offset is
        # chemistry, and it must not inflate sigma.
        offset = 1.0 if row.ligand_index else 0.0
        write_affinity(out_root, row.run_name, VALUES[f"r{row.replicate}"] + offset)

    sigmas = sigma_table(load_predictions(manifest, out_root))
    assert len(sigmas) == 4  # 2 ligands x 2 arms
    expected = pytest.approx(abs(5.4 - 5.0) / math.sqrt(2))
    assert all(sigma == expected for sigma in sigmas.sigma)
    assert per_arm_sigma(sigmas) == {
        "native": expected,
        "substituted": expected,
    }


def test_a_single_replicate_gives_no_sigma_rather_than_zero(tmp_path):
    """A missing floor must not read as a perfect one."""
    one = pd.DataFrame(
        [{"run_name": "nf0__native__r0", "ligand_index": 0, "arm": "native", "replicate": 0}]
    )
    out_root = tmp_path / "outputs"
    write_affinity(out_root, "nf0__native__r0", 1.0)

    sigmas = sigma_table(load_predictions(one, out_root))
    assert sigmas.n_replicates.tolist() == [1]
    assert math.isnan(sigmas.sigma.iloc[0])
    assert per_arm_sigma(sigmas) == {}


def test_affinity_is_also_found_under_a_shared_out_dir(tmp_path):
    """modal_pilot.py passes one --out_dir for the run, not one per input."""
    name = "case0"
    directory = tmp_path / f"boltz_results_{name}" / "predictions" / name
    directory.mkdir(parents=True)
    (directory / f"affinity_{name}.json").write_text(
        json.dumps({"affinity_pred_value": 1.0, "affinity_probability_binary": 0.5})
    )
    assert read_affinity_pic50(tmp_path, name) == 5.0


def test_a_missing_structure_reads_as_absent_not_as_an_error(tmp_path):
    assert find_structure_cif(tmp_path, "nf0__native__r0") is None


def test_msa_path_is_repointed_for_a_remote_container():
    """Only the msa line changes; the rest of the input stays byte-identical."""
    from stereobench.boltz_io import build_yaml, rewrite_msa_path

    local = build_yaml("MKT", "C[C@H](O)C(=O)O", msa_path="/home/me/data/msa/T1.csv")
    remote = rewrite_msa_path(local, "/data/msa/T1.csv")

    assert "msa: /data/msa/T1.csv" in remote
    assert "/home/me" not in remote
    assert [l for l in local.splitlines() if "msa:" not in l] == [
        l for l in remote.splitlines() if "msa:" not in l
    ]


def test_dropping_the_msa_line_means_the_caller_wants_the_server():
    from stereobench.boltz_io import build_yaml, rewrite_msa_path

    local = build_yaml("MKT", "C[C@H](O)C(=O)O", msa_path="/local/T1.csv")
    assert "msa:" not in rewrite_msa_path(local, None)


def test_a_yaml_without_an_msa_is_unchanged():
    from stereobench.boltz_io import build_yaml, rewrite_msa_path

    local = build_yaml("MKT", "C[C@H](O)C(=O)O")
    assert rewrite_msa_path(local, "/data/msa/T1.csv") == local


def test_runner_io_imports_with_nothing_but_the_standard_library():
    """What a Modal local entrypoint can reach.

    `modal run` executes the script under the Modal CLI's own interpreter, not
    the project venv -- no pandas, no rdkit, no numpy. An entrypoint importing
    boltz_io or preflight dies on the import line before reading an argument,
    which is how the first real launch failed. This asserts the module those
    entrypoints DO import stays clean, since the same import is harmless
    inside a remote function and easy to reintroduce here.
    """
    import ast
    from pathlib import Path as P

    import stereobench.runner_io as runner_io

    source = ast.parse(P(runner_io.__file__).read_text())
    roots = set()
    for node in ast.walk(source):
        if isinstance(node, ast.Import):
            roots.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            roots.add(node.module.split(".")[0])

    assert roots <= {"__future__", "pathlib"}, (
        f"runner_io imports {sorted(roots - {'__future__', 'pathlib'})}, which "
        "a Modal local entrypoint may not have"
    )


def test_no_modal_script_imports_a_sibling_script():
    """`modal run foo.py` uploads foo.py and nothing beside it.

    The container gets /root/foo.py with no siblings, so an import of another
    file in scripts/ raises ModuleNotFoundError at container startup. That
    failure is expensive to find: the local side launches fine, calls queue,
    and the containers crash-loop until someone reads the logs. Shared code
    belongs in src/, which is mounted into the image.
    """
    import ast
    from pathlib import Path as P

    scripts = P(__file__).resolve().parents[1] / "scripts"
    siblings = {p.stem for p in scripts.glob("*.py")}

    offenders = []
    for script in sorted(scripts.glob("modal_*.py")):
        tree = ast.parse(script.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                root = node.module.split(".")[0]
            elif isinstance(node, ast.Import):
                root = node.names[0].name.split(".")[0]
            else:
                continue
            if root in siblings and root != script.stem:
                offenders.append(f"{script.name} imports {root}")

    assert not offenders, (
        f"{offenders} -- the container has no sibling scripts; move the shared "
        "code into src/stereobench/"
    )


def test_the_empty_sentinel_is_not_treated_as_a_path():
    """`msa: empty` is Boltz's request for single-sequence mode, not a file."""
    from stereobench.runner_io import rewrite_msa_path

    single = "version: 1\nsequences:\n  - protein:\n      msa: empty\n"
    assert rewrite_msa_path(single, "/data/msa/T1.csv") == single
    assert rewrite_msa_path(single, None) == single


def test_an_msa_the_run_names_but_does_not_upload_is_caught():
    """Otherwise the rewrite points at a file the container does not have."""
    from stereobench.runner_io import unuploaded_msa_names

    assert unuploaded_msa_names(
        ["/home/me/data/msa/T1.csv", "/home/me/data/msa/T2.csv"], ["T1.csv"]
    ) == ["T2.csv"]


def test_msas_are_matched_by_basename_not_by_local_path():
    from stereobench.runner_io import unuploaded_msa_names

    assert unuploaded_msa_names(["/home/me/msa/T1.csv"], ["/tmp/other/T1.csv"]) == []


def test_native_arms_carry_no_msa_and_are_not_flagged():
    from stereobench.runner_io import unuploaded_msa_names

    assert unuploaded_msa_names(["", "  "], []) == []


def test_a_code_with_no_mol_behind_it_is_caught():
    """Boltz would fall through to the CCD dictionary and score another molecule."""
    from stereobench.runner_io import missing_substituted_codes

    assert missing_substituted_codes(["SB000", "SB001"], ["SB000"]) == {"SB001"}


def test_native_arms_carry_no_code_and_are_not_flagged():
    from stereobench.runner_io import missing_substituted_codes

    assert missing_substituted_codes(["", "nan", None], []) == set()


def test_every_code_present_is_clean():
    from stereobench.runner_io import missing_substituted_codes

    assert missing_substituted_codes(["NF000"], ["NF000", "NF001"]) == set()


# --- run namespacing -------------------------------------------------------

def test_the_default_subdir_reproduces_the_old_layout_exactly():
    """Runs already on the volume must keep resuming, so this cannot move them."""
    from stereobench.runner_io import run_root

    assert run_root("nf0__native__r0") == "/data/runs/nf0__native__r0"
    assert run_root("nf0__native__r0", "") == "/data/runs/nf0__native__r0"


def test_a_subdir_separates_manifests_that_share_run_names():
    """The collision this exists for.

    `build_run.py` names a run after pair, arm and replicate only, so the
    native arms of a `--mode native` and a `--mode crossover` build of the
    same pairs are identical strings with different inputs behind them.
    """
    from stereobench.runner_io import run_root

    name = "CHEMBL1__CHEMBL2__CHEMBL3__a_native__r0"
    assert run_root(name, "reflection_crossover") == f"/data/runs/reflection_crossover/{name}"
    assert run_root(name, "reflection_crossover") != run_root(name)


def test_a_traversing_subdir_is_refused():
    """`/data/weights` is on the same volume as `/data/runs`."""
    import pytest

    from stereobench.runner_io import run_root

    for bad in ["../weights", "a/b", ".hidden", "..", "runs/../weights"]:
        with pytest.raises(ValueError, match="single plain directory name"):
            run_root("r0", bad)
    # Surrounding whitespace and slashes are tidied, not refused: what comes
    # out is still a plain name inside the run tree.
    assert run_root("r0", " runA/ ") == "/data/runs/runA/r0"
    assert run_root("r0", "/runA") == "/data/runs/runA/r0"
