"""Tests for the generated run script and the YAMLs it drives.

These exist because the failures they catch are discovered late and cost GPU
hours: a run script that drops the manifest's seeds, or YAMLs whose arms do
not share an MSA, both produce a run that completes and means nothing.
"""

from __future__ import annotations

import pandas as pd
import pytest

from build_run import (
    LIGAND_CODE_PREFIX,
    build_ccd_yaml,
    ligand_code,
    write_run_script,
)


@pytest.fixture
def manifest():
    return pd.DataFrame(
        [
            {"run_name": "pair1__a_native__r0", "boltz_seed": 1000,
             "yaml": "/runs/inputs/a.yaml", "msa": "/data/msa/T1.csv"},
            {"run_name": "pair1__a_native__r1", "boltz_seed": 1001,
             "yaml": "/runs/inputs/b.yaml", "msa": "/data/msa/T1.csv"},
        ]
    )


def test_every_input_gets_its_own_recorded_seed(tmp_path, manifest):
    """The regression: seeds lived in the manifest and nowhere else."""
    script = tmp_path / "run.sh"
    write_run_script(manifest, script, out_root=tmp_path / "out", uses_cached_msa=True)
    text = script.read_text()
    assert "--seed 1000" in text
    assert "--seed 1001" in text


def test_seeds_are_attached_to_the_right_input(tmp_path, manifest):
    script = tmp_path / "run.sh"
    write_run_script(manifest, script, out_root=tmp_path / "out", uses_cached_msa=True)
    first = script.read_text().split("pair1__a_native__r1")[0]
    assert "--seed 1000" in first and "--seed 1001" not in first


def test_cached_msas_mean_no_server_flag(tmp_path, manifest):
    script = tmp_path / "run.sh"
    write_run_script(manifest, script, out_root=tmp_path / "out", uses_cached_msa=True)
    assert "--use_msa_server" not in script.read_text()


def test_without_cached_msas_the_server_is_used(tmp_path, manifest):
    script = tmp_path / "run.sh"
    write_run_script(manifest, script, out_root=tmp_path / "out", uses_cached_msa=False)
    assert "--use_msa_server" in script.read_text()


def test_script_is_executable_and_fails_fast(tmp_path, manifest):
    script = tmp_path / "run.sh"
    write_run_script(manifest, script, out_root=tmp_path / "out", uses_cached_msa=True)
    assert script.stat().st_mode & 0o111
    assert "set -euo pipefail" in script.read_text()


def test_script_skips_completed_inputs(tmp_path, manifest):
    """A killed GPU session must be restartable with the same command."""
    script = tmp_path / "run.sh"
    write_run_script(manifest, script, out_root=tmp_path / "out", uses_cached_msa=True)
    assert "already done" in script.read_text()


def test_ligand_codes_are_five_characters():
    """Boltz resolves a ccd code against its own dictionary first."""
    assert ligand_code(0) == "SB000"
    assert len(ligand_code(999)) == 5


def test_ccd_yaml_carries_the_msa_when_given_one():
    yaml = build_ccd_yaml("MKT", "SB001", msa_path="/data/msa/T1.csv")
    assert "msa: /data/msa/T1.csv" in yaml


def test_ccd_yaml_omits_msa_when_not_given():
    assert "msa:" not in build_ccd_yaml("MKT", "SB001")


def test_ccd_yaml_requests_affinity_for_the_ligand():
    yaml = build_ccd_yaml("MKT", "SB001")
    assert "ccd: SB001" in yaml
    assert "binder: B" in yaml


# --- stratified pair selection -------------------------------------------

def _pairs(deltas):
    """A frame shaped like the one build_run selects from, sorted by band.

    Sorted deliberately: the real frame arrives grouped, which is what made
    head() degenerate.
    """
    import pandas as pd
    rows = [
        {"pair_id": f"p{i}", "delta_pact": d}
        for i, d in enumerate(sorted(deltas))
    ]
    return pd.DataFrame(rows)


def test_head_would_take_one_band_and_stratified_take_does_not():
    """The bug this exists to prevent, asserted directly."""
    from build_run import stratified_take
    from stereobench.curate import measured_groups

    frame = _pairs([0.0, 0.01, 0.05, 0.1, 0.2, 0.5, 0.6, 2.0, 3.0, 4.0])

    naive = measured_groups(frame.head(5).delta_pact)
    assert set(naive.dropna()) == {"near_zero"}, "fixture no longer reproduces the bug"

    spread = measured_groups(stratified_take(frame, 5).delta_pact)
    assert set(spread.dropna()) == {"near_zero", "middle", "tail"}


def test_stratified_take_leads_with_the_tail():
    from build_run import stratified_take
    from stereobench.curate import measured_groups

    frame = _pairs([0.0, 0.01, 0.5, 2.0, 3.0])
    first = measured_groups(stratified_take(frame, 3).delta_pact).iloc[0]
    assert first == "tail"


def test_stratified_take_preserves_order_within_a_band():
    from build_run import stratified_take

    frame = _pairs([2.0, 3.0, 4.0])  # all tail, already rank-ordered
    assert list(stratified_take(frame, 3).delta_pact) == [2.0, 3.0, 4.0]


def test_stratified_take_skips_an_exhausted_band_rather_than_short_changing():
    """One tail pair available, five requested: fill from the others."""
    from build_run import stratified_take

    frame = _pairs([0.0, 0.01, 0.02, 0.5, 0.6, 3.0])
    assert len(stratified_take(frame, 5)) == 5


def test_stratified_take_never_returns_more_than_asked_or_available():
    from build_run import stratified_take

    frame = _pairs([0.0, 0.5, 3.0])
    assert len(stratified_take(frame, 99)) == 3
    assert len(stratified_take(frame, 0)) == 0


def test_every_prefix_of_a_stratified_take_is_still_spread():
    """Degrades gracefully: truncating the sample does not un-stratify it."""
    from build_run import stratified_take
    from stereobench.curate import measured_groups

    frame = _pairs([0.0, 0.01, 0.02, 0.5, 0.6, 2.0, 3.0, 4.0])
    taken = stratified_take(frame, 6)
    for k in (3, 4, 5, 6):
        bands = set(measured_groups(taken.head(k).delta_pact).dropna())
        assert len(bands) >= 2, f"prefix of {k} collapsed to {bands}"


# --- the two scripts must agree on which targets matter -------------------

def test_fetch_msas_uses_build_runs_selection_and_does_not_reimplement_it():
    """A regression guard with history: this disagreement has broken twice.

    Once on the chain-length cap and once on stratification. Both times the
    symptom was identical and silent -- an alignment cached for a target the
    run never uses, and a missing one for a target it does, whereupon those
    inputs fall back to --use_msa_server and the arms of a pair can be
    conditioned on different alignments. Identity, not equality: the point is
    that there is exactly one implementation.
    """
    import build_run
    import fetch_msas

    assert fetch_msas.select_pairs is build_run.select_pairs


def test_select_pairs_drops_targets_without_a_sequence_or_over_the_cap():
    import pandas as pd
    from build_run import select_pairs

    pairs = pd.DataFrame(
        [
            {"pair_id": "keep", "target_chembl_id": "T_SHORT", "delta_pact": 3.0},
            {"pair_id": "long", "target_chembl_id": "T_LONG", "delta_pact": 3.0},
            {"pair_id": "noseq", "target_chembl_id": "T_MISSING", "delta_pact": 3.0},
        ]
    )
    sequences = {"T_SHORT": "A" * 100, "T_LONG": "A" * 5000}

    got = select_pairs(pairs, sequences, max_pairs=10, max_chain_length=700)
    assert list(got.pair_id) == ["keep"]


def test_select_pairs_stratifies_by_default_and_can_be_turned_off():
    import pandas as pd
    from build_run import select_pairs
    from stereobench.curate import measured_groups

    pairs = pd.DataFrame(
        [{"pair_id": f"p{i}", "target_chembl_id": "T", "delta_pact": d}
         for i, d in enumerate([0.0, 0.01, 0.02, 0.03, 0.5, 3.0])]
    )
    sequences = {"T": "A" * 100}
    kw = dict(max_pairs=3, max_chain_length=700)

    spread = measured_groups(select_pairs(pairs, sequences, **kw).delta_pact)
    assert len(set(spread.dropna())) == 3

    naive = measured_groups(
        select_pairs(pairs, sequences, stratify=False, **kw).delta_pact
    )
    assert set(naive.dropna()) == {"near_zero"}


def test_builders_use_separate_ligand_code_spaces():
    """A shared prefix would have the two builders overwrite each other.

    Substituted mols land in one shared cache directory keyed by code alone, so
    `build_noise_floor` and `build_run` must not mint the same code for their
    own ligand 0. The losing run still runs, against the wrong molecule.
    """
    from build_noise_floor import NOISE_FLOOR_CODE_PREFIX

    assert NOISE_FLOOR_CODE_PREFIX != LIGAND_CODE_PREFIX
    assert ligand_code(0) != ligand_code(0, prefix=NOISE_FLOOR_CODE_PREFIX)
    assert len(ligand_code(0, prefix=NOISE_FLOOR_CODE_PREFIX)) == 5


def test_a_prefix_that_would_lengthen_the_code_is_rejected():
    with pytest.raises(ValueError, match="2 characters"):
        ligand_code(0, prefix="NOISE")
