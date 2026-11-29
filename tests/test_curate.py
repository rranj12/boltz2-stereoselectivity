"""Tests for the StereoAtlas -> candidate-pair path.

The sharp edge here is `rank_for_pilot`. Its two arms must sort delta in
opposite directions, and getting it wrong produces a plausible-looking table
that silently tests nothing.

Also covers the dataclass + ChEMBL path in the same module (first section).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pandas as pd
import pytest

from stereobench import curate
from stereobench.curate import (
    assign_group,
    build_variant_index,
    is_enantiomer_candidate,
    looks_like_a_cutoff,
    pact_from_nm,
    parse_variant,
    plausible_value,
    rank_for_pilot,
)

# ---------------------------------------------------------------------------
# Path A: dataclass + ChEMBL client
# ---------------------------------------------------------------------------

S_IBU = "C[C@@H](c1ccc(CC(C)C)cc1)C(=O)O"
R_IBU = "C[C@H](c1ccc(CC(C)C)cc1)C(=O)O"
LACTIC_UNSPEC = "CC(O)C(=O)O"
LACTIC_S = "C[C@H](O)C(=O)O"


def write_csv(path: Path, rows: list[dict]) -> Path:
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def fold_row(**over):
    row = {
        "stereochemical_family_id": "FAM_1",
        "target_chembl_id": "CHEMBL_T",
        "activity_type": "IC50",
        "min_variant": "R",
        "min_value": "1.0",
        "max_variant": "S",
        "max_value": "100.0",
        "fold_difference": "100.0",
        "classification": "Extreme",
    }
    row.update(over)
    return row


def member_row(variant, chembl_id, family="FAM_1"):
    return {
        "stereochemical_family_id": family,
        "stereochemical_variant": variant,
        "compound_chembl_id": chembl_id,
    }


# -- stage 1: the local join -------------------------------------------------


def test_candidates_joins_variants_to_chembl_ids(tmp_path):
    fold = write_csv(tmp_path / "fold.csv", [fold_row()])
    members = write_csv(
        tmp_path / "members.csv", [member_row("R", "CHEMBL_A"), member_row("S", "CHEMBL_B")]
    )
    (cand,) = curate.candidates(fold, members)
    assert (cand.potent_chembl_id, cand.weak_chembl_id) == ("CHEMBL_A", "CHEMBL_B")
    assert cand.tier == "Extreme"
    assert cand.n_stereocentres == 1


def test_candidates_drops_implausible_values(tmp_path):
    # The archive records "inactive at max concentration" as a measurement;
    # the worst observed is 1.9e19 nM, which is 1e10 molar.
    fold = write_csv(
        tmp_path / "fold.csv",
        [fold_row(max_value="1.9e19"), fold_row(stereochemical_family_id="FAM_2")],
    )
    members = write_csv(
        tmp_path / "members.csv",
        [
            member_row("R", "CHEMBL_A"),
            member_row("S", "CHEMBL_B"),
            member_row("R", "CHEMBL_C", family="FAM_2"),
            member_row("S", "CHEMBL_D", family="FAM_2"),
        ],
    )
    assert [c.family_id for c in curate.candidates(fold, members)] == ["FAM_2"]


def test_candidates_drops_unresolvable_members(tmp_path):
    fold = write_csv(tmp_path / "fold.csv", [fold_row()])
    members = write_csv(tmp_path / "members.csv", [member_row("R", "CHEMBL_A")])
    assert curate.candidates(fold, members) == []


def test_candidates_drops_members_that_are_the_same_compound(tmp_path):
    fold = write_csv(tmp_path / "fold.csv", [fold_row()])
    members = write_csv(
        tmp_path / "members.csv", [member_row("R", "CHEMBL_A"), member_row("S", "CHEMBL_A")]
    )
    assert curate.candidates(fold, members) == []


# -- stage 2: requalification ------------------------------------------------


class FakeClient:
    """Stands in for ChemblClient without touching the network."""

    def __init__(self, records):
        self.records = records

    def activities(self, molecule_ids, activity_type, target_chembl_id=None):
        return [r for r in self.records if r["molecule_chembl_id"] in molecule_ids]

    def uniprot(self, target_chembl_id):
        return "P00000"


def record(mol_id, assay, smiles, pchembl, relation="=", validity=None,
           target="CHEMBL_T", activity_type="IC50"):
    return {
        "molecule_chembl_id": mol_id,
        "assay_chembl_id": assay,
        "canonical_smiles": smiles,
        "pchembl_value": pchembl,
        "standard_relation": relation,
        "data_validity_comment": validity,
        "target_chembl_id": target,
        "standard_type": activity_type,
    }


def candidate(**over):
    kwargs = {
        "family_id": "FAM_1",
        "target_chembl_id": "CHEMBL_T",
        "activity_type": "IC50",
        "potent_chembl_id": "CHEMBL_A",
        "weak_chembl_id": "CHEMBL_B",
        "tier": "Extreme",
        "fold_difference": 100.0,
        "n_stereocentres": 1,
    }
    kwargs.update(over)
    return curate.Candidate(**kwargs)


def test_requalify_accepts_a_same_assay_enantiomer_pair():
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0"),
            record("CHEMBL_B", "ASSAY_1", R_IBU, "6.0"),
        ]
    )
    pair, reason = curate.requalify(candidate(), client)
    assert reason == "ok"
    assert pair.relationship == "enantiomers"
    assert pair.assay_chembl_id == "ASSAY_1"
    assert pair.eutomer_chembl_id == "CHEMBL_A"
    assert pair.delta_pact == 2.0
    assert pair.group == "tail"
    assert pair.target_uniprot == "P00000"


def test_requalify_rejects_pairs_measured_in_different_assays():
    # StereoAtlas groups by target + organism + metric, which does NOT imply
    # the same assay. Cross-lab variance can exceed the stereochemical effect.
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0"),
            record("CHEMBL_B", "ASSAY_2", R_IBU, "6.0"),
        ]
    )
    assert curate.requalify(candidate(), client) == (None, "no_shared_assay")


@pytest.mark.parametrize("target", ["OTHER_TARGET", None])
def test_requalify_rejects_wrong_or_missing_target(target):
    client = FakeClient([
        record("CHEMBL_A", "ASSAY_OTHER", S_IBU, "8.0", target=target),
        record("CHEMBL_B", "ASSAY_OTHER", R_IBU, "6.0", target=target),
    ])
    assert curate.requalify(candidate(), client) == (None, "no_shared_assay")


def test_requalify_selects_requested_target_despite_more_other_target_records():
    records = [
        record("CHEMBL_A", "ASSAY_OTHER", S_IBU, "9.0", target="OTHER_TARGET"),
        record("CHEMBL_B", "ASSAY_OTHER", R_IBU, "5.0", target="OTHER_TARGET"),
    ] * 3 + [
        record("CHEMBL_A", "ASSAY_RIGHT", S_IBU, "7.0"),
        record("CHEMBL_B", "ASSAY_RIGHT", R_IBU, "6.0"),
    ]
    pair, reason = curate.requalify(candidate(), FakeClient(records))
    assert reason == "ok"
    assert pair.assay_chembl_id == "ASSAY_RIGHT"
    assert pair.delta_pact == 1.0


def test_requalify_rejects_wrong_activity_type():
    client = FakeClient([
        record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0", activity_type="Ki"),
        record("CHEMBL_B", "ASSAY_1", R_IBU, "6.0", activity_type="Ki"),
    ])
    assert curate.requalify(candidate(), client) == (None, "no_shared_assay")


def test_requalify_rejects_censored_values():
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0"),
            record("CHEMBL_B", "ASSAY_1", R_IBU, "6.0", relation=">"),
        ]
    )
    assert curate.requalify(candidate(), client) == (None, "censored_or_invalid")


def test_requalify_rejects_qc_flagged_values():
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0"),
            record("CHEMBL_B", "ASSAY_1", R_IBU, "6.0", validity="Outside typical range"),
        ]
    )
    assert curate.requalify(candidate(), client) == (None, "censored_or_invalid")


def test_requalify_rejects_undefined_stereochemistry():
    # The gate that stops partially-specified ChEMBL structures entering as
    # though their configuration were known.
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", LACTIC_UNSPEC, "8.0"),
            record("CHEMBL_B", "ASSAY_1", LACTIC_S, "6.0"),
        ]
    )
    assert curate.requalify(candidate(), client) == (None, "incomplete_stereo")


def test_requalify_rejects_pairs_that_are_not_stereoisomers():
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0"),
            record("CHEMBL_B", "ASSAY_1", LACTIC_S, "6.0"),
        ]
    )
    pair, reason = curate.requalify(candidate(), client)
    assert pair is None
    assert reason == "not_a_stereo_pair:different_constitution"


def test_requalify_rejects_ligands_over_the_affinity_atom_limit():
    big = "N" + "C" * 200
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", big, "8.0"),
            record("CHEMBL_B", "ASSAY_1", big, "6.0"),
        ]
    )
    pair, reason = curate.requalify(candidate(), client)
    assert pair is None
    assert reason in ("over_atom_limit", "not_a_stereo_pair:identical")


def test_requalify_orders_eutomer_by_chembl_potency_not_stereoatlas():
    # SCHEMA.md: the eutomer is the more potent member by construction. The
    # ordering must come from the requalified values.
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "5.0"),
            record("CHEMBL_B", "ASSAY_1", R_IBU, "9.0"),
        ]
    )
    pair, reason = curate.requalify(candidate(), client)
    assert reason == "ok"
    assert pair.eutomer_chembl_id == "CHEMBL_B"
    assert pair.eutomer_pact == 9.0
    assert pair.delta_pact == 4.0


def test_group_assignment_spans_both_arms():
    assert curate._group(2.0) == "tail"
    assert curate._group(0.1) == "near_zero"
    assert curate._group(0.6) == "mid"


# -- output ------------------------------------------------------------------


def test_write_pairs_emits_the_schema_columns(tmp_path):
    client = FakeClient(
        [
            record("CHEMBL_A", "ASSAY_1", S_IBU, "8.0"),
            record("CHEMBL_B", "ASSAY_1", R_IBU, "6.0"),
        ]
    )
    pair, _ = curate.requalify(candidate(), client)
    out = tmp_path / "pairs.csv"
    curate.write_pairs([pair], out)
    rows = list(csv.DictReader(out.open()))
    assert len(rows) == 1
    # Columns required by data/pairs/SCHEMA.md.
    for column in (
        "pair_id",
        "relationship",
        "target_chembl_id",
        "assay_chembl_id",
        "activity_type",
        "eutomer_smiles",
        "distomer_smiles",
        "eutomer_pact",
        "distomer_pact",
        "delta_pact",
        "n_stereocenters",
        "group",
    ):
        assert column in rows[0]


def test_client_caches_responses_on_disk(tmp_path, monkeypatch):
    client = curate.ChemblClient(tmp_path / "cache", delay=0.0)
    calls = []

    def fake_urlopen(req, timeout=0):
        calls.append(req.full_url)

        class R:
            def read(self):
                return json.dumps({"activities": [], "page_meta": {"next": None}}).encode()

            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

        return R()

    monkeypatch.setattr(curate.urllib.request, "urlopen", fake_urlopen)
    client.activities(["CHEMBL_A"], "IC50", "CHEMBL_T")
    client.activities(["CHEMBL_A"], "IC50", "CHEMBL_T")
    assert len(calls) == 1
    query = curate.urllib.parse.parse_qs(curate.urllib.parse.urlparse(calls[0]).query)
    assert query["target_chembl_id"] == ["CHEMBL_T"]
    client.activities(["CHEMBL_A"], "IC50", "OTHER_TARGET")
    assert len(calls) == 2  # Target-specific requests must not reuse each other's cache.


# ---------------------------------------------------------------------------
# Path B: pandas
# ---------------------------------------------------------------------------

def test_pact_conversion_is_nanomolar():
    assert pact_from_nm(1.0) == pytest.approx(9.0)
    assert pact_from_nm(1000.0) == pytest.approx(6.0)


def test_plausibility_rejects_the_archive_absurdities():
    assert plausible_value(50.0)
    assert not plausible_value(1.9e19)
    assert not plausible_value(None)


def test_parse_variant_rejects_undefined_centres():
    assert parse_variant("R,S,R") == ["R", "S", "R"]
    assert parse_variant("R,X") is None
    assert parse_variant("") is None


def test_enantiomer_candidate_needs_every_centre_inverted():
    assert is_enantiomer_candidate("R,R", "S,S")
    assert not is_enantiomer_candidate("R,R", "S,R")
    assert not is_enantiomer_candidate("R,R", "S,S,S")


def test_meso_style_descriptor_still_passes_the_candidate_test():
    """Why this is a candidate test and not a decision.

    A meso compound has every centre inverted relative to itself and is
    nonetheless its own mirror image. Only `stereo.classify_pair` on real
    SMILES can tell the difference.
    """
    assert is_enantiomer_candidate("R,S", "S,R")


def test_blank_tier_is_the_near_zero_arm():
    assert assign_group("None") == "near_zero"
    assert assign_group("Extreme") == "tail"
    assert assign_group("Mild") is None


def test_ambiguous_variant_keys_are_dropped_not_guessed():
    members = pd.DataFrame(
        {
            "stereochemical_family_id": ["F1", "F1", "F2"],
            "stereochemical_variant": ["R,S", "R,S", "S,R"],
            "compound_chembl_id": ["C1", "C2", "C3"],
        }
    )
    index = build_variant_index(members)
    assert list(index.compound_chembl_id) == ["C3"]


def test_cutoff_detection_catches_assay_ceilings():
    assert looks_like_a_cutoff(300000.0)
    assert looks_like_a_cutoff(1e4)
    assert not looks_like_a_cutoff(5.5)
    assert not looks_like_a_cutoff(None)


def _candidates():
    return pd.DataFrame(
        {
            "group": ["tail"] * 3 + ["near_zero"] * 3,
            "delta_pact": [1.0, 5.0, 3.0, 0.29, 0.001, 0.15],
            "organism": ["Homo sapiens"] * 6,
            "n_stereocenters": [1] * 6,
        }
    )


def test_tail_arm_takes_the_largest_deltas():
    ranked = rank_for_pilot(_candidates())
    tail = ranked[ranked.group == "tail"]
    assert list(tail.delta_pact) == [5.0, 3.0, 1.0]


def test_near_zero_arm_takes_the_SMALLEST_deltas():
    """The regression that matters.

    Sorting both arms descending fills the near-zero arm with pairs pressed
    against the 2x tier ceiling -- the least near-zero sample available. The
    first version of this did exactly that, and a third of the resulting pair
    set landed within 0.01 of log10(2).
    """
    ranked = rank_for_pilot(_candidates())
    near_zero = ranked[ranked.group == "near_zero"]
    assert list(near_zero.delta_pact) == [0.001, 0.15, 0.29]
    # The arm's top pick must be near zero, not near the tier boundary.
    assert near_zero.delta_pact.iloc[0] < 0.01


def test_ranking_does_not_leak_its_sort_key():
    assert "_delta_rank" not in rank_for_pilot(_candidates()).columns
