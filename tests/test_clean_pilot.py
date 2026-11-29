"""Tests for the pilot pair-set cleaner.

Every defect here produced a plausible-looking table rather than an error,
which is why they survived into a shipped file.
"""

from __future__ import annotations

import pandas as pd
import pytest
from rdkit import Chem

from clean_pilot import clean, desalt

S_IBU = "C[C@@H](c1ccc(CC(C)C)cc1)C(=O)O"
R_IBU = "C[C@H](c1ccc(CC(C)C)cc1)C(=O)O"
# One centre left unspecified: not a verifiable enantiomer pair.
FLAT_LACTIC = "CC(O)C(=O)O"
S_LACTIC = "C[C@H](O)C(=O)O"


def row(pair_id, delta, eut=S_IBU, dis=R_IBU, target="T1", assay="A1",
        eut_id=None, dis_id=None, shared=2, measurements=2):
    return {
        "pair_id": pair_id,
        "relationship": "enantiomers",
        "target_chembl_id": target,
        "assay_chembl_id": assay,
        "eutomer_smiles": eut,
        "distomer_smiles": dis,
        "eutomer_chembl_id": eut_id or f"{pair_id}_e",
        "distomer_chembl_id": dis_id or f"{pair_id}_d",
        "delta_pact": delta,
        "n_atoms": 0,
        "within_recommended_atoms": True,
        "group": "near_zero",
        "n_shared_assays": shared,
        "n_measurements": measurements,
    }


def test_desalt_keeps_the_largest_fragment():
    # Compared as molecules: desalt canonicalises only when it has to split,
    # so the two sides can be the same molecule spelled two ways.
    assert Chem.CanonSmiles(desalt(f"{S_IBU}.Cl")) == Chem.CanonSmiles(S_IBU)
    assert desalt("C[N+](C)(C)CCO.[I-]").count(".") == 0


def test_desalt_leaves_a_single_fragment_alone():
    assert desalt(S_IBU) == S_IBU


def test_group_is_recomputed_from_delta_not_trusted():
    """The shipped file predates the middle band and had no row in it."""
    pairs = pd.DataFrame([
        row("a", 0.1), row("b", 0.6), row("c", 2.0),
    ])
    cleaned, report = clean(pairs, cap=10)
    assert report["regrouped"] == 2
    assert cleaned.set_index("pair_id").group.to_dict() == {
        "a": "near_zero", "b": "middle", "c": "tail",
    }


def test_atom_count_is_recomputed_after_desalting():
    """The counter-ion's atoms would otherwise count against the size limit."""
    pairs = pd.DataFrame([row("a", 0.1, eut=f"{S_IBU}.Cl", dis=R_IBU)])
    cleaned, _ = clean(pairs, cap=10)
    assert cleaned.n_atoms.iloc[0] > 0
    assert "." not in cleaned.eutomer_smiles.iloc[0]


def test_unspecified_stereocentres_are_dropped_by_default():
    """Curation rejects these; build_run.py does not filter, so they must go."""
    pairs = pd.DataFrame([
        row("good", 0.1),
        row("incomplete", 0.1, eut=FLAT_LACTIC, dis=S_LACTIC),
    ])
    cleaned, report = clean(pairs, cap=10)
    assert report["incomplete_stereo"] == 1
    assert cleaned.pair_id.tolist() == ["good"]


def test_unspecified_stereocentres_can_be_kept_deliberately():
    pairs = pd.DataFrame([row("incomplete", 0.1, eut=FLAT_LACTIC, dis=S_LACTIC)])
    cleaned, report = clean(pairs, cap=10, drop_incomplete=False)
    assert report["incomplete_stereo"] == 1
    assert cleaned.relationship.tolist() == ["incomplete_stereo"]


def test_the_same_compounds_under_two_assays_count_once():
    """Keeping both would double this chemistry's weight in every mean."""
    pairs = pd.DataFrame([
        row("x", 0.1, assay="A1", eut_id="C1", dis_id="C2", shared=2),
        row("y", 0.1, assay="A2", eut_id="C2", dis_id="C1", shared=5),
    ])
    cleaned, report = clean(pairs, cap=10)
    assert report["deduplicated"] == 1
    # The better-evidenced row survives.
    assert cleaned.pair_id.tolist() == ["y"]


def test_one_assay_cannot_dominate_the_set():
    pairs = pd.DataFrame([row(f"p{i}", 0.1, assay="A1") for i in range(6)])
    cleaned, report = clean(pairs, cap=2)
    assert report["capped"] == 4
    assert len(cleaned) == 2


def test_cleaning_a_clean_table_changes_nothing():
    pairs = pd.DataFrame([row("a", 0.1), row("b", 2.0, target="T2", assay="A2")])
    once, _ = clean(pairs, cap=3)
    twice, report = clean(once, cap=3)
    assert report["rows_out"] == len(once)
    assert report["deduplicated"] == 0 and report["capped"] == 0
    pd.testing.assert_frame_equal(once, twice)
