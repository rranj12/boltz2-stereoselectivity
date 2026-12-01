"""Tests for `isomer_convergence`.

The distinction these defend is the one the first reading of the crossover data
got wrong. Pooled per-run verdicts said "flipped about half the time", which is
equally consistent with two very different models:

  * the realized isomer scatters run to run, or
  * the model builds one preferred isomer per scaffold and ignores the request.

They call for different conclusions and different next experiments, so a
measure that cannot separate them is not worth reporting. The first two tests
feed in data generated under each story and assert the measure tells them
apart.
"""

from __future__ import annotations

import math

import pandas as pd

from analyze import isomer_convergence

LEFT = "C[C@H](O)C(=O)O"
RIGHT = "C[C@@H](O)C(=O)O"


def frame(rows: list[dict]) -> pd.DataFrame:
    """A minimal predictions table: pair_id, is_crossed, realized_smiles."""
    return pd.DataFrame(
        [{"pair_id": "P", "is_crossed": False, **row} for row in rows]
    )


def test_convergence_on_one_isomer_is_reported_as_one_distinct_molecule():
    """Every run builds the same molecule, though two were requested."""
    table = frame([{"realized_smiles": LEFT} for _ in range(12)])
    (row,) = isomer_convergence(table).itertuples()
    assert row.n_distinct_isomers == 1
    assert row.modal_share == 1.0


def test_scatter_is_not_reported_as_convergence():
    """An even split must not look like a preference."""
    table = frame([{"realized_smiles": s} for s in [LEFT, RIGHT] * 6])
    (row,) = isomer_convergence(table).itertuples()
    assert row.n_distinct_isomers == 2
    assert row.modal_share == 0.5


def test_unreadable_runs_are_counted_and_do_not_inflate_the_modal_share():
    """The failure mode worth guarding: missing data manufacturing a result.

    Six runs built one isomer and six could not be read back. Dropping the
    unreadable ones silently would report 100% convergence over what is really
    half a pair's data, so the count has to survive into the output.
    """
    table = frame(
        [{"realized_smiles": LEFT} for _ in range(6)]
        + [{"realized_smiles": ""} for _ in range(6)]
    )
    (row,) = isomer_convergence(table).itertuples()
    assert row.n_runs == 12, "the unreadable runs are still runs"
    assert row.n_unreadable == 6, "and they must be visible in the output"
    assert row.modal_share == 1.0, "share is over readable runs"


def test_crossed_arms_are_excluded():
    """A crossed arm's conformer was reflected on purpose.

    Counting it would mix a deliberate manipulation into a measure of what the
    model does when left alone, and would read as scatter.
    """
    table = pd.DataFrame(
        [{"pair_id": "P", "is_crossed": False, "realized_smiles": LEFT}] * 6
        + [{"pair_id": "P", "is_crossed": True, "realized_smiles": RIGHT}] * 6
    )
    (row,) = isomer_convergence(table).itertuples()
    assert row.n_runs == 6
    assert row.n_distinct_isomers == 1


def test_pairs_are_reported_separately():
    """One scaffold converging says nothing about another."""
    table = pd.DataFrame(
        [{"pair_id": "A", "is_crossed": False, "realized_smiles": LEFT}] * 4
        + [
            {"pair_id": "B", "is_crossed": False, "realized_smiles": s}
            for s in [LEFT, RIGHT] * 2
        ]
    )
    out = isomer_convergence(table).set_index("pair_id")
    assert out.loc["A", "n_distinct_isomers"] == 1
    assert out.loc["B", "n_distinct_isomers"] == 2


def test_a_pair_with_nothing_readable_gives_nan_not_a_confident_zero():
    """No data must not be reported as a measurement."""
    table = frame([{"realized_smiles": ""} for _ in range(4)])
    (row,) = isomer_convergence(table).itertuples()
    assert row.n_unreadable == 4
    assert math.isnan(row.modal_share)


def test_null_modal_share_is_not_one_half():
    """The baseline that makes this measure honest.

    A maximum over two counts exceeds 0.5 even with no preference at all, so
    0.5 is the wrong null and using it would invent a margin about the size of
    the effect being looked for.
    """
    from analyze import null_modal_share

    assert null_modal_share(12) > 0.6
    assert math.isclose(null_modal_share(12), 0.6128, abs_tol=5e-4)


def test_null_modal_share_falls_towards_one_half_as_runs_grow():
    """The bias is a small-sample artefact and must shrink like one."""
    from analyze import null_modal_share

    shares = [null_modal_share(n) for n in (4, 12, 64, 512)]
    assert shares == sorted(shares, reverse=True), "must decrease monotonically"
    assert shares[-1] < 0.53, "and approach one half"


def test_fair_coin_data_does_not_clear_its_own_null():
    """An even split must not be reportable as convergence."""
    table = frame([{"realized_smiles": s} for s in [LEFT, RIGHT] * 6])
    (row,) = isomer_convergence(table).itertuples()
    assert row.modal_share < row.modal_share_null
