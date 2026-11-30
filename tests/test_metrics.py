import pytest

from stereobench.metrics import Pair, flat_fraction, noise_sigma, sign_accuracy, summarize


# Realized stereoisomers, as canonical SMILES read off the predicted structure.
EUT = "C[C@@H](c1ccc(CC(C)C)cc1)C(=O)O"
DIS = "C[C@H](c1ccc(CC(C)C)cc1)C(=O)O"


def mk(pid, de, dp, se="correct", sd="flipped", re=EUT, rd=DIS, ce=None, cd=None):
    """Pair with experimental delta `de` and predicted delta `dp`.

    `re` / `rd` are the realized stereoisomers. The default is the honest one
    for an enantiomeric pair whose members were both built as requested: two
    DIFFERENT stereoisomers.

    `ce`/`cd` are the reference-conformer tags. Left unset they take the
    dataclass defaults, which differ -- the untreated state, where each member
    was embedded from its own SMILES.
    """
    kwargs = {}
    if ce is not None:
        kwargs["conformer_eutomer"] = ce
    if cd is not None:
        kwargs["conformer_distomer"] = cd
    return Pair(pid, exp_eutomer=de, exp_distomer=0.0, pred_eutomer=dp,
                pred_distomer=0.0, stereo_eutomer=se, stereo_distomer=sd,
                realized_eutomer=re, realized_distomer=rd, **kwargs)


def test_sign_accuracy_counts_direction_only():
    pairs = [mk("a", 2.0, 0.1), mk("b", 2.0, -0.1)]
    assert sign_accuracy(pairs) == pytest.approx(0.5)


def test_sign_accuracy_is_none_without_scorable_pairs():
    assert sign_accuracy([]) is None
    assert sign_accuracy([mk("a", 2.0, 0.0)]) is None


def test_flat_fraction_uses_the_threshold():
    pairs = [mk("a", 2.0, 0.05), mk("b", 2.0, 1.5)]
    assert flat_fraction(pairs, threshold=0.1) == pytest.approx(0.5)
    assert flat_fraction(pairs, threshold=2.0) == pytest.approx(1.0)


def test_noise_sigma_needs_replicates():
    assert noise_sigma([1.0, 1.0, 1.0]) == 0.0
    with pytest.raises(ValueError):
        noise_sigma([1.0])


def test_ambiguous_pairs_are_excluded_not_scored():
    pairs = [mk("a", 2.0, 1.0), mk("b", 2.0, 1.0, se="ambiguous")]
    s = summarize(pairs, threshold=0.1)
    assert s["n_pairs"] == 2
    assert s["n_usable"] == 1
    assert s["n_ambiguous"] == 1


def test_matched_stereochemistry_alone_is_not_enough():
    """Matched stereoisomers still leave the reference-conformer channel open.

    Both members realized the same stereoisomer, but each was embedded from its
    own SMILES, so their reference conformers are mirror images. A non-zero
    delta here has two explanations and the pair cannot settle the question.
    """
    pair = mk("a", 2.0, 0.8, se="correct", sd="flipped", re=EUT, rd=EUT)
    assert pair.same_realized_stereochemistry
    assert not pair.same_reference_conformer
    assert not pair.pose_channel_isolated
    assert pair.conditional_state == "confounded_by_conformer"


def test_pose_channel_isolated_requires_both_channels_matched():
    pair = mk("a", 2.0, 0.8, se="correct", sd="flipped", re=EUT, rd=EUT,
              ce="shared", cd="shared")
    assert pair.pose_channel_isolated
    assert pair.conditional_state == "pose_channel_isolated"


def test_differing_stereochemistry_is_its_own_state():
    """Both members built as requested, so they are mirror images."""
    pair = mk("a", 2.0, 1.0, se="correct", sd="correct", re=EUT, rd=DIS,
              ce="shared", cd="shared")
    assert not pair.same_realized_stereochemistry
    assert pair.conditional_state == "stereochemistry_differs"


def test_summarize_splits_the_three_conditional_states():
    pairs = [
        mk("differs", 2.0, 1.0, se="correct", sd="correct", re=EUT, rd=DIS),
        mk("confounded", 2.0, 0.8, se="correct", sd="flipped", re=EUT, rd=EUT),
        mk("isolated", 2.0, 0.4, se="correct", sd="flipped", re=EUT, rd=EUT,
           ce="shared", cd="shared"),
    ]
    s = summarize(pairs, threshold=0.1)
    assert s["n_by_conditional_state"] == {
        "stereochemistry_differs": 1,
        "confounded_by_conformer": 1,
        "pose_channel_isolated": 1,
    }
    assert s["mean_abs_delta_pred_by_state"]["confounded_by_conformer"] == pytest.approx(0.8)
    assert s["n_pose_channel_isolated"] == 1
    assert s["mean_abs_delta_pred_isolated"] == pytest.approx(0.4)


def test_isolated_delta_is_none_without_a_substitution_arm():
    """The default for an ordinary run, and it must not read as 'no effect'."""
    s = summarize(
        [mk("a", 2.0, 1.0, se="correct", sd="flipped", re=EUT, rd=EUT)], threshold=0.1
    )
    assert s["n_pose_channel_isolated"] == 0
    assert s["mean_abs_delta_pred_isolated"] is None


def test_same_stereochemistry_compares_realized_structures():
    # Regression: this used to test `status_a == status_b`, which is exactly
    # inverted for an enantiomeric pair. Both members built as requested means
    # mirror images -- NOT the same stereoisomer.
    assert not mk("a", 2.0, 1.0, se="correct", sd="correct",
                  re=EUT, rd=DIS).same_realized_stereochemistry
    assert not mk("b", 2.0, 1.0, se="flipped", sd="flipped",
                  re=DIS, rd=EUT).same_realized_stereochemistry
    # One correct and one flipped converge on the same stereoisomer.
    assert mk("c", 2.0, 1.0, se="correct", sd="flipped",
              re=EUT, rd=EUT).same_realized_stereochemistry
    assert mk("d", 2.0, 1.0, se="flipped", sd="correct",
              re=DIS, rd=DIS).same_realized_stereochemistry


def test_same_stereochemistry_needs_a_realized_structure():
    # Absent realized structures must not read as agreement.
    assert not mk("a", 2.0, 1.0, re="", rd="").same_realized_stereochemistry


def test_key_conditional_reported_for_converged_pairs():
    # Measure the conditional without assuming that the same stereoisomer
    # implies the same pose or affinity.
    pairs = [mk("a", 2.0, 0.8, se="correct", sd="flipped", re=EUT, rd=EUT)]
    s = summarize(pairs, threshold=0.1)
    assert s["n_same_realized_stereochemistry"] == 1
    assert s["mean_abs_delta_pred_same_stereochemistry"] == pytest.approx(0.8)


def test_conditional_is_none_when_no_pair_converges():
    s = summarize([mk("a", 2.0, 1.0, re=EUT, rd=DIS)], threshold=0.1)
    assert s["n_same_realized_stereochemistry"] == 0
    assert s["mean_abs_delta_pred_same_stereochemistry"] is None


# --- per-pair gating -------------------------------------------------------
# The measured noise floor ran from 0.038 to 0.556 pAct across three ligands.
# One pooled threshold across targets that far apart is wrong in both
# directions at once, and these tests pin down both directions.

from stereobench.metrics import PairGate, gate_by_pair, pooled_sigma


def rep(chem, de, dp, n=1):
    """`n` replicate Pairs of one chemistry pair, all with predicted delta `dp`."""
    return [
        Pair(f"{chem}__r{i}", exp_eutomer=de, exp_distomer=0.0,
             pred_eutomer=dp, pred_distomer=0.0,
             stereo_eutomer="correct", stereo_distomer="flipped",
             realized_eutomer=EUT, realized_distomer=DIS, chemistry_id=chem)
        for i in range(n)
    ]


def test_pooled_sigma_combines_variances_not_stdevs():
    """The mean of stdevs understates the floor, worst when inputs disagree."""
    assert pooled_sigma([0.2, 0.2]) == pytest.approx(0.2)
    # 0.038 and 0.556, the real spread between two of the measured ligands.
    quiet, loud = 0.038, 0.556
    assert pooled_sigma([quiet, loud]) > (quiet + loud) / 2
    with pytest.raises(ValueError):
        pooled_sigma([])


def test_the_threshold_tightens_with_replicates():
    """Replicates are what buy resolution; a single-run gate throws that away."""
    single = PairGate("p", n_replicates=1, sigma=0.25, delta_pred=0.4, delta_exp=0.4)
    six = PairGate("p", n_replicates=6, sigma=0.25, delta_pred=0.4, delta_exp=0.4)
    assert single.threshold == pytest.approx(0.707, abs=1e-3)
    assert six.threshold == pytest.approx(0.289, abs=1e-3)
    # The same 0.44-ish effect the 'middle' band actually contains: invisible
    # at one replicate, resolved at six. This is the design consequence.
    assert not single.resolved
    assert six.resolved


def test_a_quiet_pair_is_not_buried_by_a_noisy_one():
    """The masking this exists to prevent.

    Two pairs, six replicates each. The quiet one has a small but clean
    effect; the loud one is pure spread. A pooled floor judges both by their
    average and calls the real effect noise.
    """
    pairs = rep("quiet", 0.30, 0.30, n=6) + rep("loud", 0.30, 0.30, n=6)
    gates = {g.chemistry_id: g for g in
             gate_by_pair(pairs, {"quiet": 0.04, "loud": 0.56})}

    assert gates["quiet"].resolved          # own floor 0.046
    assert not gates["loud"].resolved       # own floor 0.647
    # Pooled, both would have been judged against the same number and the
    # quiet pair's real effect would have gone the same way as the noise.
    pooled = 2 * pooled_sigma([0.04, 0.56]) * (2 / 6) ** 0.5
    assert abs(gates["quiet"].delta_pred) < pooled


def test_an_unresolved_pair_has_no_sign():
    """Reading a direction off noise would manufacture ~50% accuracy."""
    gate = PairGate("p", n_replicates=4, sigma=0.5, delta_pred=0.01, delta_exp=2.0)
    assert not gate.resolved
    assert gate.sign_correct is None
    # Resolved but the experiment itself is flat: also unscoreable.
    flat = PairGate("p", n_replicates=4, sigma=0.01, delta_pred=0.5, delta_exp=0.0)
    assert flat.resolved and flat.sign_correct is None
    wrong = PairGate("p", n_replicates=4, sigma=0.01, delta_pred=-0.5, delta_exp=2.0)
    assert wrong.resolved and wrong.sign_correct is False


def test_a_pair_without_a_measured_sigma_is_skipped_not_borrowed():
    """Lending a floor is how the masking gets back in through the side door."""
    pairs = rep("has_sigma", 1.0, 1.0, n=3) + rep("no_sigma", 1.0, 1.0, n=3)
    gates = gate_by_pair(pairs, {"has_sigma": 0.1})
    assert [g.chemistry_id for g in gates] == ["has_sigma"]


def test_replicates_are_averaged_and_ambiguous_ones_dropped():
    pairs = rep("p", 1.0, 0.6, n=2) + rep("p", 1.0, 0.2, n=1)
    ambiguous = Pair("p__bad", exp_eutomer=1.0, exp_distomer=0.0,
                     pred_eutomer=99.0, pred_distomer=0.0,
                     stereo_eutomer="ambiguous", stereo_distomer="correct",
                     realized_eutomer=EUT, realized_distomer=DIS, chemistry_id="p")
    gate, = gate_by_pair(pairs + [ambiguous], {"p": 0.1})
    assert gate.n_replicates == 3
    assert gate.delta_pred == pytest.approx((0.6 + 0.6 + 0.2) / 3)
