"""Paired metrics.

Everything is in pAct space (higher = stronger) so predicted and experimental
differences carry the same sign convention. Boltz's pred_value runs the other
way, so convert with Affinity.pic50 before coming in here.

The headline question is a null -- does |predicted delta| collapse to zero --
and a null needs a noise floor or it cannot be read. Measure variation across
recorded seeds for identical inputs: see noise_sigma.

A correction to the original design
-----------------------------------
This module once claimed that a non-zero delta under matched realized geometry
proved the affinity number came from somewhere other than the coordinates.
That inference does not hold, and the reason is in `stereobench.conformer`:
stereochemistry reaches the model through TWO coordinate channels, not one.
Besides the predicted pose there is `ref_pos`, the ETKDG reference conformer
embedded from the input SMILES, which enters the atom encoder as pairwise
displacement vectors through a layer that is not reflection-invariant.

So when Boltz builds the same geometry for both members, their reference
conformers still differ -- they came from different SMILES. A non-zero delta
there has two live explanations and the original conditional cannot separate
them. `Pair` therefore tracks both channels, and the conditional is three-way:

- geometry differs            -> delta is expected; compare against experiment
- geometry matched, conformers differ -> AMBIGUOUS; the conformer may explain it
- both matched               -> a non-zero delta really does come from elsewhere

The third state is only reachable by substituting conformers deliberately (see
`conformer.build_crossover`), which is why the crossover arm is not optional.
"""

from __future__ import annotations

import statistics
from dataclasses import dataclass


@dataclass(frozen=True)
class Pair:
    """One eutomer/distomer pair. pAct values: higher = stronger."""

    pair_id: str
    exp_eutomer: float
    exp_distomer: float
    pred_eutomer: float
    pred_distomer: float
    # From stereo.compare(): correct | flipped | partial | ambiguous
    stereo_eutomer: str = "ambiguous"
    stereo_distomer: str = "ambiguous"
    # Canonical isomeric SMILES of what Boltz actually built for each member,
    # read off the predicted structure. The status strings above cannot stand
    # in for these: see same_realized_stereochemistry.
    realized_eutomer: str = ""
    realized_distomer: str = ""
    # Handedness of the ETKDG reference conformer each member was given, as a
    # tag such as "native" or "reflected". Defaults differ because, left alone,
    # Boltz embeds each member from its own SMILES and the two conformers are
    # mirror images -- the confound in its untreated state.
    conformer_eutomer: str = "native_eutomer"
    conformer_distomer: str = "native_distomer"
    # The chemistry pair this replicate belongs to. `pair_id` above is unique
    # per replicate, so it cannot group them; per-pair gating needs the
    # un-suffixed id to pool a pair's own replicates. Empty when unset, which
    # puts every pair in one anonymous group and reproduces the pooled view.
    chemistry_id: str = ""

    @property
    def delta_exp(self) -> float:
        return self.exp_eutomer - self.exp_distomer

    @property
    def delta_pred(self) -> float:
        return self.pred_eutomer - self.pred_distomer

    @property
    def same_realized_stereochemistry(self) -> bool:
        """True when Boltz built the SAME stereoisomer for both members.

        Compared on the realized structures, because the per-member verdicts
        cannot answer this. For an enantiomeric pair the two members request
        opposite configurations, so two `correct` predictions are mirror images
        -- different stereoisomers -- while one `correct` and one `flipped`
        converge on the same one. An earlier version of this property tested
        `status_a == status_b`, which was exactly inverted for enantiomers, and
        no combination of statuses answers it for diastereomers at all.

        Caveat, and it bounds what the conditional can claim: sharing every CIP
        label does NOT mean sharing coordinates. Two predictions can be the
        same stereoisomer and still differ in conformation, binding pose and
        protein contacts. A non-zero |delta_pred| here establishes neither
        stereo insensitivity nor geometry insensitivity. Isolating the
        coordinate pathway requires controlled coordinate substitutions with
        upstream representations held fixed, plus a measured noise floor.
        """
        return bool(self.realized_eutomer) and self.realized_eutomer == self.realized_distomer

    @property
    def same_reference_conformer(self) -> bool:
        """True when both members were given the same reference handedness.

        False for any ordinary run: Boltz embeds each member from its own
        SMILES, so their conformers are mirror images. Only a deliberate
        substitution makes this true.
        """
        return self.conformer_eutomer == self.conformer_distomer

    @property
    def pose_channel_isolated(self) -> bool:
        """Both stereo channels matched -- the conditional with teeth.

        When both members realized the SAME stereoisomer AND both saw the same
        reference conformer, every route by which stereochemistry could reach
        the affinity head has been equalised. A geometry-driven head must give
        |delta_pred| ~ 0 here. A non-zero delta is then genuinely unexplained
        by stereochemistry of any kind.

        Still bounded by the caveat on `same_realized_stereochemistry`: the
        same stereoisomer is not the same pose, so this does not equalise
        conformation, and a residual delta can still be shape rather than
        stereochemistry.
        """
        return self.same_realized_stereochemistry and self.same_reference_conformer

    @property
    def conditional_state(self) -> str:
        """Which of the three interpretive regimes this pair falls into.

        Keyed on realized STEREOCHEMISTRY, not on the per-member verdicts. The
        state was once called `geometry_differs` and tested `status_a ==
        status_b`, which is inverted for enantiomers: two `correct`
        predictions are mirror images, so the pair that test called matched is
        exactly the pair that is not.
        """
        if not self.same_realized_stereochemistry:
            return "stereochemistry_differs"
        if not self.same_reference_conformer:
            return "confounded_by_conformer"
        return "pose_channel_isolated"

    @property
    def usable(self) -> bool:
        return "ambiguous" not in (self.stereo_eutomer, self.stereo_distomer)


def noise_sigma(replicate_preds: list[float]) -> float:
    """Stdev of repeated runs of ONE input. The floor every delta is read against."""
    if len(replicate_preds) < 2:
        raise ValueError("need at least 2 replicates")
    return statistics.stdev(replicate_preds)


def pooled_sigma(sigmas: list[float]) -> float:
    """Combine per-input sigmas into one.

    Root-mean-square, not the arithmetic mean: sigmas are spreads, so they
    combine through their variances. The mean of stdevs underestimates, and it
    underestimates most when the inputs disagree -- which is exactly this
    dataset, where the measured floor ran from 0.038 to 0.556 across three
    ligands. A threshold built from the mean would be too permissive precisely
    where the noise is worst.
    """
    if not sigmas:
        raise ValueError("need at least one sigma")
    return (statistics.fmean(s * s for s in sigmas)) ** 0.5


@dataclass(frozen=True)
class PairGate:
    """One chemistry pair judged against its own noise, not the pooled floor.

    A single flat threshold across targets is the wrong instrument here. The
    measured floor varies by more than an order of magnitude between ligands,
    so a pooled 2-sigma gate is simultaneously too strict for the quiet targets
    (burying real effects that are small but clean) and too loose for the noisy
    ones (passing differences that are only spread). Each pair carries its own.
    """

    chemistry_id: str
    n_replicates: int
    # Single-run sigma for this pair's own inputs, pooled across its arms.
    sigma: float
    # Mean over replicates, eutomer - distomer, in pAct.
    delta_pred: float
    delta_exp: float

    @property
    def threshold(self) -> float:
        """2 sigma of a DIFFERENCE OF MEANS -- not of a single run.

        Two means of n replicates each, so the standard error of their
        difference is sigma * sqrt(2/n). Replicates are what buy resolution:
        at n=1 this is 2.83 sigma and most real effects here are invisible; by
        n=6 it is 1.15 sigma. Gating a replicate-averaged delta against a
        single-run 2 sigma would throw that away and under-call every pair.
        """
        return 2 * self.sigma * (2 / self.n_replicates) ** 0.5

    @property
    def resolved(self) -> bool:
        """Does the predicted difference clear this pair's own noise?"""
        return abs(self.delta_pred) > self.threshold

    @property
    def sign_correct(self) -> bool | None:
        """Direction agreement, or None when either side is flat.

        Only meaningful for a resolved pair; an unresolved delta has no
        trustworthy sign, so reading one off noise would manufacture a 50%
        accuracy out of nothing.
        """
        if not self.resolved or self.delta_exp == 0:
            return None
        return (self.delta_pred > 0) == (self.delta_exp > 0)


def gate_by_pair(pairs: list[Pair], sigma_by_pair: dict[str, float]) -> list[PairGate]:
    """One PairGate per chemistry pair, averaging that pair's replicates.

    `sigma_by_pair` maps a chemistry id to the single-run sigma measured from
    that pair's own replicate groups. A pair with no measured sigma is skipped
    rather than given the pooled one: substituting a borrowed floor is how a
    quiet target ends up judged by a noisy target's spread, which is the thing
    this function exists to prevent.
    """
    grouped: dict[str, list[Pair]] = {}
    for pair in pairs:
        if pair.usable:
            grouped.setdefault(pair.chemistry_id, []).append(pair)

    gates = []
    for chemistry_id, replicates in sorted(grouped.items()):
        sigma = sigma_by_pair.get(chemistry_id)
        if sigma is None:
            continue
        gates.append(
            PairGate(
                chemistry_id=chemistry_id,
                n_replicates=len(replicates),
                sigma=sigma,
                delta_pred=statistics.fmean(p.delta_pred for p in replicates),
                delta_exp=statistics.fmean(p.delta_exp for p in replicates),
            )
        )
    return gates


def sign_accuracy(pairs: list[Pair]) -> float | None:
    """Fraction of pairs whose predicted direction matches experiment."""
    scored = [p for p in pairs if p.delta_exp != 0 and p.delta_pred != 0]
    if not scored:
        return None
    hits = sum(1 for p in scored if (p.delta_pred > 0) == (p.delta_exp > 0))
    return hits / len(scored)


def flat_fraction(pairs: list[Pair], threshold: float) -> float | None:
    """Fraction of pairs the model calls effectively identical.

    `threshold` should come from noise_sigma, not be picked by hand.
    """
    if not pairs:
        return None
    return sum(1 for p in pairs if abs(p.delta_pred) <= threshold) / len(pairs)


def _mean_abs_delta_pred(pairs: list[Pair]) -> float | None:
    return statistics.fmean(abs(p.delta_pred) for p in pairs) if pairs else None


def summarize(pairs: list[Pair], threshold: float) -> dict:
    usable = [p for p in pairs if p.usable]
    same_stereo = [p for p in usable if p.same_realized_stereochemistry]
    by_state = {
        state: [p for p in usable if p.conditional_state == state]
        for state in (
            "stereochemistry_differs",
            "confounded_by_conformer",
            "pose_channel_isolated",
        )
    }
    isolated = by_state["pose_channel_isolated"]
    return {
        "n_pairs": len(pairs),
        "n_usable": len(usable),
        "n_ambiguous": len(pairs) - len(usable),
        "sign_accuracy": sign_accuracy(usable),
        "flat_fraction": flat_fraction(usable, threshold),
        "threshold": threshold,
        # Same realized stereoisomer, compared on the structures. Not a
        # geometry test -- see Pair.same_realized_stereochemistry.
        "n_same_realized_stereochemistry": len(same_stereo),
        "mean_abs_delta_pred_same_stereochemistry": _mean_abs_delta_pred(same_stereo),
        # The three-way conditional. Report all of it: the counts are what let
        # a reader see how much of the set actually supports an inference.
        "n_by_conditional_state": {k: len(v) for k, v in by_state.items()},
        "mean_abs_delta_pred_by_state": {
            k: _mean_abs_delta_pred(v) for k, v in by_state.items()
        },
        # The conditional with teeth, kept at top level because it is the
        # headline. None means no pair reached the isolated state -- which is
        # the default outcome without a conformer-substitution arm, and must
        # not be read as "no effect".
        "n_pose_channel_isolated": len(isolated),
        "mean_abs_delta_pred_isolated": _mean_abs_delta_pred(isolated),
        "mean_abs_delta_exp": (
            statistics.fmean(abs(p.delta_exp) for p in usable) if usable else None
        ),
        "mean_abs_delta_pred": _mean_abs_delta_pred(usable),
    }
