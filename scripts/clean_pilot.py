"""Clean data/pairs/pilot.csv in place, and say exactly what changed.

A script rather than a hand edit, because the pair set is the experiment's
input and a silent change to it is indistinguishable from a result. Rerunning
this on a clean file is a no-op.

Four passes:

1. **Desalt.** A multi-fragment SMILES carries a counter-ion that is not the
   ligand. Boltz would be asked to bind the salt, and `affinity_atom_count`
   would count its atoms against the ligand size limit.

2. **Regroup.** `group` is recomputed from `delta_pact` through
   `curate.measured_groups`, the one definition `build_run.stratified_take`
   samples against. The shipped file predates the middle band and forced every
   pair into `near_zero` or `tail`, so a stratified sample asked for bands the
   table did not actually have.

3. **Deduplicate.** The same two compounds can appear under several assay ids.
   Keeping both counts one piece of chemistry twice, which quietly doubles its
   weight in every mean. The best-evidenced row wins.

4. **Cap per target+assay.** One assay contributed 17 pairs, 6.5% of the set.
   A per-assay cap bounds how much any single protocol -- and any single
   protocol's systematic error -- can move the result.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem

from stereobench.boltz_io import AFFINITY_RECOMMENDED_MAX_ATOMS, affinity_atom_count
from stereobench.curate import measured_groups
from stereobench.stereo import classify_pair

# One protocol should not dominate the set. 3 keeps every target while cutting
# the worst concentration (17 pairs from one assay) by more than fivefold.
DEFAULT_CAP = 3


def desalt(smiles: str) -> str:
    """The largest fragment, canonicalised. Single-fragment input is unchanged."""
    if "." not in smiles:
        return smiles
    fragments = [Chem.MolFromSmiles(part) for part in smiles.split(".")]
    if any(fragment is None for fragment in fragments):
        raise ValueError(f"unparseable fragment in {smiles!r}")
    largest = max(fragments, key=lambda m: m.GetNumHeavyAtoms())
    return Chem.MolToSmiles(largest)


def clean(
    pairs: pd.DataFrame, cap: int, *, drop_incomplete: bool = True
) -> tuple[pd.DataFrame, dict]:
    out = pairs.copy()
    report: dict[str, object] = {"rows_in": len(out)}

    desalted = out.eutomer_smiles.map(desalt), out.distomer_smiles.map(desalt)
    report["desalted"] = int(
        (desalted[0] != out.eutomer_smiles).sum() + (desalted[1] != out.distomer_smiles).sum()
    )
    out["eutomer_smiles"], out["distomer_smiles"] = desalted

    # Desalting changes the atom count, and the atom count gates the run.
    out["n_atoms"] = [
        max(affinity_atom_count(e), affinity_atom_count(d))
        for e, d in zip(out.eutomer_smiles, out.distomer_smiles)
    ]
    out["within_recommended_atoms"] = out.n_atoms <= AFFINITY_RECOMMENDED_MAX_ATOMS

    # Recheck the stereo relationship from the SMILES rather than trusting the
    # stored label -- both because desalting can change it and because the
    # stored label can simply be wrong.
    out["relationship"] = [
        classify_pair(e, d) for e, d in zip(out.eutomer_smiles, out.distomer_smiles)
    ]
    report["relationship_changed"] = int((out.relationship != pairs.relationship).sum())

    # `incomplete_stereo` is a rejection, not a relationship: at least one
    # member leaves a stereocentre unspecified, so the pair is not a verified
    # enantiomer pair and the quantity compared is not the quantity named.
    # `requalify.py` and `curate.requalify` both reject these at curation time;
    # `build_run.py` does not filter, so any left here reach a GPU run labelled
    # as though they had been checked.
    incomplete = out.relationship == "incomplete_stereo"
    report["incomplete_stereo"] = int(incomplete.sum())
    if drop_incomplete:
        out = out[~incomplete]
    report["other_non_enantiomers"] = int(
        (~out.relationship.isin(["enantiomers", "incomplete_stereo"])).sum()
    )

    regrouped = measured_groups(out.delta_pact).astype(str)
    report["regrouped"] = int((regrouped != out.group).sum())
    report["group_counts"] = regrouped.value_counts().to_dict()
    out["group"] = regrouped

    # Best-evidenced row wins a tie: most shared assays, then most measurements.
    out["_compounds"] = [
        "__".join(sorted((e, d)))
        for e, d in zip(out.eutomer_chembl_id, out.distomer_chembl_id)
    ]
    before = len(out)
    out = (
        out.sort_values(["n_shared_assays", "n_measurements"], ascending=False)
        .drop_duplicates(subset="_compounds", keep="first")
        .drop(columns="_compounds")
    )
    report["deduplicated"] = before - len(out)

    before = len(out)
    out = out.groupby(["target_chembl_id", "assay_chembl_id"], group_keys=False).head(cap)
    report["capped"] = before - len(out)

    out = out.sort_values(["group", "target_chembl_id", "pair_id"]).reset_index(drop=True)
    report["rows_out"] = len(out)
    report["targets_out"] = out.target_chembl_id.nunique()
    return out, report


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", default="data/pairs/pilot.csv", type=Path)
    ap.add_argument("--out", type=Path, default=None, help="defaults to --pairs")
    ap.add_argument("--cap", type=int, default=DEFAULT_CAP)
    ap.add_argument(
        "--keep-incomplete",
        action="store_true",
        help="keep pairs with an unspecified stereocentre (curation rejects these)",
    )
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    pairs = pd.read_csv(args.pairs)
    cleaned, report = clean(
        pairs, args.cap, drop_incomplete=not args.keep_incomplete
    )

    for key, value in report.items():
        print(f"{key:22s} {value}")

    if args.dry_run:
        print("\ndry run, nothing written")
        return

    destination = args.out or args.pairs
    cleaned.to_csv(destination, index=False)
    print(f"\nwrote {destination}")


if __name__ == "__main__":
    main()
