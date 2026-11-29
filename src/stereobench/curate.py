"""Turn the StereoAtlas archive into a pair set that satisfies SCHEMA.md.

Two stages, split because the first is free and the second is not.

Stage 1 (`candidates`, local): join the family-level fold table to the
per-member table. StereoAtlas's fold tables name each pair's two members only
as stereo-descriptor strings (`R,R,S`), so `TRUE_ISOMER_LITERATURE_CLEAN.csv`
is required to turn those into ChEMBL ids. Note that the archive's other
per-member file, `MIXED_SINGLE_FAMILIES.csv`, carries a SMILES column but
describes families where only ONE stereoform was tested -- its family-id space
is disjoint from the fold tables. See data/external/SOURCES.md.

Stage 2 (`requalify`, network): ask ChEMBL for the things StereoAtlas does not
record -- the assay id, the activity qualifier, and the isomeric SMILES. All
three come from one `activity` query per pair, which also carries `pchembl_value`
so pAct needs no arithmetic here.

The stage-2 filters are the whole point. StereoAtlas groups by target + organism
+ metric, which is NOT the same assay; cross-lab IC50 variance can exceed the
stereochemical effect being measured. Most candidates do not survive.
"""

from __future__ import annotations

import csv
import json
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from dataclasses import dataclass, asdict
from pathlib import Path

from . import boltz_io, stereo

CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"

# Both values must land in here, in nM. Upstream carries a handful of
# "inactive at max concentration" values recorded as measurements -- the worst
# observed is 1.9e19 nM, which is 1e10 molar.
PLAUSIBLE_NM = (1e-4, 1e7)

# Provisional experimental-effect groups in pAct (log10) units. Review before
# dataset release; these are distinct from prediction-noise thresholds.
TAIL_MIN_DELTA = 1.0
NEAR_ZERO_MAX_DELTA = 0.3


@dataclass(frozen=True)
class Candidate:
    """A pair StereoAtlas proposes, before ChEMBL has been consulted."""

    family_id: str
    target_chembl_id: str
    activity_type: str
    potent_chembl_id: str
    weak_chembl_id: str
    tier: str
    fold_difference: float
    n_stereocentres: int


@dataclass(frozen=True)
class Pair:
    """One row of the curated set. Columns follow data/pairs/SCHEMA.md."""

    pair_id: str
    relationship: str
    target_chembl_id: str
    target_uniprot: str
    assay_chembl_id: str
    activity_type: str
    eutomer_smiles: str
    distomer_smiles: str
    eutomer_chembl_id: str
    distomer_chembl_id: str
    eutomer_pact: float
    distomer_pact: float
    delta_pact: float
    n_stereocenters: int
    group: str


def candidates(fold_csv: Path, members_csv: Path) -> list[Candidate]:
    """Stage 1. Join the fold table to the per-member table, locally.

    Rows are dropped when either value is implausible or when the two
    stereo-descriptor strings do not resolve to two distinct ChEMBL ids.
    """
    members: dict[str, dict[str, str]] = defaultdict(dict)
    for row in _rows(members_csv):
        members[row["stereochemical_family_id"]][row["stereochemical_variant"]] = row[
            "compound_chembl_id"
        ]

    out: list[Candidate] = []
    for row in _rows(fold_csv):
        lo, hi = _float(row["min_value"]), _float(row["max_value"])
        if lo is None or hi is None:
            continue
        if not (_plausible(lo) and _plausible(hi)):
            continue
        fam = members.get(row["stereochemical_family_id"], {})
        potent = fam.get(row["min_variant"])
        weak = fam.get(row["max_variant"])
        if not potent or not weak or potent == weak:
            continue
        out.append(
            Candidate(
                family_id=row["stereochemical_family_id"],
                target_chembl_id=row["target_chembl_id"],
                activity_type=row["activity_type"],
                potent_chembl_id=potent,
                weak_chembl_id=weak,
                tier=row.get("classification") or row.get("stereoselectivity_class", ""),
                fold_difference=_float(row["fold_difference"]) or 0.0,
                n_stereocentres=len(row["min_variant"].split(",")),
            )
        )
    return out


def requalify(cand: Candidate, client: ChemblClient) -> tuple[Pair | None, str]:
    """Stage 2. Returns (pair, reason). `pair` is None iff the candidate failed.

    `reason` names the filter that rejected it, so the funnel can be reported
    rather than guessed at.
    """
    acts = client.activities(
        [cand.potent_chembl_id, cand.weak_chembl_id], cand.activity_type,
        cand.target_chembl_id,
    )
    # Check returned records too: shared assays for another target must never
    # acquire the candidate's target label, including when reading cached data.
    acts = [rec for rec in acts
            if rec.get("target_chembl_id") == cand.target_chembl_id
            and rec.get("standard_type") == cand.activity_type]

    shared = _shared_assays(acts, cand.potent_chembl_id, cand.weak_chembl_id)
    if not shared:
        return None, "no_shared_assay"

    # Prefer the assay with the most records, as a weak proxy for the better
    # characterised measurement.
    assay_id, (a_rec, b_rec) = max(shared.items(), key=lambda kv: len(kv[1][0]) + len(kv[1][1]))
    a, b = _best_record(a_rec), _best_record(b_rec)
    if a is None or b is None:
        return None, "censored_or_invalid"

    smiles_a, smiles_b = a["canonical_smiles"], b["canonical_smiles"]
    if not smiles_a or not smiles_b:
        return None, "missing_smiles"

    # `incomplete_stereo` is the common one and is reported separately: ChEMBL
    # carries plenty of partially-specified structures, and an undefined centre
    # means there is no requested configuration to verify a prediction against.
    relationship = stereo.classify_pair(smiles_a, smiles_b)
    if relationship == "incomplete_stereo":
        return None, "incomplete_stereo"
    if relationship not in ("enantiomers", "diastereomers"):
        return None, f"not_a_stereo_pair:{relationship}"

    try:
        if max(boltz_io.affinity_atom_count(s) for s in (smiles_a, smiles_b)) > (
            boltz_io.AFFINITY_MAX_ATOMS
        ):
            return None, "over_atom_limit"
    except ValueError:
        return None, "unparseable_smiles"

    pact_a, pact_b = _float(a["pchembl_value"]), _float(b["pchembl_value"])
    if pact_a is None or pact_b is None:
        return None, "no_pchembl_value"

    # Eutomer is the more potent member by construction, per SCHEMA.md, so the
    # ordering comes from the ChEMBL values rather than from StereoAtlas's.
    if pact_b > pact_a:
        a, b = b, a
        smiles_a, smiles_b = smiles_b, smiles_a
        pact_a, pact_b = pact_b, pact_a

    delta = pact_a - pact_b
    return (
        Pair(
            pair_id=f"{cand.family_id}:{assay_id}",
            relationship=relationship,
            target_chembl_id=cand.target_chembl_id,
            target_uniprot=client.uniprot(cand.target_chembl_id),
            assay_chembl_id=assay_id,
            activity_type=cand.activity_type,
            eutomer_smiles=smiles_a,
            distomer_smiles=smiles_b,
            eutomer_chembl_id=a["molecule_chembl_id"],
            distomer_chembl_id=b["molecule_chembl_id"],
            eutomer_pact=pact_a,
            distomer_pact=pact_b,
            delta_pact=delta,
            n_stereocenters=cand.n_stereocentres,
            group=_group(delta),
        ),
        "ok",
    )


class ChemblClient:
    """Minimal cached ChEMBL REST client. One JSON file per request on disk.

    Caching is not an optimisation: the pass is a few hundred requests and gets
    re-run every time a filter changes.
    """

    def __init__(self, cache_dir: Path, *, delay: float = 0.2):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.delay = delay

    def activities(
        self, molecule_ids: list[str], activity_type: str, target_chembl_id: str
    ) -> list[dict]:
        """Activity records for these molecules, metric and target, paginated."""
        params = {
            "molecule_chembl_id__in": ",".join(molecule_ids),
            "standard_type": activity_type,
            "target_chembl_id": target_chembl_id,
            "limit": 1000,
        }
        return self._paged("activity", params, "activities")

    def uniprot(self, target_chembl_id: str) -> str:
        """First UniProt accession for a target, or '' if it has none."""
        data = self._get(f"target/{target_chembl_id}", {})
        for comp in data.get("target_components") or []:
            acc = comp.get("accession")
            if acc:
                return acc
        return ""

    def _paged(self, endpoint: str, params: dict, key: str) -> list[dict]:
        out: list[dict] = []
        offset = 0
        while True:
            data = self._get(endpoint, {**params, "offset": offset})
            batch = data.get(key) or []
            out.extend(batch)
            meta = data.get("page_meta") or {}
            if not meta.get("next"):
                break
            offset += len(batch) or 1
        return out

    def _get(self, endpoint: str, params: dict) -> dict:
        query = urllib.parse.urlencode(params)
        path = self.cache_dir / (_cache_name(endpoint, query) + ".json")
        if path.exists():
            return json.loads(path.read_text())
        url = f"{CHEMBL_API}/{endpoint}.json" + (f"?{query}" if query else "")
        req = urllib.request.Request(url, headers={"User-Agent": "stereobench/0.1"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = json.loads(resp.read().decode())
        path.write_text(json.dumps(data))
        time.sleep(self.delay)
        return data


def write_pairs(pairs: list[Pair], path: Path) -> None:
    fields = list(Pair.__dataclass_fields__)
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for p in pairs:
            writer.writerow(asdict(p))


# -- internals ---------------------------------------------------------------


def _rows(path: Path):
    with Path(path).open(newline="") as fh:
        yield from csv.DictReader(fh)


def _float(value) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _plausible(nm: float) -> bool:
    return PLAUSIBLE_NM[0] <= nm <= PLAUSIBLE_NM[1]


def _shared_assays(
    acts: list[dict], id_a: str, id_b: str
) -> dict[str, tuple[list[dict], list[dict]]]:
    """Assays in which BOTH members were measured.

    This is the same-assay requirement. StereoAtlas's grouping (same target,
    organism and metric) does not imply it.
    """
    by_assay: dict[str, tuple[list[dict], list[dict]]] = defaultdict(lambda: ([], []))
    for rec in acts:
        assay = rec.get("assay_chembl_id")
        mol = rec.get("molecule_chembl_id")
        if not assay:
            continue
        if mol == id_a:
            by_assay[assay][0].append(rec)
        elif mol == id_b:
            by_assay[assay][1].append(rec)
    return {k: v for k, v in by_assay.items() if v[0] and v[1]}


def _best_record(records: list[dict]) -> dict | None:
    """An uncensored, QC-clean record, or None.

    A qualified value (`>`, `<`) is not a measurement of the thing we are
    comparing, and these are the likeliest source of the implausible
    fold-differences in archive-scale chirality datasets.
    """
    for rec in records:
        if rec.get("standard_relation") != "=":
            continue
        if rec.get("data_validity_comment"):
            continue
        if rec.get("pchembl_value") in (None, "", "None"):
            continue
        return rec
    return None


def _group(delta_pact: float) -> str:
    if delta_pact >= TAIL_MIN_DELTA:
        return "tail"
    if delta_pact <= NEAR_ZERO_MAX_DELTA:
        return "near_zero"
    return "mid"


def _cache_name(endpoint: str, query: str) -> str:
    import hashlib

    stem = endpoint.replace("/", "_")
    return f"{stem}_{hashlib.sha1(query.encode()).hexdigest()[:16]}"
