"""Prepare three audited pilot candidates; network responses are cached and saved."""
import json
import urllib.request
from dataclasses import asdict
from pathlib import Path

from stereobench.curate import candidates, requalify, ChemblClient, write_pairs

ROOT = Path(__file__).resolve().parents[1]
SELECTED = ["FAM_4615aa7d5f", "FAM_e3f310121f", "FAM_0fc59e0d5e"]


def main():
    out = ROOT / "data/pilot"
    out.mkdir(parents=True, exist_ok=True)
    source = ROOT / "data/external/stereoatlas"
    client = ChemblClient(ROOT / ".cache/chembl")
    chosen = []
    targets = {}
    audit = {}
    for cand in candidates(source / "FAMILY_MINMAX_FOLD.csv", source / "TRUE_ISOMER_LITERATURE_CLEAN.csv"):
        if cand.family_id not in SELECTED or cand.target_chembl_id not in {"CHEMBL2288", "CHEMBL1902"}:
            continue
        pair, reason = requalify(cand, client)
        if pair is None:
            raise ValueError(f"Pilot candidate {cand.family_id}: {reason}")
        target = client._get(f"target/{pair.target_chembl_id}", {})
        if target["target_type"] != "SINGLE PROTEIN" or len(target["target_components"]) != 1:
            raise ValueError("Pilot requires one protein component")
        assay = client._get(f"assay/{pair.assay_chembl_id}", {})
        records = client.activities([pair.eutomer_chembl_id, pair.distomer_chembl_id], pair.activity_type, pair.target_chembl_id)
        records = [r for r in records if r["assay_chembl_id"] == pair.assay_chembl_id]
        audit[pair.pair_id] = {"candidate": asdict(cand), "assay": assay, "activities": records, "target": target}
        audit[pair.pair_id]["document"] = client._get(f"document/{assay['document_chembl_id']}", {})
        accession = pair.target_uniprot
        if accession not in targets:
            url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
            with urllib.request.urlopen(url, timeout=60) as resp:
                uniprot = json.load(resp)
            targets[accession] = {"sequence": uniprot["sequence"]["value"], "source": url,
                                  "entry_audit": uniprot["entryAudit"], "construct": "full canonical sequence"}
        chosen.append(pair)
        print(pair.pair_id, pair.relationship, pair.delta_pact, assay.get("description"), flush=True)
    chosen.sort(key=lambda p: SELECTED.index(p.pair_id.split(":")[0]))
    write_pairs(chosen, out / "pairs.csv")
    (out / "manifest.json").write_text(json.dumps({"pairs": [asdict(p) for p in chosen], "targets": targets,
        "seeds": [11, 29, 47], "steering": [False, True], "msa_mode": "single_sequence",
        "purpose": "Instrumentation pilot; single-sequence baseline, not final benchmark"}, indent=2) + "\n")
    (out / "provenance.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    main()
