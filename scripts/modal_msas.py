"""Generate the per-target MSAs on Modal, because Boltz is importable there.

`fetch_msas.py` is the real implementation and the reasoning for why a shared
per-target alignment is required at all lives in its docstring. This is the
same thing run somewhere else, for one practical reason: `run_mmseqs2` ships
inside Boltz, Boltz pulls in torch, and the local venv has neither. The Modal
image built for the GPU runs already has both.

So the remote function here is a shim around an HTTP call to a public MSA
server. It needs no GPU and runs on two CPU cores for pennies; the alignment
work happens on api.colabfold.com, not on the container.

Writes each alignment twice, on purpose:

  the volume    at /data/msa/<target>.csv, which is where the GPU runs read it
  locally       at --out/<target>.csv, which is where `build_noise_floor.py`
                and `build_run.py` look when deciding whether a target has a
                cached alignment to point its YAMLs at

Targets come from a manifest's `target_chembl_id` column rather than being
re-selected here. Selection is `build_run.select_pairs`' job, and a target
fetched but unused wastes a query on a free academic service while a target
used but unfetched silently falls back to --use_msa_server -- the failure the
cache exists to prevent.

Usage:
    # 1. build without --msa-dir, to learn which targets the run needs
    PYTHONPATH=src .venv/bin/python scripts/build_noise_floor.py
    # 2. fetch their alignments
    modal run scripts/modal_msas.py --manifest runs/noise_floor/manifest.csv
    # 3. rebuild, so the YAMLs carry msa: lines
    PYTHONPATH=src .venv/bin/python scripts/build_noise_floor.py --msa-dir data/msa
"""

import json
import sys
from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parents[1]

# The shared config has to come from `src/`, never from a sibling script:
# `modal run` uploads this file alone, so the container has no
# scripts/modal_mechanistic.py to import and would crash-loop on startup.
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from stereobench.modal_app import MSA, image, volume  # noqa: E402

app = modal.App("cs279-boltz-msas")


@app.function(
    image=image,
    cpu=2,
    memory=4096,
    # The server queues. A cold queue on a long chain can sit for a while, and
    # being killed at minute ten wastes the queue position as well as the call.
    timeout=3600,
    volumes={"/data": volume},
)
def fetch_one(target: str, sequence: str, host_url: str) -> int:
    """One target's alignment, written to the volume. Returns its row count."""
    from boltz.data import const
    from boltz.data.msa.mmseqs2 import run_mmseqs2

    from stereobench.runner_io import msa_filename, write_msa_csv

    destination = Path(MSA) / msa_filename(target)
    destination.parent.mkdir(parents=True, exist_ok=True)

    # Single chain: no pairing step, matching main.py's len(data) == 1 path.
    unpaired = run_mmseqs2(
        [sequence],
        str(destination.parent / f"{target}_tmp"),
        use_env=True,
        use_pairing=False,
        host_url=host_url,
    )

    # a3m comes back as alternating header/sequence lines.
    rows = unpaired[0].strip().splitlines()[1::2][: const.max_msa_seqs]
    if not rows:
        raise RuntimeError(f"the MSA server returned no alignment for {target}")
    write_msa_csv(rows, destination)
    volume.commit()
    return len(rows)


def targets_from_manifest(manifest: Path) -> list[str]:
    """Distinct `target_chembl_id`s, in the order the manifest lists them."""
    import csv

    ordered, seen = [], set()
    for row in csv.DictReader(manifest.open()):
        target = (row.get("target_chembl_id") or "").strip()
        if target and target not in seen:
            seen.add(target)
            ordered.append(target)
    if not ordered:
        raise SystemExit(
            f"{manifest} has no target_chembl_id values; nothing to fetch"
        )
    return ordered


@app.local_entrypoint()
def main(
    manifest: str,
    sequences: str = "data/pairs/target_sequences.json",
    out: str = "data/msa",
    host_url: str = "https://api.colabfold.com",
    force: bool = False,
):
    from stereobench.runner_io import msa_filename

    known = json.loads(Path(sequences).read_text())
    wanted = targets_from_manifest(Path(manifest))

    absent = [t for t in wanted if t not in known]
    if absent:
        raise SystemExit(
            f"{len(absent)} target(s) have no sequence in {sequences}: "
            f"{', '.join(absent)}\nRun scripts/fetch_sequences.py first."
        )

    out_dir = Path(out)
    out_dir.mkdir(parents=True, exist_ok=True)

    todo = [
        t for t in wanted
        if force or not (out_dir / msa_filename(t)).exists()
    ]
    cached = len(wanted) - len(todo)
    print(f"{len(wanted)} target(s) needed, {cached} already local, fetching {len(todo)}")
    if not todo:
        return

    calls = [
        (target, fetch_one.spawn(target, known[target], host_url))
        for target in todo
    ]

    failed = []
    for target, call in calls:
        try:
            rows = call.get()
        except Exception as exc:  # noqa: BLE001 - one bad target must not sink the rest
            print(f"  {target}: FAILED ({exc})")
            failed.append(target)
            continue

        name = msa_filename(target)
        local = out_dir / name
        with local.open("wb") as fh:
            for chunk in volume.read_file(f"{MSA.removeprefix('/data/')}/{name}"):
                fh.write(chunk)
        print(f"  {target}: {rows} sequences -> {local}")

    if failed:
        raise SystemExit(
            f"\n{len(failed)} target(s) have no alignment: {', '.join(failed)}\n"
            "Rebuilding now would leave their inputs without an msa: line and "
            "send them to --use_msa_server, which is the difference this cache "
            "exists to remove. Re-run this script before building."
        )

    print(f"\nwrote {len(calls)} alignment(s) into {out_dir} and onto the volume")
    print(f"Now rebuild with --msa-dir {out_dir} so every arm points at the same file.")
