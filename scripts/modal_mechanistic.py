"""Run a generated manifest on Modal, with Checkpoint 3 capture on every arm.

`modal_pilot.py` runs a bespoke case list from `data/pilot/manifest.json`. The
mechanistic work is driven by generated manifests instead -- `build_run.py` for
the 2x2 crossover and `build_noise_floor.py` for the replicate arms -- and those
need two things the pilot runner never had to provide:

  substituted mols   A crossover arm names its ligand by a pseudo-CCD code and
                     Boltz resolves it against `<cache>/mols/<CODE>.pkl`. The
                     pickles have to be in the container's cache or Boltz
                     embeds its own conformer and the arm silently becomes its
                     own control.

  shared MSAs        Both members of a pair carry the identical protein, so a
                     per-run MSA server call introduces a difference that has
                     nothing to do with stereochemistry. `fetch_msas.py`
                     produces one alignment per target; it is uploaded once and
                     every arm for that target points at the same file.

What this adds over reading structures back afterwards is Checkpoint 3. The
affinity head scores coordinates that Boltz never writes to disk, so the CIF on
disk is a near-miss for the thing being measured. `capture.capture_forward`
hooks the head and records its actual input, and `capture.verify_run` turns
that into a stereo verdict per stage. `realized_stereo` in the results table is
the Checkpoint 3 verdict, not a re-read of the output file.

Results land in one CSV that `analyze.py --predictions` and
`read_noise_floor.py --predictions` both consume, so the GPU path and the
local path end in the same analysis.

Usage:
    modal run --detach scripts/modal_mechanistic.py \\
        --manifest runs/pilot/manifest.csv \\
        --mols runs/pilot/mols --msa-dir data/msa --out results/pilot.csv

Prefer `--detach`. Without it the app is tied to this process, and a dropped
local connection kills the whole run -- observed once as a `socket.gaierror`
on the app heartbeat about six rows into a 60-row job.

`--subdir` namespaces the run tree on the volume. Needed whenever two
manifests built from the same pair set are both run, because `build_run.py`
names a run after pair, arm and replicate and nothing else: the native arms of
a `--mode native` and a `--mode crossover` build collide exactly, same name
and seed with different inputs behind them. Leave it unset and the layout is
the historical one, so runs already on the volume keep resuming.
"""

import json
import sys
from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parents[1]

# `modal run` executes this file directly, so the imports below are not
# guaranteed to resolve without this. In the container they come from the
# image's own PYTHONPATH, which points at this same package.
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from stereobench.modal_app import CACHE, MOLS, MSA, image, volume  # noqa: E402

app = modal.App("cs279-boltz-mechanistic")


@app.function(
    image=image,
    gpu="A100-40GB",
    cpu=4,
    memory=32768,
    timeout=3600,
    max_containers=1,
    volumes={"/data": volume},
)
def predict_run(case: dict, subdir: str = "", mirror_probe: bool = False) -> dict:
    """One manifest row: predict, capture the affinity head, verify, report.

    `subdir` namespaces this run's directory on the volume. It is a separate
    parameter rather than a key in `case` on purpose: `case` is compared
    against the saved one to decide whether a finished run can be reused, so
    adding a key to it would make every report already on the volume compare
    unequal and stop resuming.
    """
    import subprocess
    import sys
    import time

    from stereobench.boltz_io import parse_affinity
    from stereobench.capture import summarize_mirror_probe, verify_run
    from stereobench.runner_io import run_root

    name = case["run_name"]
    root = Path(run_root(name, subdir))
    report_path = root / "report.json"
    if report_path.exists():
        saved = json.loads(report_path.read_text())
        # A reused run must be the same run. Seeds and YAML both matter.
        if saved.get("case") == case:
            if mirror_probe and "mirror_probe" not in saved:
                raise ValueError(
                    f"{name} already exists without mirror_probe data; pass --subdir "
                    f"(e.g. --subdir mirror_probe) so it gets its own tree under {root.parent}"
                )
            return saved
        raise ValueError(
            f"{name} already exists with a different case. Two manifests built "
            "from the same pairs share run names for the arms they have in "
            f"common; pass --subdir to give this one its own tree under "
            f"{root.parent}"
        )

    root.mkdir(parents=True, exist_ok=True)
    inp = root / f"{name}.yaml"
    inp.write_text(case["yaml"])
    result = root / f"boltz_results_{name}"

    cmd = [
        sys.executable, "-u", "-m", "stereobench.run_boltz",
        "--capture-dir", str(root / "capture"),
    ]
    if mirror_probe:
        cmd.append("--mirror-probe")
    cmd += [
        "predict", str(inp),
        "--out_dir", str(root),
        "--cache", CACHE,
        "--seed", str(case["boltz_seed"]),
        "--diffusion_samples", "1",
        "--diffusion_samples_affinity", "3",
        "--max_parallel_samples", "1",
        "--num_workers", "0",
        "--preprocessing-threads", "1",
        "--no_kernels",
        "--override",
    ]
    # Only when the manifest carried no cached alignment, and the caller opted
    # in locally. Without the flag the YAML has no msa at all and Boltz would
    # run single-sequence, which is a different model input, not a slower one.
    if case.get("use_msa_server"):
        cmd.append("--use_msa_server")
    started = time.monotonic()
    try:
        with (root / "run.log").open("w") as log:
            proc = subprocess.Popen(
                cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
            )
            for line in proc.stdout:
                print(line, end="", flush=True)
                log.write(line)
                log.flush()
            if proc.wait():
                raise RuntimeError(f"Boltz failed; see {root}/run.log")

        # Checkpoint 3: the coordinates the affinity head actually scored.
        # A substituted arm's reference mol is not in the run's own pickle --
        # Boltz resolved it from the cache, so point the verifier there too.
        report = verify_run(
            result,
            root / "capture",
            name,
            case["smiles"],
            mols_cache=Path(MOLS),
            ligand_code=case.get("ligand_code", ""),
        )
        affinity = parse_affinity(
            result / "predictions" / name / f"affinity_{name}.json"
        )
        report.update(
            case=case,
            pic50=affinity.pic50,
            affinity_pred_value=affinity.pred_value,
            elapsed_seconds=time.monotonic() - started,
        )
        if mirror_probe:
            report["mirror_probe"] = summarize_mirror_probe(root / "capture", name)
        report_path.write_text(json.dumps(report, indent=2) + "\n")
        return report
    finally:
        volume.commit()


@app.local_entrypoint()
def main(
    manifest: str,
    out: str,
    mols: str = "",
    msa_dir: str = "",
    limit: int = 0,
    allow_msa_server: bool = False,
    subdir: str = "",
    mirror_probe: bool = False,
):
    import csv

    # runner_io only, never boltz_io or preflight: this runs under the Modal
    # CLI's interpreter, which has neither rdkit nor pandas.
    from stereobench.runner_io import (
        missing_substituted_codes,
        rewrite_msa_path,
        run_root,
        unuploaded_msa_names,
    )

    # Fail here rather than inside 60 containers.
    run_root("probe", subdir)

    rows = list(csv.DictReader(Path(manifest).open()))
    if limit:
        rows = rows[:limit]

    # A substituted arm names its ligand by code. With no pickle behind it,
    # Boltz falls through to the canonical CCD dictionary and can score a
    # different molecule -- preflight.py catches this for a local cache, and
    # nothing caught it for the volume.
    pickles = sorted(Path(mols).glob("*.pkl")) if mols else []
    absent = missing_substituted_codes(
        (row.get("ligand_code", "") for row in rows), (p.stem for p in pickles)
    )
    if absent:
        raise SystemExit(
            f"{len(absent)} ligand code(s) have no .pkl to upload: "
            f"{', '.join(sorted(absent))}\nPass --mols pointing at the run's "
            "mols/ directory; without it these arms would silently run against "
            "whatever the CCD dictionary resolves those codes to."
        )

    # Both members of a pair carry the identical protein, so an arm that falls
    # back to the MSA server introduces a difference that is not stereochemical.
    without_msa = [row["run_name"] for row in rows if not (row.get("msa") or "")]
    if without_msa and not allow_msa_server:
        raise SystemExit(
            f"{len(without_msa)} input(s) carry no cached MSA, e.g. "
            f"{without_msa[0]}.\nRun scripts/modal_msas.py and rebuild with "
            "--msa-dir, or pass --allow-msa-server to let Boltz call the "
            "server per input (arms of one pair may then differ by MSA)."
        )

    # Every cached MSA the manifest names gets repointed at /data/msa/<name>
    # below. If this call is not uploading that file -- no --msa-dir, or a
    # directory missing one target's alignment -- the rewrite names a path that
    # does not exist in the container. Boltz then dies on the GPU, after the
    # weights have loaded and the clock has been running.
    alignments = sorted(Path(msa_dir).glob("*.csv")) if msa_dir else []
    unuploaded = unuploaded_msa_names(
        (row.get("msa") or "" for row in rows), (p.name for p in alignments)
    )
    if unuploaded:
        raise SystemExit(
            f"{len(unuploaded)} cached MSA(s) named by the manifest are not in "
            f"this upload: {', '.join(unuploaded)}\n"
            + (
                f"--msa-dir {msa_dir} holds {len(alignments)} .csv file(s)."
                if msa_dir
                else "Pass --msa-dir pointing at the directory that holds them."
            )
            + "\nWithout them the container has no such file and Boltz fails "
            "after the weights load."
        )

    uploads = [(pkl, f"{MOLS.removeprefix('/data/')}/{pkl.name}") for pkl in pickles]
    for alignment in alignments:
        uploads.append((alignment, f"{MSA.removeprefix('/data/')}/{alignment.name}"))
    if uploads:
        with volume.batch_upload(force=True) as batch:
            for local, remote in uploads:
                batch.put_file(local, remote)
        print(f"uploaded {len(uploads)} file(s) to the volume")

    cases = []
    for row in rows:
        local_msa = row.get("msa") or ""
        cases.append(
            {
                "run_name": row["run_name"],
                "boltz_seed": int(row["boltz_seed"]),
                "smiles": row["smiles"],
                # Empty for a native arm, which carries no substituted mol.
                "ligand_code": (row.get("ligand_code") or "").strip(),
                "use_msa_server": not local_msa,
                "yaml": rewrite_msa_path(
                    Path(row["yaml"]).read_text(),
                    f"{MSA}/{Path(local_msa).name}" if local_msa else None,
                ),
            }
        )
    print(f"queueing {len(cases)} run(s)")

    if subdir:
        print(f"runs land under /data/runs/{subdir}/")
    calls = [predict_run.spawn(case, subdir, mirror_probe) for case in cases]
    destination = Path(out)
    destination.parent.mkdir(parents=True, exist_ok=True)

    fields = [
        "run_name",
        "pred_pic50",
        "realized_stereo",
        "realized_smiles",
        "stereo_parsed_input",
        "stereo_reference_conformer",
        "stereo_initial",
        "elapsed_seconds",
    ]
    if mirror_probe:
        fields += ["delta_pic50_mirrored", "delta_pic50_far"]
    with destination.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for case, call in zip(cases, calls):
            report = call.get()
            # Checkpoint 3 is the affinity stage: what the head was handed.
            checkpoint3 = report["affinity"]
            out_row = {
                "run_name": case["run_name"],
                "pred_pic50": report["pic50"],
                "realized_stereo": checkpoint3["status"],
                "realized_smiles": checkpoint3["realized_smiles"],
                "stereo_parsed_input": report["parsed_input"]["status"],
                "stereo_reference_conformer": report["reference_conformer"]["status"],
                "stereo_initial": report["initial"]["status"],
                "elapsed_seconds": report.get("elapsed_seconds"),
            }
            if mirror_probe:
                probe = report["mirror_probe"]
                out_row["delta_pic50_mirrored"] = probe["delta_pic50_mirrored"]
                out_row["delta_pic50_far"] = probe["delta_pic50_far"]
            writer.writerow(out_row)
            fh.flush()
            if mirror_probe:
                print(
                    case["run_name"], checkpoint3["status"], report["pic50"],
                    f"d_mir={out_row['delta_pic50_mirrored']:+.3f}",
                    f"d_far={out_row['delta_pic50_far']:+.3f}",
                )
            else:
                print(case["run_name"], checkpoint3["status"], report["pic50"])

    print(f"\nwrote {destination}")
    print(
        "Read it with:\n"
        f"  scripts/read_noise_floor.py --predictions {destination}\n"
        f"  scripts/analyze.py --predictions {destination}"
    )
