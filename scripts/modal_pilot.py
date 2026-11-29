"""Run the bounded stereo pilot on Modal; default is one validation case."""
import json
from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parents[1]
COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"
app = modal.App("cs279-boltz-stereo-pilot")
volume = modal.Volume.from_name("cs279-boltz-stereo-pilot", create_if_missing=True)
image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "libglib2.0-0", "libgl1")
    .uv_pip_install(f"boltz @ git+https://github.com/jwohlwend/boltz.git@{COMMIT}",
                    "torch==2.5.1", "numpy==1.26.4", "rdkit==2024.9.6")
    .env({"PYTHONPATH": "/opt/stereobench/src"})
    .add_local_dir(ROOT / "src", "/opt/stereobench/src")
)


@app.function(image=image, gpu="A100-40GB", cpu=4, memory=32768,
              timeout=1800, max_containers=1, volumes={"/data": volume})
def predict_case(case: dict) -> dict:
    import hashlib
    import importlib.metadata
    import subprocess
    import sys
    import time
    from stereobench.boltz_io import build_yaml, parse_affinity
    from stereobench.capture import verify_run

    name = case["name"]
    root = Path("/data/runs") / name
    if (root / "report.json").exists():
        saved = json.loads((root / "report.json").read_text())
        if saved["case"] != case:
            raise ValueError("Existing run name belongs to a different pilot case")
        return saved
    root.mkdir(parents=True, exist_ok=True)
    capture = root / "capture"
    # Empty-MSA baseline is shared across all members/conditions, avoiding server variation.
    inp = root / f"{name}.yaml"
    yaml = build_yaml(case["sequence"], case["smiles"], msa_path="empty")
    result = root / f"boltz_results_{name}"
    affinity_path = result / "predictions" / name / f"affinity_{name}.json"
    # Resume verification after an export failure without repeating a completed GPU run.
    inference_done = (inp.exists() and inp.read_text() == yaml and affinity_path.exists()
                      and len(list(capture.glob(f"{name}_affinity_call_*.npz"))) == 2)
    inp.write_text(yaml)
    cmd = [sys.executable, "-u", "-m", "stereobench.run_boltz", "--capture-dir", str(capture),
           "predict", str(inp), "--out_dir", str(root), "--cache", "/data/weights",
           "--seed", str(case["seed"]), "--diffusion_samples", "1",
           "--diffusion_samples_affinity", "3", "--max_parallel_samples", "1",
           "--num_workers", "0", "--preprocessing-threads", "1", "--no_kernels", "--override"]
    if case["steering"]:
        cmd.append("--use_potentials")
    started = time.monotonic()
    try:
        if not inference_done:
            with (root / "run.log").open("w") as log:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                for line in proc.stdout:
                    print(line, end="", flush=True)
                    log.write(line)
                    log.flush()
                if proc.wait():
                    raise RuntimeError(f"Boltz failed; see {root}/run.log")
        report = verify_run(result, capture, name, case["smiles"])
        affinity = parse_affinity(affinity_path)
        report.update(case=case, pic50=affinity.pic50, affinity_pred_value=affinity.pred_value,
                      elapsed_seconds=None if inference_done else time.monotonic() - started,
                      command=cmd, reused_inference=inference_done)
        report["versions"] = {p: importlib.metadata.version(p) for p in ("boltz", "torch", "rdkit", "numpy")}
        report["checkpoint_sha256"] = {}
        for checkpoint in Path("/data/weights").glob("*.ckpt"):
            with checkpoint.open("rb") as fh:
                report["checkpoint_sha256"][checkpoint.name] = hashlib.file_digest(fh, "sha256").hexdigest()
        (root / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        return report
    finally:
        volume.commit()


@app.local_entrypoint()
def main(full: bool = False):
    manifest = json.loads((ROOT / "data/pilot/manifest.json").read_text())
    out = ROOT / "results/pilot"
    out.mkdir(parents=True, exist_ok=True)
    cases = []
    for i, pair in enumerate(manifest["pairs"]):
        for seed in manifest["seeds"]:
            for steering in manifest["steering"]:
                for member in ("eutomer", "distomer"):
                    cases.append({"name": f"pair{i}_{member}_seed{seed}_pot{int(steering)}",
                        "pair_id": pair["pair_id"], "member": member, "seed": seed,
                        "steering": steering, "smiles": pair[f"{member}_smiles"],
                        "experimental_pact": pair[f"{member}_pact"],
                        "sequence": manifest["targets"][pair["target_uniprot"]]["sequence"],
                        "msa_mode": manifest["msa_mode"]})
    cases = cases if full else cases[:1]
    # Queue the bounded batch before waiting; detached runs survive a client disconnect.
    calls = [predict_case.spawn(case) for case in cases]
    for case, call in zip(cases, calls):
        report = call.get()
        (out / f"{case['name']}.json").write_text(json.dumps(report, indent=2) + "\n")
        print(case["name"], report["affinity"]["status"], report["pic50"])
