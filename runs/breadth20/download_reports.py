"""Download completed report JSONs, without copying model artifacts."""
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import modal

root = Path(__file__).resolve().parent
completed = {
    r["run_name"]
    for r in csv.DictReader((root.parents[1] / "results/breadth20.csv").open())
}
names = [r["run_name"] for r in csv.DictReader((root / "manifest.csv").open())
         if r["run_name"] in completed]
destination = root / "reports"
destination.mkdir(exist_ok=True)
volume = modal.Volume.from_name("cs279-boltz-stereo-pilot")


def download(name):
    path = destination / f"{name}.json"
    if not path.exists():
        data = b"".join(volume.read_file(f"runs/breadth20/{name}/report.json"))
        path.write_bytes(data)
    return name


with ThreadPoolExecutor(max_workers=4) as pool:
    for i, name in enumerate(pool.map(download, names), 1):
        print(f"{i}/{len(names)} {name}", flush=True)
