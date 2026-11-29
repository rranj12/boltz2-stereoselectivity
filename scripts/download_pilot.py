"""Download pilot artifacts from the dedicated Modal volume using its file API."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parents[1]


def main():
    volume = modal.Volume.from_name("cs279-boltz-stereo-pilot")
    out = ROOT / "results/pilot/artifacts"
    entries = [entry for entry in volume.iterdir("runs", recursive=True) if entry.type.name == "FILE"]

    def download(entry):
        path = out / Path(entry.path).relative_to("runs")
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("wb") as fh:
            for chunk in volume.read_file(entry.path):
                fh.write(chunk)
        if path.stat().st_size != entry.size:
            raise ValueError(f"Incomplete artifact download: {entry.path}")

    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(download, entries))
    print(f"Downloaded {len(entries)} files to {out}")


if __name__ == "__main__":
    main()
