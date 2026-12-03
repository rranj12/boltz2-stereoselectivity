"""Run the pinned Boltz CLI with an affinity-input capture hook installed."""

import argparse
import importlib.metadata
import json
from pathlib import Path

from .capture import BOLTZ_COMMIT, capture_forward


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--capture-dir", type=Path, required=True)
    parser.add_argument("--mirror-probe", action="store_true")
    args, boltz_args = parser.parse_known_args()
    direct = json.loads(importlib.metadata.distribution("boltz").read_text("direct_url.json") or "{}")
    if direct.get("vcs_info", {}).get("commit_id") != BOLTZ_COMMIT:
        raise RuntimeError(f"Install Boltz from the pinned commit {BOLTZ_COMMIT}")
    from boltz.model.modules.affinity import AffinityModule
    from boltz.main import cli

    AffinityModule.forward = capture_forward(
        AffinityModule.forward, args.capture_dir, mirror_probe=args.mirror_probe
    )
    cli.main(args=boltz_args)


if __name__ == "__main__":
    main()
