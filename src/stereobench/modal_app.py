"""The Modal image, volume and container paths, shared by the runner scripts.

This lives under `src/` rather than next to the scripts that use it for one
concrete reason. `modal run scripts/foo.py` uploads THAT FILE and nothing else
beside it -- the container gets `/root/foo.py`, with no sibling scripts. A
runner that imports a helper from another script in `scripts/` therefore
crash-loops at container startup with ModuleNotFoundError, and because the
failure is inside the container it does not appear until calls are already
queued.

`src/` is different: it is mounted into the image at /opt/stereobench/src and
PYTHONPATH points there, so anything here is importable on both sides.

Importing `modal` is fine for both. The Modal CLI's interpreter has it by
definition, and so does the image.
"""

from __future__ import annotations

from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parents[2]

# Pinned: the capture hooks in `stereobench.capture` are written against this
# revision's AffinityModule, and `verify_run` records it in every report.
COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"

# Boltz resolves a `ccd:` code against <cache>/mols/<CODE>.pkl.
CACHE = "/data/weights"
MOLS = f"{CACHE}/mols"
MSA = "/data/msa"

volume = modal.Volume.from_name("cs279-boltz-stereo-pilot", create_if_missing=True)

_image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "libglib2.0-0", "libgl1")
    .uv_pip_install(
        f"boltz @ git+https://github.com/jwohlwend/boltz.git@{COMMIT}",
        "torch==2.5.1",
        "numpy==1.26.4",
        "rdkit==2024.9.6",
    )
    .env({"PYTHONPATH": "/opt/stereobench/src"})
)

# The mount is added only where the source actually exists, which is the
# machine that builds the image. The container re-imports this module from
# inside the very directory being mounted, where ROOT points at /opt and there
# is no src/ to add; the files are already in place, so skipping it there is
# correct rather than merely harmless.
image = (
    _image.add_local_dir(ROOT / "src", "/opt/stereobench/src")
    if (ROOT / "src").is_dir()
    else _image
)
