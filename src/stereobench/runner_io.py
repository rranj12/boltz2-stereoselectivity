"""Helpers a Modal local entrypoint can import. STANDARD LIBRARY ONLY.

That constraint is the whole reason this module exists, so it is worth being
explicit about. `modal run scripts/foo.py` does not execute the script under
the project's virtualenv -- it runs under the Modal CLI's own interpreter,
which has modal and the standard library and nothing else. No pandas, no
rdkit, no numpy.

So a local entrypoint cannot import `stereobench.boltz_io` (rdkit at module
level) or `scripts/preflight.py` (pandas at module level). It fails at launch,
on the import line, before any argument is read -- which is a cheap failure to
discover but an easy one to reintroduce, because the same import is perfectly
fine inside a remote function where the image has everything.

Everything here is pure string and path logic over a manifest. Nothing in it
needs a molecule or a dataframe. Do not add an import to this module without
checking it against the Modal CLI's interpreter rather than the project venv.
"""

from __future__ import annotations

from pathlib import Path


def msa_filename(target_chembl_id: str) -> str:
    return f"{target_chembl_id}.csv"


def write_msa_csv(rows: list[str], path: str | Path) -> None:
    """Boltz's single-chain MSA format: `key,sequence`, key -1 for unpaired."""
    lines = ["key,sequence"] + [f"-1,{seq}" for seq in rows]
    Path(path).write_text("\n".join(lines))


def rewrite_msa_path(yaml_text: str, msa_path: str | None) -> str:
    """Repoint a YAML's `msa:` at another location, or drop it entirely.

    A manifest records the MSA path on the machine that built it, which does
    not exist inside a remote container. Rewriting the one line keeps the rest
    of the input byte-identical to what was generated and reviewed locally --
    regenerating it would quietly allow any other difference in as well.

    `None` removes the line, which means the caller intends --use_msa_server.

    `msa: empty` is left alone. It is Boltz's sentinel for "run this chain
    single-sequence", not a path, so rewriting it would point the chain at a
    file named `empty` and dropping it would hand the chain to the MSA server
    -- turning an explicit request for single-sequence mode into either a
    crash or a different model input.
    """
    lines = []
    for line in yaml_text.splitlines():
        stripped = line.strip()
        if stripped.startswith("msa:") and stripped != "msa: empty":
            if msa_path is None:
                continue
            indent = line[: len(line) - len(line.lstrip())]
            lines.append(f"{indent}msa: {msa_path}")
        else:
            lines.append(line)
    return "\n".join(lines) + "\n"


def missing_substituted_codes(codes, available) -> set[str]:
    """Codes with no mol available, ignoring blanks (native arms carry none).

    Absence is not a plain missing-file error at run time. Boltz resolves a
    `ccd:` code against its canonical CCD dictionary BEFORE falling back to the
    cache, so a code with nothing behind it can match a real entry and score a
    different molecule, reporting an ordinary-looking affinity. Anything that
    ships substituted mols somewhere -- a local cache or a remote volume --
    has to check this before spending GPU time.
    """
    blank = {"", "nan", "none"}
    wanted = {
        str(code)
        for code in codes
        if code is not None and str(code).strip().lower() not in blank
    }
    return wanted - {str(name) for name in available}


def run_root(name: str, subdir: str = "", base: str = "/data/runs") -> str:
    """Where one run's artifacts live on the volume, optionally namespaced.

    Two manifests built from the same pair set share `run_name` for every arm
    they have in common: `build_run.py` names a run after pair, arm and
    replicate, and says nothing about which manifest it came from. So the
    native arms of `--mode native` and `--mode crossover` collide exactly --
    same name, same seed, different input, because one passes the ligand as
    `smiles:` and the other as a substituted `ccd:` code.

    That collision is caught rather than silently honoured: `predict_run`
    compares the saved case and refuses a name already used for a different
    one. Good, but it means the second manifest cannot run at all until its
    runs are given somewhere else to live. Hence `subdir`.

    Empty by default, which resolves to exactly the old layout -- an empty
    path component contributes nothing -- so runs already on the volume stay
    where they are and keep resuming. Pass something only to separate two
    manifests that share names.
    """
    # Surrounding whitespace and slashes are tidied, so "/runA/" is just
    # "runA" -- still inside the run tree. What cannot be tidied away is an
    # inner separator or a leading dot.
    cleaned = subdir.strip().strip("/")
    if cleaned and ("/" in cleaned or cleaned.startswith(".")):
        # A traversing or absolute value would place runs outside the run
        # tree. `/data/weights` is on the same volume, so a stray `..` could
        # write over the model cache.
        raise ValueError(
            f"subdir must be a single plain directory name, got {subdir!r}"
        )
    return str(Path(base) / cleaned / name)


def unuploaded_msa_names(msas, available) -> list[str]:
    """Cached MSAs a manifest names that are not among `available`, sorted.

    A remote runner rewrites each `msa:` line to point inside its own
    container. The rewrite cannot tell whether the file it names was actually
    shipped, so an alignment left behind becomes a missing-file error on the
    GPU, after the weights have loaded. Compared by basename, which is what
    the rewrite preserves.
    """
    wanted = {Path(str(msa)).name for msa in msas if str(msa).strip()}
    return sorted(wanted - {Path(str(name)).name for name in available})
