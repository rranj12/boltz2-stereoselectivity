"""Build Boltz-2 inputs and read its affinity outputs.

Schema and output layout follow the Boltz prediction docs. Two constraints from
those docs are enforced here because violating them yields numbers that look
fine and mean nothing: affinity takes exactly one ligand chain, and the ligand
must be small.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem

# Boltz-2 affinity limits, per the prediction docs.
AFFINITY_MAX_ATOMS = 128
AFFINITY_RECOMMENDED_MAX_ATOMS = 56

# RT*ln(10) at 298 K, kcal/mol -- the docs' pIC50 -> kcal/mol factor.
_RT_LN10 = 1.364


def affinity_atom_count(smiles: str) -> int:
    """Atoms as Boltz counts them: heavy atoms plus the Hs RDKit's RemoveHs keeps."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparseable SMILES: {smiles!r}")
    return Chem.RemoveHs(Chem.AddHs(mol)).GetNumAtoms()


def build_yaml(
    protein_sequence: str,
    ligand_smiles: str,
    *,
    protein_id: str = "A",
    ligand_id: str = "B",
    msa_path: str | None = None,
) -> str:
    """A Boltz-2 YAML for one protein + one ligand, requesting affinity.

    `msa_path` of None means the caller intends to pass --use_msa_server. Both
    members of a pair must be given the SAME msa_path: the protein is identical
    between enantiomers, so a differing MSA would introduce a difference that
    has nothing to do with stereochemistry.
    """
    n_atoms = affinity_atom_count(ligand_smiles)
    if n_atoms > AFFINITY_MAX_ATOMS:
        raise ValueError(
            f"ligand has {n_atoms} atoms, over Boltz-2's affinity limit of "
            f"{AFFINITY_MAX_ATOMS}"
        )
    lines = [
        "version: 1",
        "sequences:",
        "  - protein:",
        f"      id: {protein_id}",
        f"      sequence: {protein_sequence}",
    ]
    if msa_path is not None:
        lines.append(f"      msa: {msa_path}")
    lines += [
        "  - ligand:",
        f"      id: {ligand_id}",
        f"      smiles: '{ligand_smiles}'",
        "properties:",
        "  - affinity:",
        f"      binder: {ligand_id}",
    ]
    return "\n".join(lines) + "\n"


@dataclass(frozen=True)
class Affinity:
    """One affinity_<name>.json.

    `pred_value` is log10(IC50) with IC50 in micromolar, so LOWER is stronger.
    Boltz emits one of these per input, not per diffusion sample; value1/value2
    are the two ensemble members.
    """

    pred_value: float
    probability_binary: float
    pred_value1: float | None = None
    pred_value2: float | None = None

    @property
    def pic50(self) -> float:
        """pIC50. Comparable to experimental pKi/pIC50: HIGHER is stronger."""
        return 6.0 - self.pred_value

    @property
    def kcal_per_mol(self) -> float:
        return self.pic50 * _RT_LN10

    @property
    def ensemble_spread(self) -> float | None:
        """|value1 - value2|. A cheap check that the two heads agree at all."""
        if self.pred_value1 is None or self.pred_value2 is None:
            return None
        return abs(self.pred_value1 - self.pred_value2)


def parse_affinity(path: str | Path) -> Affinity:
    data = json.loads(Path(path).read_text())
    return Affinity(
        pred_value=float(data["affinity_pred_value"]),
        probability_binary=float(data["affinity_probability_binary"]),
        pred_value1=_opt(data, "affinity_pred_value1"),
        pred_value2=_opt(data, "affinity_pred_value2"),
    )


def _opt(data: dict, key: str) -> float | None:
    return float(data[key]) if key in data and data[key] is not None else None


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
    file named `empty` and rewriting it to nothing would hand the chain to the
    MSA server -- turning an explicit request for single-sequence mode into
    either a crash or a different model input.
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


def affinity_json_candidates(out_root: str | Path, name: str) -> list[Path]:
    """Every layout a run of this project can leave affinity_<name>.json in.

    Boltz nests its own `boltz_results_<input stem>` directory inside whatever
    `--out_dir` it is given, so `--out_dir` is NOT the directory that holds
    `predictions/`. Omitting that level finds nothing, and finds it silently:
    the caller sees zero predictions and an empty analysis rather than an error.

    Three layouts occur in this project, and all three are in use:

      1. a generated `run.sh` passes `--out_dir <root>/<run_name>`, per input;
      2. `scripts/modal_pilot.py` passes one shared `--out_dir`;
      3. a caller that already holds a `boltz_results_*` directory.
    """
    root = Path(out_root)
    tail = Path("predictions") / name / f"affinity_{name}.json"
    return [
        root / name / f"boltz_results_{name}" / tail,
        root / f"boltz_results_{name}" / tail,
        root / tail,
    ]


def find_affinity_json(out_root: str | Path, name: str) -> Path:
    """Locate affinity_<name>.json under `out_root`. Raises if absent."""
    for path in affinity_json_candidates(out_root, name):
        if path.exists():
            return path
    raise FileNotFoundError(
        f"no affinity_{name}.json under {out_root} in any known layout"
    )


def find_structure_cif(out_root: str | Path, name: str, *, rank: int = 0) -> Path | None:
    """The ranked predicted structure for one run, or None if absent.

    Same layout problem as `affinity_json_candidates`, same three answers. The
    affinity head scores its own coordinates, which Boltz never writes; this is
    the ranked structure, which is the closest thing on disk to what was
    scored. See the README's finding 2.
    """
    root = Path(out_root)
    tail = Path("predictions") / name / f"{name}_model_{rank}.cif"
    for base in (root / name / f"boltz_results_{name}", root / f"boltz_results_{name}", root):
        if (base / tail).exists():
            return base / tail
    return None


def read_affinity_pic50(out_root: str | Path, name: str) -> float | None:
    """pIC50 for one run, or None when that run produced no output."""
    for path in affinity_json_candidates(out_root, name):
        if path.exists():
            return parse_affinity(path).pic50
    return None
