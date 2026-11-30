"""Capture the exact affinity-head coordinates without changing model inputs."""

from __future__ import annotations

from functools import wraps
from pathlib import Path

import numpy as np
from rdkit import Chem

from . import stereo

BOLTZ_COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"


def capture_forward(original, output_dir: Path):
    """Wrap AffinityModule.forward; save every ensemble member's actual input."""
    calls: dict[str, int] = {}
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    @wraps(original)
    def forward(self, *args, **kwargs):
        # The pinned Boltz2 calls this module with named arguments, batch size 1.
        feats = kwargs["feats"]
        name = feats["record"][0].id

        def array(value):
            return value.detach().cpu().numpy()

        coords = array(kwargs["x_pred"])
        if coords.shape[:2] != (1, 1):
            raise ValueError(f"Expected one selected affinity pose, got {coords.shape}")
        atom_tokens = array(feats["atom_to_token"])[0].argmax(axis=-1)
        pad_mask = array(feats["atom_pad_mask"])[0].astype(bool)
        ligand_mask = array(feats["affinity_token_mask"])[0][atom_tokens].astype(bool)
        chars = array(feats["ref_atom_name_chars"])[0].argmax(axis=-1)
        names = np.array(["".join(chr(int(c) + 32) for c in row).strip() for row in chars])
        call = calls.get(name, 0)
        np.savez_compressed(
            output_dir / f"{name}_affinity_call_{call}.npz",
            coords=coords[0, 0], ref_pos=array(feats["ref_pos"])[0],
            atom_names=names, atom_pad_mask=pad_mask, ligand_mask=ligand_mask & pad_mask,
            atom_token_index=atom_tokens,
            token_asym_id=array(feats["asym_id"])[0],
            token_residue_index=array(feats["residue_index"])[0],
            boltz_commit=np.array(BOLTZ_COMMIT),
        )
        calls[name] = call + 1
        return original(self, *args, **kwargs)

    return forward


def ligand_from_named_coords(reference: Chem.Mol, names, coords) -> Chem.Mol:
    """Use Boltz's named reference graph; never infer bonds from predicted distances."""
    mol = Chem.Mol(reference)
    expected = [atom.GetProp("name") for atom in mol.GetAtoms()]
    names = list(names)
    coords = np.asarray(coords, dtype=float)
    if len(names) != len(set(names)) or set(names) != set(expected):
        raise ValueError("Predicted atom names do not uniquely match the reference ligand")
    if coords.shape != (len(names), 3) or not np.isfinite(coords).all():
        raise ValueError("Invalid ligand coordinates")
    by_name = dict(zip(names, coords))
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, name in enumerate(expected):
        conf.SetAtomPosition(i, by_name[name].tolist())
    mol.AddConformer(conf)
    return stereo.mol_from_3d(mol)


def reference_ligand(molecules, names) -> Chem.Mol:
    """The molecule in Boltz's processed dict whose heavy atoms are `names`.

    Matched on heavy atoms, and returned hydrogen-stripped, because the two
    ligand paths arrive here in different shapes:

      smiles:   Boltz builds the mol itself and removes hydrogens, so its
                names already are the captured ones;
      ccd:      the mol is our own pickled conformer, which still carries the
                explicit hydrogens `AddHs` put there, while `names` holds only
                the atoms the affinity head was handed.

    An exact whole-molecule set match succeeds for the first and fails for the
    second -- that is, it fails for every substituted arm, which is the half
    of the crossover the experiment exists to measure, and it fails after
    inference has already been paid for.

    Stripping is also what the caller needs: `ligand_from_named_coords` builds
    its conformer over every atom of this graph and demands a name for each,
    so a hydrogen left here has no coordinate to take.
    """
    wanted = set(names)
    refs = []
    for candidate in molecules.values():
        heavy = Chem.RemoveHs(Chem.Mol(candidate), sanitize=False)
        named = {a.GetProp("name") for a in heavy.GetAtoms() if a.HasProp("name")}
        if named == wanted:
            refs.append(heavy)
    if len(refs) != 1:
        raise ValueError("Cannot identify one reference ligand by captured atom names")
    return refs[0]


def stereo_result(requested: Chem.Mol, realized: Chem.Mol) -> dict:
    result = stereo.compare(requested, realized)
    return {
        "status": result.status, "n_centres": result.n_centres,
        "n_inverted": result.n_inverted, "n_changed_bonds": result.n_changed_bonds,
        "realized_smiles": Chem.MolToSmiles(Chem.RemoveHs(realized)),
    }


def verify_run(result_dir: Path, capture_dir: Path, name: str, smiles: str,
               ligand_chain: str = "B", *, mols_cache: Path | None = None,
               ligand_code: str = "") -> dict:
    """Verify locally generated Boltz artifacts, including its trusted molecule pickle.

    `mols_cache` and `ligand_code` are required for a substituted (`ccd:`) arm
    and ignored otherwise -- see the lookup below for why.
    """
    import pickle

    # Both pickles are created by our own run, never supplied by a third party.
    with (result_dir / "processed" / "mols" / f"{name}.pkl").open("rb") as fh:
        molecules = dict(pickle.load(fh))

    # Boltz writes into the per-run pickle only the molecules it had to build,
    # which means the ones given as `smiles:`. A `ccd:` code is resolved
    # straight from the molecule cache, so there is nothing new to save and
    # this file is an EMPTY DICT for every substituted arm. The reference has
    # to come from the cache entry the run was handed -- the same pickle we
    # uploaded, which is what makes it the right reference rather than merely
    # an available one.
    if ligand_code and ligand_code not in molecules:
        cached = Path(mols_cache or result_dir) / f"{ligand_code}.pkl"
        if not cached.exists():
            raise ValueError(
                f"{name} names ligand code {ligand_code!r} but {cached} does "
                "not exist, so the molecule Boltz scored cannot be recovered"
            )
        # Atom names live in the pickle only when RDKit is told to keep
        # properties. Boltz sets this global itself (main.py:645); this process
        # ran Boltz as a subprocess, so it is not set here.
        Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
        with cached.open("rb") as fh:
            molecules[ligand_code] = pickle.load(fh)

    captures = sorted(capture_dir.glob(f"{name}_affinity_call_*.npz"))
    if len(captures) != 2:
        raise ValueError(f"Expected both affinity ensemble calls, found {len(captures)}")
    with np.load(captures[0], allow_pickle=False) as saved:
        affinity = {key: saved[key] for key in saved.files}
    with np.load(captures[1], allow_pickle=False) as second:
        if not np.array_equal(affinity["coords"], second["coords"]):
            raise ValueError("Affinity ensemble members received different coordinates")
    mask = affinity["ligand_mask"]
    names = affinity["atom_names"][mask]
    # Hydrogens are stripped here, so the graph matches the captured names for
    # both the smiles: and the ccd: path.
    reference = reference_ligand(molecules, names)
    # Boltz removes Hs with sanitize=False. Refresh aromatic valence/implicit H
    # bookkeeping before stereo reconstruction and MOL export.
    Chem.SanitizeMol(reference)
    requested = Chem.MolFromSmiles(smiles)
    if requested is None:
        raise ValueError("Invalid requested SMILES")
    stages = {
        "parsed_input": reference,
        "reference_conformer": ligand_from_named_coords(reference, names, affinity["ref_pos"][mask]),
        "affinity": ligand_from_named_coords(reference, names, affinity["coords"][mask]),
    }
    # This is exactly the initial ranked structure consumed by the affinity data loader.
    initial_path = result_dir / "predictions" / name / f"pre_affinity_{name}.npz"
    with np.load(initial_path, allow_pickle=False) as initial:
        chains = initial["chains"]
        selected = chains[chains["name"] == ligand_chain]
        if len(selected) != 1:
            raise ValueError("Expected one initial ligand chain")
        chain = selected[0]
        atoms = initial["atoms"][chain["atom_idx"]:chain["atom_idx"] + chain["atom_num"]]
        stages["initial"] = ligand_from_named_coords(reference, atoms["name"], atoms["coords"])
    report = {stage: stereo_result(requested, mol) for stage, mol in stages.items()}
    report["affinity_ensemble_coordinate_match"] = True
    report["boltz_commit"] = BOLTZ_COMMIT
    report["affinity_capture"] = captures[0].name
    for stage, mol in stages.items():
        Chem.MolToMolFile(mol, str(capture_dir / f"{name}_{stage}.mol"))
    return report
