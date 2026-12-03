import pickle
from types import SimpleNamespace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from stereobench.capture import capture_forward, ligand_from_named_coords, verify_run
from stereobench import stereo

SMILES = "C[C@H](O)C(=O)O"


def reference(smiles=SMILES):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=17) == 0
    # Match Boltz preprocessing: its stored molecule needs sanitization after H removal.
    mol = Chem.RemoveHs(mol, sanitize=False)
    for i, atom in enumerate(mol.GetAtoms()):
        atom.SetProp("name", f"{atom.GetSymbol()}{i}")
    return mol


def test_a_substituted_mol_with_explicit_hydrogens_is_still_matched():
    """The ccd: path, which is the half of the crossover that was broken.

    `build_reference_conformer` pickles a mol carrying AddHs hydrogens, and
    Boltz keeps that mol as given. The captured names are heavy-only, so an
    exact whole-molecule set match finds nothing -- and only says so after a
    GPU has already run inference.
    """
    from stereobench.capture import reference_ligand

    heavy = reference()
    names = [a.GetProp("name") for a in heavy.GetAtoms()]

    # What our own pickle looks like: same graph, hydrogens still attached.
    with_hs = Chem.AddHs(Chem.Mol(heavy), addCoords=True)
    for atom in with_hs.GetAtoms():
        if not atom.HasProp("name"):
            atom.SetProp("name", f"H{atom.GetIdx()}")

    matched = reference_ligand({"NF000": with_hs}, names)
    assert {a.GetProp("name") for a in matched.GetAtoms()} == set(names)
    # And the result is directly usable: no hydrogen left without a coordinate.
    xyz = heavy.GetConformer().GetPositions()
    assert ligand_from_named_coords(matched, names, xyz).GetNumAtoms() == len(names)


def test_a_substituted_arm_recovers_its_reference_from_the_cache(tmp_path):
    """Boltz's per-run pickle is EMPTY for a ccd: arm.

    It stores only molecules Boltz had to build, i.e. `smiles:` ligands. A
    ccd: code is resolved from the molecule cache, so nothing is saved and the
    reference must be read back from the cache entry the run was handed.
    Observed directly: that file came off the volume at 5 bytes, an empty dict.
    """
    import pickle

    from stereobench.capture import verify_run

    heavy = reference()
    with_hs = Chem.AddHs(Chem.Mol(heavy), addCoords=True)
    for atom in with_hs.GetAtoms():
        if not atom.HasProp("name"):
            atom.SetProp("name", f"H{atom.GetIdx()}")

    Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
    mols_cache = tmp_path / "mols"
    mols_cache.mkdir()
    with (mols_cache / "NF000.pkl").open("wb") as fh:
        pickle.dump(with_hs, fh)

    processed = tmp_path / "run" / "processed" / "mols"
    processed.mkdir(parents=True)
    with (processed / "r0.pkl").open("wb") as fh:
        pickle.dump({}, fh)  # exactly what Boltz leaves for a ccd: arm

    from stereobench.capture import reference_ligand

    # The empty dict on its own recovers nothing, which is the observed bug.
    names = [a.GetProp("name") for a in heavy.GetAtoms()]
    with pytest.raises(ValueError, match="Cannot identify one reference ligand"):
        reference_ligand({}, names)

    # A code naming a file that is not there must say so, not fall through to
    # whatever else happens to be loaded.
    with pytest.raises(ValueError, match="does not exist"):
        verify_run(
            tmp_path / "run", tmp_path, "r0", SMILES,
            mols_cache=mols_cache, ligand_code="NOPE9",
        )

    # With a real code the cache entry is found, so the run gets past the mol
    # lookup entirely -- it now fails on the next missing artifact instead,
    # which is the fixture's limit and not the lookup's.
    with pytest.raises(ValueError, match="affinity ensemble calls"):
        verify_run(
            tmp_path / "run", tmp_path, "r0", SMILES,
            mols_cache=mols_cache, ligand_code="NF000",
        )


def test_a_native_mol_without_hydrogens_still_matches():
    """The smiles: path must not regress; it was the one that worked."""
    from stereobench.capture import reference_ligand

    heavy = reference()
    names = [a.GetProp("name") for a in heavy.GetAtoms()]
    assert reference_ligand({"LIG": heavy}, names).GetNumAtoms() == len(names)


def test_an_unmatched_ligand_still_raises():
    from stereobench.capture import reference_ligand

    heavy = reference()
    with pytest.raises(ValueError, match="Cannot identify one reference ligand"):
        reference_ligand({"LIG": heavy}, ["NOPE1", "NOPE2"])


def test_named_mapping_handles_permuted_coordinates_and_real_inversion():
    mol = reference()
    names = [a.GetProp("name") for a in mol.GetAtoms()]
    xyz = mol.GetConformer().GetPositions()
    got = ligand_from_named_coords(mol, names[::-1], xyz[::-1])
    assert stereo.compare(mol, got).status == "correct"
    mirrored = xyz.copy()
    mirrored[:, 0] *= -1
    assert stereo.compare(mol, ligand_from_named_coords(mol, names, mirrored)).status == "flipped"


def test_named_mapping_rejects_missing_or_duplicate_atoms():
    mol = reference()
    names = [a.GetProp("name") for a in mol.GetAtoms()]
    xyz = mol.GetConformer().GetPositions()
    with pytest.raises(ValueError, match="atom names"):
        ligand_from_named_coords(mol, names[:-1], xyz[:-1])
    with pytest.raises(ValueError, match="atom names"):
        ligand_from_named_coords(mol, [names[0]] * len(names), xyz)


class Tensor:
    """Only the read-only tensor operations used by the capture hook."""
    def __init__(self, value):
        self.value = np.asarray(value)

    def detach(self):
        return self

    def cpu(self):
        return self

    def numpy(self):
        return self.value


@pytest.mark.parametrize("smiles", [SMILES, "COc1ccc(F)cc1C(=O)[C@]1(C)CCc2ccccc21"])
def test_hook_captures_actual_head_inputs_and_full_verification(tmp_path, smiles):
    mol = reference(smiles)
    names = [a.GetProp("name") for a in mol.GetAtoms()]
    xyz = mol.GetConformer().GetPositions()
    mirrored = xyz.copy()
    mirrored[:, 0] *= -1
    # Protein atom + ligand + padded atom; ligand atoms are deliberately reversed.
    all_names = ["N"] + names[::-1] + [""]
    coords = np.vstack(([0, 0, 0], mirrored[::-1], [0, 0, 0]))
    ref = np.vstack(([0, 0, 0], xyz[::-1], [0, 0, 0]))
    n = len(all_names)
    chars = np.array([[ord(c) - 32 for c in name.ljust(4)] for name in all_names])
    feats = {
        "record": [SimpleNamespace(id="test")],
        "atom_to_token": Tensor(np.eye(n)[None]),
        "atom_pad_mask": Tensor([[1] * (n - 1) + [0]]),
        "affinity_token_mask": Tensor([[0] + [1] * (n - 2) + [0]]),
        "ref_atom_name_chars": Tensor(np.eye(64)[chars][None]),
        "ref_pos": Tensor(ref[None]),
        "asym_id": Tensor([[0] + [1] * (n - 2) + [0]]),
        "residue_index": Tensor(np.zeros((1, n))),
    }
    x_pred = Tensor(coords[None, None])
    seen = []

    def head(self, **kwargs):
        seen.append(kwargs)
        return "unchanged_output"

    capture = tmp_path / "capture"
    wrapped = capture_forward(head, capture)
    for _ in range(2):
        assert wrapped(None, x_pred=x_pred, feats=feats) == "unchanged_output"
    assert all(k["x_pred"] is x_pred and k["feats"] is feats for k in seen)
    np.testing.assert_array_equal(x_pred.numpy()[0, 0], coords)
    with np.load(capture / "test_affinity_call_0.npz") as saved:
        np.testing.assert_array_equal(saved["coords"], coords)
        assert saved["ligand_mask"].sum() == mol.GetNumAtoms()

    result = tmp_path / "result"
    (result / "processed/mols").mkdir(parents=True)
    # Preserve Boltz's atom-name properties exactly as its writer does.
    old_props = Chem.GetDefaultPickleProperties()
    try:
        Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
        (result / "processed/mols/test.pkl").write_bytes(pickle.dumps({"LIG0": mol}))
    finally:
        Chem.SetDefaultPickleProperties(old_props)
    initial = result / "predictions/test"
    initial.mkdir(parents=True)
    atoms = np.array(list(zip(names, xyz)), dtype=[("name", "U4"), ("coords", "f4", (3,))])
    chains = np.array([("B", 0, len(names))], dtype=[("name", "U5"), ("atom_idx", "i4"), ("atom_num", "i4")])
    np.savez(initial / "pre_affinity_test.npz", atoms=atoms, chains=chains)
    report = verify_run(result, capture, "test", smiles)
    assert report["parsed_input"]["status"] == "correct"
    assert report["reference_conformer"]["status"] == "correct"
    assert report["initial"]["status"] == "correct"
    assert report["affinity"]["status"] == "flipped"
    assert report["affinity_ensemble_coordinate_match"]
    # A different second ensemble input must not be silently accepted.
    np.savez(capture / "test_affinity_call_1.npz", coords=ref)
    with pytest.raises(ValueError, match="different coordinates"):
        verify_run(result, capture, "test", smiles)


def test_mirror_probe_reflects_and_shifts_only_ligand_and_summarizes(tmp_path):
    from stereobench.capture import summarize_mirror_probe

    mol = reference(SMILES)
    names = [a.GetProp("name") for a in mol.GetAtoms()]
    xyz = mol.GetConformer().GetPositions()
    protein_xyz = np.array([[10.0, -5.0, 3.0]])
    pad_xyz = np.array([[0.0, 0.0, 0.0]])
    all_names = ["CA"] + names + [""]
    coords = np.vstack((protein_xyz, xyz, pad_xyz))
    n = len(all_names)
    chars = np.array([[ord(c) - 32 for c in name.ljust(4)] for name in all_names])
    feats = {
        "record": [SimpleNamespace(id="probe")],
        "atom_to_token": Tensor(np.eye(n)[None]),
        "atom_pad_mask": Tensor([[1] * (n - 1) + [0]]),
        "affinity_token_mask": Tensor([[0] + [1] * (n - 2) + [0]]),
        "ref_atom_name_chars": Tensor(np.eye(64)[chars][None]),
        "ref_pos": Tensor(coords[None]),
        "asym_id": Tensor([[0] + [1] * (n - 2) + [0]]),
        "residue_index": Tensor(np.zeros((1, n))),
    }
    x_pred = Tensor(coords[None, None])

    seen_coords = []
    # Return distinct raw affinity_pred_value (lower = stronger) per call.
    # Raw orig-minus-other deltas: mirrored = [-0.5, -0.8], far = [-2.0, -2.0].
    scores = iter([-1.0, -0.5, 1.0, -1.2, -0.4, 0.8])

    def head(self, **kwargs):
        seen_coords.append(kwargs["x_pred"].detach().cpu().numpy()[0, 0].copy())
        return {"affinity_pred_value": Tensor([next(scores)])}

    capture = tmp_path / "capture"
    wrapped = capture_forward(head, capture, mirror_probe=True)
    out0 = wrapped(None, x_pred=x_pred, feats=feats)
    out1 = wrapped(None, x_pred=x_pred, feats=feats)

    # Original outputs and input tensor must be completely untouched.
    assert float(out0["affinity_pred_value"].numpy()[0]) == -1.0
    assert float(out1["affinity_pred_value"].numpy()[0]) == -1.2
    np.testing.assert_array_equal(x_pred.numpy()[0, 0], coords)

    # 2 ensemble calls x 3 evaluations (orig, mirrored, far) = 6 invocations.
    assert len(seen_coords) == 6
    orig_c, mir_c, far_c = seen_coords[0], seen_coords[1], seen_coords[2]

    # Protein and padded atoms are frozen across all perturbations.
    np.testing.assert_allclose(mir_c[0], protein_xyz[0])
    np.testing.assert_allclose(mir_c[-1], pad_xyz[0])
    np.testing.assert_allclose(far_c[0], protein_xyz[0])
    np.testing.assert_allclose(far_c[-1], pad_xyz[0])

    # Mirrored ligand preserves all internal distances and centroid, and inverts handedness.
    lig_orig, lig_mir, lig_far = orig_c[1:-1], mir_c[1:-1], far_c[1:-1]
    np.testing.assert_allclose(lig_orig.mean(axis=0), lig_mir.mean(axis=0), atol=1e-6)
    d_orig = np.linalg.norm(lig_orig[:, None, :] - lig_orig[None, :, :], axis=-1)
    d_mir = np.linalg.norm(lig_mir[:, None, :] - lig_mir[None, :, :], axis=-1)
    np.testing.assert_allclose(d_orig, d_mir, atol=1e-6)
    assert stereo.compare(mol, ligand_from_named_coords(mol, names, lig_mir)).status == "flipped"

    # Far control shifts ligand +20 A along x only.
    np.testing.assert_allclose(lig_far[:, 0], lig_orig[:, 0] + 20.0, atol=1e-6)
    np.testing.assert_allclose(lig_far[:, 1:], lig_orig[:, 1:], atol=1e-6)

    summary = summarize_mirror_probe(capture, "probe")
    # Match the difference of calibrated ensemble pIC50 values. MW/bias cancel,
    # but the pinned Boltz model coefficient must still scale both deltas.
    assert summary["delta_pic50_mirrored"] == pytest.approx(-0.672918597)
    assert summary["delta_pic50_far"] == pytest.approx(-2.07051876)
    assert len(summary["calls"]) == 2
    assert summary["calls"][0]["delta_pic50_mirrored"] == pytest.approx(-0.51762969)
    assert summary["calls"][0]["pred_orig"] == -1.0
