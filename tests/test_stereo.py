import random

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from stereobench import stereo

# (S)- and (R)-ibuprofen; (S) is the active eutomer.
S_IBU = "C[C@@H](c1ccc(CC(C)C)cc1)C(=O)O"
R_IBU = "C[C@H](c1ccc(CC(C)C)cc1)C(=O)O"
# Thalidomide, two stereocentre-bearing forms.
S_THAL = "O=C1CC[C@H](N2C(=O)c3ccccc3C2=O)C(=O)N1"
R_THAL = "O=C1CC[C@@H](N2C(=O)c3ccccc3C2=O)C(=O)N1"
# Threonine: two centres. Inverting ONE gives a diastereomer.
L_THR = "C[C@@H](O)[C@H](N)C(=O)O"
THR_DIA = "C[C@H](O)[C@H](N)C(=O)O"
# meso-tartaric acid: its own mirror image, and its two stereocentres are
# constitutionally equivalent -- the case that breaks rank-keyed comparison.
MESO_TARTARIC = "O[C@H](C(=O)O)[C@@H](O)C(=O)O"
# Lactic acid, stereocentre left undefined.
LACTIC_UNSPEC = "CC(O)C(=O)O"
LACTIC_S = "C[C@H](O)C(=O)O"


def mol(smiles: str) -> Chem.Mol:
    return Chem.MolFromSmiles(smiles)


def test_enantiomers_detected():
    assert stereo.classify_pair(S_IBU, R_IBU) == "enantiomers"
    assert stereo.classify_pair(S_THAL, R_THAL) == "enantiomers"


def test_identical_detected():
    assert stereo.classify_pair(S_IBU, S_IBU) == "identical"


def test_single_inversion_is_diastereomer_not_enantiomer():
    assert stereo.classify_pair(L_THR, THR_DIA) == "diastereomers"


def test_meso_compound_is_identical_to_its_mirror():
    # A naive "all centres inverted => enantiomers" rule gets this wrong.
    assert stereo.classify_pair(MESO_TARTARIC, stereo.mirror(MESO_TARTARIC)) == "identical"


def test_different_constitution_rejected():
    assert stereo.classify_pair(S_IBU, S_THAL) == "different_constitution"


def test_mirror_is_an_involution():
    assert stereo.mirror(stereo.mirror(S_IBU)) == stereo.canonical(S_IBU)


def test_enantiomers_share_flat_identity_but_differ_with_stereo():
    assert stereo.flat_canonical(S_IBU) == stereo.flat_canonical(R_IBU)
    assert stereo.canonical(S_IBU) != stereo.canonical(R_IBU)


# -- completeness ------------------------------------------------------------


def test_unspecified_centre_is_detected():
    assert stereo.unspecified_stereo(LACTIC_UNSPEC) == [1]
    assert stereo.unspecified_stereo(LACTIC_S) == []


def test_unspecified_double_bond_is_detected():
    assert stereo.unspecified_stereo("CC=CC")
    assert not stereo.unspecified_stereo("C/C=C/C")


def test_undefined_stereo_is_rejected_not_called_a_diastereomer():
    # Regression: an undefined centre used to fall through to the
    # `diastereomers` default, admitting partially-specified ChEMBL
    # structures into the benchmark as though their stereo were known.
    assert stereo.classify_pair(LACTIC_UNSPEC, LACTIC_S) == "incomplete_stereo"
    assert stereo.classify_pair(LACTIC_S, LACTIC_UNSPEC) == "incomplete_stereo"


# -- requested vs realized ---------------------------------------------------


def _embed(smiles: str) -> Chem.Mol:
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=0xF00D) == 0
    return m


@pytest.mark.parametrize("smiles", [S_IBU, R_IBU, L_THR, MESO_TARTARIC])
def test_compare_recovers_requested_stereo_from_3d(smiles):
    # RDKit's embedder enforces chirality, so geometry must agree with the
    # input SMILES. This is the same comparison we run on Boltz-2's output,
    # including the explicit Hs that a CIF carries.
    realized = stereo.mol_from_3d(_embed(smiles))
    assert stereo.compare(mol(smiles), realized).status == "correct"


def test_compare_flags_correct_and_flipped():
    assert stereo.compare(mol(S_IBU), mol(S_IBU)).status == "correct"
    check = stereo.compare(mol(S_IBU), mol(R_IBU))
    assert check.status == "flipped"
    assert (check.n_centres, check.n_inverted) == (1, 1)


def test_compare_flags_partial_inversion():
    check = stereo.compare(mol(L_THR), mol(THR_DIA))
    assert check.status == "partial"
    assert (check.n_centres, check.n_inverted) == (2, 1)


def test_compare_is_ambiguous_when_stereo_is_unreadable():
    # Realized geometry with every centre stripped: nothing to compare against.
    stripped = Chem.MolFromSmiles(stereo.flat_canonical(L_THR))
    assert stereo.compare(mol(L_THR), stripped).status == "ambiguous"
    assert stereo.compare(stripped, mol(L_THR)).status == "ambiguous"


def test_compare_rejects_different_constitution():
    assert stereo.compare(mol(S_IBU), mol(S_THAL)).status == "ambiguous"


@pytest.mark.parametrize("requested,realized,status", [
    ("C[C@H](O)/C=C/C", "C[C@H](O)/C=C\\C", "partial"),
    ("C[C@H](O)/C=C/C", "C[C@H](O)C=CC", "ambiguous"),
    ("C[C@H](O)C=CC", "C[C@H](O)/C=C/C", "ambiguous"),
    ("C/C=C/C", "C/C=C/C", "correct"),
    ("C/C=C/C", "C/C=C\\C", "partial"),
    ("C/C=C/C", "CC=CC", "ambiguous"),
    ("C[C@H](O)/C=C/C", "C[C@@H](O)/C=C/C", "flipped"),
    ("C[C@H](O)/C=C/C", "C[C@@H](O)/C=C\\C", "partial"),
])
def test_compare_checks_double_bond_stereo(requested, realized, status):
    assert stereo.compare(mol(requested), mol(realized)).status == status


def test_double_bond_stereo_survives_3d_assignment_and_atom_reordering():
    smiles = "C[C@H](O)/C=C/C"
    realized = stereo.mol_from_3d(_embed(smiles))
    order = list(reversed(range(realized.GetNumAtoms())))
    assert stereo.compare(mol(smiles), Chem.RenumberAtoms(realized, order)).status == "correct"


# -- the reordering regression ----------------------------------------------


@pytest.mark.parametrize("seed", range(12))
def test_atom_reordering_does_not_invent_a_flip(seed):
    """Regression: reordering atoms must not change the verdict.

    Rank-keyed comparison failed this in 6 of 12 reorderings. meso-tartaric
    acid is the worst case -- its two stereocentres are constitutionally
    equivalent and carry opposite CIP labels, so whichever one wins a broken
    tie determines the label map.
    """
    base = mol(MESO_TARTARIC)
    order = list(range(base.GetNumAtoms()))
    random.Random(seed).shuffle(order)
    reordered = Chem.RenumberAtoms(base, order)

    assert Chem.MolToSmiles(reordered) == Chem.MolToSmiles(base)  # same molecule
    assert stereo.compare(base, reordered).status == "correct"
    assert stereo.same_stereochemistry(base, reordered)


@pytest.mark.parametrize("seed", range(6))
def test_atom_reordering_does_not_hide_a_real_flip(seed):
    """The symmetry allowance must not swallow genuine inversions."""
    base = mol(S_IBU)
    flipped = mol(R_IBU)
    order = list(range(flipped.GetNumAtoms()))
    random.Random(seed).shuffle(order)
    assert stereo.compare(base, Chem.RenumberAtoms(flipped, order)).status == "flipped"


# -- same_stereochemistry ----------------------------------------------------


def test_same_stereochemistry_distinguishes_stereoisomers():
    assert stereo.same_stereochemistry(mol(S_IBU), mol(S_IBU))
    assert not stereo.same_stereochemistry(mol(S_IBU), mol(R_IBU))
    assert not stereo.same_stereochemistry(mol(L_THR), mol(THR_DIA))


def test_same_stereochemistry_ignores_explicit_hydrogens():
    assert stereo.same_stereochemistry(mol(S_IBU), Chem.AddHs(mol(S_IBU)))
