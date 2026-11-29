"""Stereo assignment and pair classification.

Two jobs:
  1. What stereochemistry did we ask for, and what did Boltz-2 actually build?
  2. Are two molecules enantiomers, diastereomers, or neither?

Both rest on comparing stereo descriptors between two molecules parsed from
different sources -- an input SMILES and an output CIF -- whose atom orderings
have nothing to do with each other. Getting that correspondence right is the
whole difficulty, and two tempting shortcuts are both wrong:

  * Atom indices are not comparable across two parses.
  * Neither are graph-canonical ranks. `CanonicalRankAtoms(breakTies=True)`
    assigns distinct ranks to constitutionally equivalent atoms, and which of
    them gets the lower rank depends on input atom order. In meso-tartaric acid
    the two stereocentres are equivalent with chirality excluded and carry
    opposite CIP labels, so a reordering swaps their ranks and an identical
    molecule reads as fully inverted. 6 of 12 random reorderings do this.

So `compare` establishes an explicit atom correspondence by substructure match
on constitution alone, and takes the BEST correspondence over the molecule's
automorphisms. That makes the symmetric cases come out right: if some symmetry
of the molecule maps the realized labelling onto the requested one, the two are
the same molecule and the verdict is `correct`, not `flipped`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

# Atom index -> "R" | "S". Meaningful only within the one mol it came from;
# use `compare` to relate labels between two mols.
Labels = dict[int, str]

# Cap on automorphisms considered by `compare`. Highly symmetric ligands can
# have very many; the search breaks early as soon as a perfect match is found.
MAX_MATCHES = 10_000


def _with_cip(mol: Chem.Mol) -> Chem.Mol:
    mol = Chem.Mol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    return mol


def _assigned_labels(mol: Chem.Mol) -> Labels:
    """Read CIP props off a mol that has already been through `_with_cip`."""
    return {
        atom.GetIdx(): atom.GetProp("_CIPCode")
        for atom in mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    }


def labels_from_mol(mol: Chem.Mol) -> Labels:
    """CIP labels keyed by atom index, using the accurate CIP labeller."""
    return _assigned_labels(_with_cip(mol))


def labels_from_smiles(smiles: str) -> Labels:
    return labels_from_mol(_parse(smiles))


def mol_from_3d(mol: Chem.Mol) -> Chem.Mol:
    """A copy whose stereochemistry is re-derived from its conformer.

    This is how we find out what geometry Boltz-2 actually produced, as opposed
    to what the input SMILES requested: any stereo already on the graph is
    discarded and reassigned from coordinates.
    """
    if mol.GetNumConformers() == 0:
        raise ValueError("mol has no conformer")
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def labels_from_3d(mol: Chem.Mol) -> Labels:
    return labels_from_mol(mol_from_3d(mol))


def mirror(smiles: str) -> str:
    """Canonical SMILES of the mirror image: every tetrahedral centre inverted.

    Reflection does not affect double-bond (E/Z) stereo, so only the
    tetrahedral tags are flipped.
    """
    mol = _parse(smiles)
    flip = {
        Chem.ChiralType.CHI_TETRAHEDRAL_CW: Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW: Chem.ChiralType.CHI_TETRAHEDRAL_CW,
    }
    for atom in mol.GetAtoms():
        tag = atom.GetChiralTag()
        if tag in flip:
            atom.SetChiralTag(flip[tag])
    return Chem.MolToSmiles(mol)


def canonical(smiles: str) -> str:
    return Chem.MolToSmiles(_parse(smiles))


def flat_canonical(smiles: str) -> str:
    """Canonical SMILES with all stereochemistry stripped -- the 2D identity."""
    mol = _parse(smiles)
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def unspecified_stereo(smiles: str) -> list[int]:
    """Indices of potential stereo elements that the input leaves undefined.

    Covers tetrahedral centres and double bonds. A molecule with any of these
    cannot be used in a stereochemistry benchmark: there is no fact of the
    matter about what was requested, so there is nothing to verify the
    prediction against.
    """
    mol = _parse(smiles)
    return [
        int(element.centeredOn)
        for element in Chem.FindPotentialStereo(mol)
        if element.specified == Chem.StereoSpecified.Unspecified
    ]


def classify_pair(smiles_a: str, smiles_b: str) -> str:
    """One of: incomplete_stereo, different_constitution, identical,
    enantiomers, diastereomers.

    Enantiomers are defined exactly -- the mirror image of A is B -- rather than
    by counting inverted centres, so meso compounds fall out as `identical`
    instead of being miscalled. StereoAtlas-style archives group by stripped
    SMILES only, which mixes enantiomers and diastereomers together, so this
    check has to run over any candidate set regardless of its source.

    `incomplete_stereo` is checked first and is a rejection, not a relationship.
    Without it an undefined centre reaches the `diastereomers` branch by default
    and a partially-specified ChEMBL structure enters the benchmark as though
    its stereochemistry were known.
    """
    if unspecified_stereo(smiles_a) or unspecified_stereo(smiles_b):
        return "incomplete_stereo"
    ca, cb = canonical(smiles_a), canonical(smiles_b)
    if ca == cb:
        return "identical"
    if flat_canonical(smiles_a) != flat_canonical(smiles_b):
        return "different_constitution"
    if mirror(smiles_a) == cb:
        return "enantiomers"
    return "diastereomers"


@dataclass(frozen=True)
class StereoCheck:
    """Comparison of requested vs realized stereochemistry at every centre."""

    status: str  # correct | flipped | partial | ambiguous
    n_centres: int = 0
    n_inverted: int = 0
    requested: Labels = field(default_factory=dict)
    realized: Labels = field(default_factory=dict)
    n_bonds: int = 0
    n_changed_bonds: int = 0


def compare(requested: Chem.Mol, realized: Chem.Mol) -> StereoCheck:
    """Classify a prediction as correct / flipped / partial / ambiguous.

    Atoms are put in correspondence by substructure match on constitution
    alone, so the two mols may be in any atom order. Every such correspondence
    is tried and the one with the fewest changed stereo elements wins: a symmetry that
    maps the realized labelling onto the requested one means the molecules are
    the same, so symmetric cases are not miscalled as inverted.

    Both tetrahedral CIP labels and double-bond E/Z labels are compared.
    `flipped` means all tetrahedral centres inverted with E/Z unchanged;
    `partial` includes any E/Z change, even for a molecule with no chiral atoms.
    `ambiguous` includes undefined stereo in either molecule.
    """
    # Hs are removed up front, once, so that labels and correspondences are
    # both indexed in the same numbering. A CIF-derived mol carries explicit
    # Hs; stripping them later would shift indices out from under the labels.
    req = _with_cip(Chem.RemoveHs(Chem.Mol(requested)))
    real = _with_cip(Chem.RemoveHs(Chem.Mol(realized)))
    req_labels, real_labels = _assigned_labels(req), _assigned_labels(real)
    req_bonds = [bond for bond in req.GetBonds() if bond.HasProp("_CIPCode")]
    n = len(req_labels)
    blank = StereoCheck("ambiguous", n, 0, req_labels, real_labels, len(req_bonds))
    if n == 0 and not req_bonds:
        return blank
    if any(element.specified != Chem.StereoSpecified.Specified
           for mol in (req, real) for element in Chem.FindPotentialStereo(mol)):
        return blank

    maps = _correspondences(req, real)
    if not maps:
        return blank

    best: tuple[int, int] | None = None
    for mapping in maps:
        inverted = 0
        for idx, label in req_labels.items():
            target = mapping[idx]
            if target not in real_labels:
                inverted = None  # type: ignore[assignment]
                break
            if real_labels[target] != label:
                inverted += 1
        if inverted is None:
            continue
        changed_bonds = 0
        for bond in req_bonds:
            target_bond = real.GetBondBetweenAtoms(
                mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()]
            )
            if target_bond is None or not target_bond.HasProp("_CIPCode"):
                changed_bonds = None
                break
            if target_bond.GetProp("_CIPCode") != bond.GetProp("_CIPCode"):
                changed_bonds += 1
        if changed_bonds is None:
            continue
        changes = (inverted, changed_bonds)
        if best is None or (sum(changes), changes) < (sum(best), best):
            best = changes
        if best == (0, 0):
            break
    if best is None:
        return blank

    inverted, changed_bonds = best
    if best == (0, 0):
        status = "correct"
    elif n > 0 and inverted == n and changed_bonds == 0:
        status = "flipped"
    else:
        status = "partial"
    return StereoCheck(status, n, inverted, req_labels, real_labels,
                       len(req_bonds), changed_bonds)


def check(requested: Labels, realized: Labels) -> StereoCheck:
    """LEGACY: classify by comparing two label dicts key for key.

    Kept only because `stereobench.structure` (merged from the mechanistic-arm
    branch) still calls it. It trusts the caller to have put both dicts in the
    same key space, which is the assumption `compare` exists to avoid -- see
    the module docstring. Prefer `compare`.
    """
    n = len(requested)
    if not requested or set(requested) != set(realized):
        return StereoCheck("ambiguous", n, 0, requested, realized)
    n_inverted = sum(1 for k, v in requested.items() if realized[k] != v)
    status = "correct" if not n_inverted else "flipped" if n_inverted == n else "partial"
    return StereoCheck(status, n, n_inverted, requested, realized)


def same_stereochemistry(mol_a: Chem.Mol, mol_b: Chem.Mol) -> bool:
    """True iff the two mols are the same stereoisomer.

    Note what this does NOT say: two predictions can share every CIP label and
    still differ in conformation, binding pose or protein contacts. This is a
    stereochemical identity test, not a geometric one.
    """
    try:
        a, b = Chem.MolToSmiles(_clean(mol_a)), Chem.MolToSmiles(_clean(mol_b))
    except Exception:
        return False
    return a == b


# -- internals ---------------------------------------------------------------


def _parse(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparseable SMILES: {smiles!r}")
    return mol


def _clean(mol: Chem.Mol) -> Chem.Mol:
    mol = Chem.RemoveHs(Chem.Mol(mol))
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _stripped(mol: Chem.Mol) -> Chem.Mol:
    """Copy with no stereo -- the constitution only. Atom indices preserved."""
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    return mol


def _correspondences(req: Chem.Mol, real: Chem.Mol) -> tuple[tuple[int, ...], ...]:
    """Every atom correspondence from `req` onto `real`, ignoring stereo.

    Indexed by `req` atom index. Includes the molecule's automorphisms, which
    is the point: they are what makes the symmetric cases decidable.
    """
    req_flat, real_flat = _stripped(req), _stripped(real)
    if req_flat.GetNumAtoms() != real_flat.GetNumAtoms():
        return ()
    return real_flat.GetSubstructMatches(
        req_flat, useChirality=False, uniquify=False, maxMatches=MAX_MATCHES
    )
