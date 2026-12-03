"""Guard against hiding pose shifts or chirality changes during alignment."""
import numpy as np
from rdkit import Chem
from structural_case import fit, rms, mapping_rms, protein_fit


def test_fit_removes_rigid_motion_but_not_reflection():
    x = np.array([[0.,0,0],[1,0,0],[0,2,0],[0,0,3]])
    rotation = np.array([[0.,-1,0],[1,0,0],[0,0,1]])
    y = x @ rotation + [3,2,1]
    r,t = fit(x,y)
    assert rms(x @ r+t,y) < 1e-12
    reflected = x * [-1,1,1]
    r,t = fit(x,reflected)
    assert np.linalg.det(r) > 0.999999
    assert rms(x @ r+t,reflected) > 0.5


def pose(coords):
    mol = Chem.MolFromSmiles('CCO')
    conf = Chem.Conformer(3)
    for i,p in enumerate(coords): conf.SetAtomPosition(i,list(map(float,p)))
    mol.AddConformer(conf)
    return {'mol':mol}


def test_atom_correspondence_survives_reordering():
    original = pose([[0,0,0],[1,0,0],[2,1,0]])
    reordered = {'mol':Chem.RenumberAtoms(original['mol'],[2,0,1])}
    assert mapping_rms(original,reordered) == 0


def test_protein_alignment_preserves_ligand_displacement():
    a = pose([[0,0,0],[1,0,0],[2,1,0]])
    b = pose([[0,0,4],[1,0,4],[2,1,4]])
    protein = {(0,i,'CA'):(np.array(p,float),'ALA') for i,p in enumerate([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])}
    a['protein'] = b['protein'] = protein
    r,t,_,n = protein_fit(a,b)
    assert n == 4
    assert abs(mapping_rms(a,b,r,t)-4) < 1e-12
    assert mapping_rms(a,b,ligand_fit=True) < 1e-12
