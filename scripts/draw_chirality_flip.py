"""Identical-layout wedge diagrams with stereo reassigned from captured 3D poses."""
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from stereobench.stereo import mol_from_3d, labels_from_3d

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'results/structural_case'
OUT = DATA/'ribbon'
OUT.mkdir(exist_ok=True)
mols=[]
for stage,cip in [('initial','S'),('affinity','R')]:
    path=next((DATA/'artifacts/a_r0').rglob(f'*_{stage}.mol'))
    m=mol_from_3d(Chem.MolFromMolFile(str(path)))
    assert labels_from_3d(m)=={1:cip}
    mols.append(m)
# These captures have the same indexed graph; only coordinate-derived stereo differs.
def graph(m):
    return ([a.GetAtomicNum() for a in m.GetAtoms()],
            sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx(),str(b.GetBondType())) for b in m.GetBonds()))
assert graph(mols[0])==graph(mols[1])
rdDepictor.Compute2DCoords(mols[0])
mols[1].RemoveAllConformers()
mols[1].AddConformer(Chem.Conformer(mols[0].GetConformer()))
for i,m in enumerate(mols):
    m.GetAtomWithIdx(1).SetProp('atomNote','S' if i==0 else 'R')
    # Regenerate wedges from stereo re-derived above, using the identical layout.
    for bond in m.GetBonds(): bond.SetBondDir(Chem.BondDir.NONE)
    Chem.WedgeMolBonds(m,m.GetConformer())
    for extension,drawer in [('png',rdMolDraw2D.MolDraw2DCairo(1500,800)),
                             ('svg',rdMolDraw2D.MolDraw2DSVG(1500,800))]:
        opt=drawer.drawOptions()
        opt.bondLineWidth=4
        opt.minFontSize=26
        opt.maxFontSize=44
        opt.annotationFontScale=1.0
        opt.padding=0.08
        opt.addStereoAnnotation=False
        opt.useBWAtomPalette()
        drawer.DrawMolecule(m,highlightAtoms=[1],highlightAtomColors={1:(1.0,0.85,0.48) if i==0 else (0.45,0.82,0.94)},highlightAtomRadii={1:0.42})
        drawer.FinishDrawing()
        content=drawer.GetDrawingText()
        path=OUT/f'chirality_{"S" if i==0 else "R"}.{extension}'
        path.write_bytes(content) if isinstance(content,bytes) else path.write_text(content)
print('Verified S/R from captured 3D; saved matching-layout wedge diagrams.')
