"""CPU-only structural audit of the CHEMBL3633801/3633803 native runs.

Input: downloaded Modal artifacts in results/structural_case/artifacts/{a,b}_r{0..5}.
Output: metrics, named complexes, and pocket-aligned poses for PyMOL.
"""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from stereobench.stereo import mol_from_3d, labels_from_3d, labels_from_smiles, compare
from stereobench.structure import parse_atom_sites

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/structural_case'


def fit(mobile, target):
    """Proper Kabsch rotation for row vectors: never permit a reflection."""
    x, y = np.asarray(mobile), np.asarray(target)
    u, _, vt = np.linalg.svd((x-x.mean(0)).T @ (y-y.mean(0)))
    d = np.eye(3)
    d[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ d @ vt
    return rotation, y.mean(0)-x.mean(0) @ rotation


def rms(x, y):
    return float(np.sqrt(np.mean(np.sum((np.asarray(x)-y)**2, axis=1))))


def protein_fit(mobile, target, pocket=True):
    keys = sorted(set(mobile['protein']) & set(target['protein']))
    keys = [k for k in keys if k[2] == 'CA']
    if pocket:
        ligand = target['mol'].GetConformer().GetPositions()
        keys = [k for k in keys if np.min(np.linalg.norm(target['protein'][k][0]-ligand, axis=1)) <= 8]
    if len(keys) < 3:
        raise ValueError('Insufficient corresponding protein CA atoms')
    x = np.array([mobile['protein'][k][0] for k in keys])
    y = np.array([target['protein'][k][0] for k in keys])
    r, t = fit(x, y)
    return r, t, rms(x @ r+t, y), len(keys)


def mapping_rms(mobile, target, rotation=None, translation=None, ligand_fit=False):
    # Enumerate graph automorphisms; chirality is deliberately assessed separately.
    query = Chem.Mol(mobile['mol']); reference = Chem.Mol(target['mol'])
    Chem.RemoveStereochemistry(query); Chem.RemoveStereochemistry(reference)
    matches = reference.GetSubstructMatches(query, uniquify=False, useChirality=False, maxMatches=10000)
    assert matches and len(matches) < 10000
    x = mobile['mol'].GetConformer().GetPositions()
    if rotation is not None: x = x @ rotation + translation
    y = target['mol'].GetConformer().GetPositions()
    values = []
    for match in matches:
        ym = y[list(match)]
        if ligand_fit:
            r, t = fit(x, ym); values.append(rms(x @ r+t, ym))
        else: values.append(rms(x, ym))
    return min(values)


def load_run(arm, rep):
    folder = OUT / 'artifacts' / f'{arm}_r{rep}'
    report = json.loads((folder/'report.json').read_text())
    initial = np.load(next(folder.rglob('pre_affinity*.npz')), allow_pickle=False)
    captured = np.load(next(folder.rglob('*affinity_call_0.npz')), allow_pickle=False)
    second = np.load(next(folder.rglob('*affinity_call_1.npz')), allow_pickle=False)
    assert np.array_equal(captured['coords'], second['coords'])
    atoms, residues, chains = initial['atoms'], initial['residues'], initial['chains']
    cif = parse_atom_sites(next(folder.rglob('*.cif')))
    assert len(cif) == len(atoms)
    assert max(abs(np.array([[a.x,a.y,a.z] for a in cif])-atoms['coords']).flat) < 1e-4
    protein = {}
    for chain in chains:
        if chain['mol_type'] != 0: continue
        for res in residues[chain['res_idx']:chain['res_idx']+chain['res_num']]:
            for atom in atoms[res['atom_idx']:res['atom_idx']+res['atom_num']]:
                if atom['is_present']:
                    key = (int(chain['asym_id']), int(res['res_idx']), str(atom['name']))
                    protein[key] = (np.array(atom['coords'], dtype=float), str(res['name']))
    cp3protein = {}
    for i in np.flatnonzero(captured['atom_pad_mask'] & ~captured['ligand_mask']):
        token = captured['atom_token_index'][i]
        key = (int(captured['token_asym_id'][token]), int(captured['token_residue_index'][token]), str(captured['atom_names'][i]))
        assert key in protein and key not in cp3protein
        cp3protein[key] = (np.array(captured['coords'][i], dtype=float), protein[key][1])
    poses = []
    for stage, suffix, prot in [('cp2','initial',protein),('cp3','affinity',cp3protein)]:
        mol = Chem.MolFromMolFile(str(next(folder.rglob(f'*_{suffix}.mol'))), removeHs=True)
        assert mol is not None
        if stage == 'cp3':
            names = captured['atom_names'][captured['ligand_mask']]
            xyz = captured['coords'][captured['ligand_mask']]
        else:
            chain = chains[chains['name']=='B'][0]
            ligatoms = atoms[chain['atom_idx']:chain['atom_idx']+chain['atom_num']]
            names, xyz = ligatoms['name'], ligatoms['coords']
        # MOL lacks Boltz names. Recover by exact coordinates to its 4-decimal precision.
        distances = np.linalg.norm(mol.GetConformer().GetPositions()[:,None]-xyz[None], axis=2)
        mapping = distances.argmin(1)
        assert len(set(mapping)) == mol.GetNumAtoms() == 29
        assert distances[np.arange(len(mapping)),mapping].max() < 1e-3
        for i,j in enumerate(mapping):
            mol.GetAtomWithIdx(i).SetProp('name',str(names[j]))
            mol.GetConformer().SetAtomPosition(i,xyz[j].astype(float).tolist())
        mol = mol_from_3d(mol)
        verdict = compare(Chem.MolFromSmiles(report['case']['smiles']), mol).status
        assert verdict == report[suffix]['status']
        poses.append(dict(id=f'{arm}_r{rep}_{stage}', arm=arm, rep=rep, stage=stage,
                          mol=mol, protein=prot, report=report, verdict=verdict))
    return poses


def geometry(pose):
    mol, protein = pose['mol'], pose['protein']
    xyz = mol.GetConformer().GetPositions()
    keys = sorted(protein)
    pxyz = np.array([protein[k][0] for k in keys])
    elements = [k[2][0] for k in keys]  # standard amino-acid heavy atom names
    pt = Chem.GetPeriodicTable()
    lr = np.array([pt.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])
    pr = np.array([pt.GetRvdw(e) for e in elements])
    distances = np.linalg.norm(xyz[:,None]-pxyz[None],axis=2)
    overlaps = lr[:,None]+pr[None]-distances
    hits = np.argwhere(overlaps > 0.8)
    clashes = [dict(ligand_atom=mol.GetAtomWithIdx(int(i)).GetProp('name'),
                    residue=f'{protein[keys[j]][1]}{keys[j][1]+1}',protein_atom=keys[j][2],
                    distance_A=float(distances[i,j]),vdw_overlap_A=float(overlaps[i,j])) for i,j in hits]
    hmol = Chem.AddHs(mol, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(hmol)
    assert props is not None
    bonds=[]
    for b in mol.GetBonds():
        i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        params=props.GetMMFFBondStretchParams(hmol,i,j)
        assert params is not None
        length=float(np.linalg.norm(xyz[i]-xyz[j])); ideal=float(params[2])
        bonds.append(dict(atoms=[mol.GetAtomWithIdx(k).GetProp('name') for k in (i,j)],length_A=length,mmff_r0_A=ideal,deviation_A=length-ideal))
    angles=[]
    for atom in mol.GetAtoms():
        j=atom.GetIdx(); neighbors=[a.GetIdx() for a in atom.GetNeighbors()]
        for n,i in enumerate(neighbors):
            for k in neighbors[n+1:]:
                params=props.GetMMFFAngleBendParams(hmol,i,j,k)
                assert params is not None
                x,y=xyz[i]-xyz[j],xyz[k]-xyz[j]
                angle=float(np.degrees(np.arccos(np.clip(np.dot(x,y)/np.linalg.norm(x)/np.linalg.norm(y),-1,1))))
                angles.append(dict(atoms=[mol.GetAtomWithIdx(q).GetProp('name') for q in (i,j,k)],angle_deg=angle,mmff_theta0_deg=float(params[2]),deviation_deg=angle-float(params[2])))
    labels=labels_from_3d(mol)
    centre=next(iter(labels)); ns=sorted(a.GetIdx() for a in mol.GetAtomWithIdx(centre).GetNeighbors())
    assert len(labels)==1 and len(ns)==3
    volume=float(np.linalg.det(xyz[ns]-xyz[centre]))
    return dict(id=pose['id'],requested=next(iter(labels_from_smiles(pose['report']['case']['smiles']).values())),
                realized=labels[centre],verdict=pose['verdict'],centre_atom=mol.GetAtomWithIdx(centre).GetProp('name'),
                signed_triple_product_A3=volume,protein_atoms=len(keys),
                closest_protein_contact_A=float(distances.min()),overlaps_gt_0_4_A=int((overlaps>0.4).sum()),
                overlaps_gt_0_8_A=len(clashes),contacts_lt_2_A=int((distances<2).sum()),
                max_bond_deviation_A=max(abs(b['deviation_A']) for b in bonds),
                max_angle_deviation_deg=max(abs(a['deviation_deg']) for a in angles),
                bonds_gt_0_15_A=sum(abs(b['deviation_A'])>0.15 for b in bonds),
                angles_gt_20_deg=sum(abs(a['deviation_deg'])>20 for a in angles),
                clashes=clashes,bonds=bonds,angles=angles)


def export(pose, target):
    rotation,translation,_,_=protein_fit(pose,target)
    path=OUT/'poses'; path.mkdir(exist_ok=True)
    lines=[]
    for serial,(key,(coord,resname)) in enumerate(sorted(pose['protein'].items()),1):
        x,y,z=coord @ rotation+translation
        lines.append(f'ATOM  {serial:5d} {key[2]:>4s} {resname:3s} A{key[1]+1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {key[2][0]:>2s}')
    (path/f"{pose['id']}_protein.pdb").write_text('\n'.join(lines)+'\nEND\n')
    mol=Chem.Mol(pose['mol']); coords=mol.GetConformer().GetPositions() @ rotation+translation
    for i,p in enumerate(coords): mol.GetConformer().SetAtomPosition(i,p.tolist())
    Chem.MolToMolFile(mol,str(path/f"{pose['id']}_ligand.mol"))


def main():
    poses=[p for rep in range(6) for arm in ('a','b') for p in load_run(arm,rep)]
    by_id={p['id']:p for p in poses}
    metrics=[geometry(p) for p in poses]
    comparisons=[]
    for rep in range(6):
        pairs=[(f'b_r{rep}_{s}',f'a_r{rep}_{s}') for s in ('cp2','cp3')]
        pairs += [(f'{a}_r{rep}_cp3',f'{a}_r{rep}_cp2') for a in ('a','b')]
        for mob,tar in pairs:
            m,t=by_id[mob],by_id[tar]
            row=dict(mobile=mob,target=tar,same_stereoisomer=Chem.MolToSmiles(m['mol'])==Chem.MolToSmiles(t['mol']),ligand_fit_rmsd_A=mapping_rms(m,t,ligand_fit=True))
            for pocket in (False,True):
                r,v,prms,n=protein_fit(m,t,pocket=pocket); prefix='pocket' if pocket else 'common'
                row.update({f'{prefix}_CA_rmsd_A':prms,f'{prefix}_CA_n':n,f'{prefix}_ligand_rmsd_A':mapping_rms(m,t,r,v)})
            comparisons.append(row)
    (OUT/'metrics.json').write_text(json.dumps(dict(geometry=metrics,comparisons=comparisons),indent=2)+'\n')
    for name,rows in [('geometry', [{k:v for k,v in m.items() if k not in ('clashes','bonds','angles')} for m in metrics]),('comparisons',comparisons)]:
        with (OUT/f'{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for p in poses:
        if p['rep']==0: export(p,by_id['a_r0_cp3'])
    hashes={str(p.relative_to(OUT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((OUT/'artifacts').rglob('*')) if p.is_file()}
    (OUT/'input_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    print(json.dumps(dict(geometry=[{k:v for k,v in m.items() if k not in ('bonds','angles','clashes')} for m in metrics[:4]],comparisons=comparisons[:4]),indent=2))


if __name__=='__main__': main()
