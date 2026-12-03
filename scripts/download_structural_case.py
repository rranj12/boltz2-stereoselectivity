"""Download only saved case-study artifacts from Modal storage; launches no compute."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import modal
volume=modal.Volume.from_name('cs279-boltz-stereo-pilot')
out=Path(__file__).resolve().parents[1]/'results/structural_case/artifacts'
entries=[]
for arm in ('a','b'):
 for rep in range(6):
  name=f'CHEMBL3633801__CHEMBL3633803__CHEMBL3635__{arm}_native__r{rep}'
  root=f'runs/{name}'
  for e in volume.iterdir(root,recursive=True):
   if e.type.name=='FILE' and (e.path.endswith(('.cif','.mol','.json','.yaml')) or ('affinity_call_' in e.path and e.path.endswith('.npz')) or 'pre_affinity_' in e.path):
    entries.append((e,out/f'{arm}_r{rep}'/Path(e.path).relative_to(root)))
def download(item):
 e,p=item
 p.parent.mkdir(parents=True,exist_ok=True)
 if not p.exists() or p.stat().st_size!=e.size:
  with p.open('wb') as f:
   for chunk in volume.read_file(e.path): f.write(chunk)
 assert p.stat().st_size==e.size
with ThreadPoolExecutor(max_workers=8) as pool: list(pool.map(download,entries))
print(f'Downloaded {len(entries)} files, {sum(e.size for e,p in entries)} bytes. No compute launched.')
