import gzip,sys,json
import numpy as np
from pathlib import Path
d=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
meta=json.loads((d/'meta.json').read_text())
n=len(meta['genes'])
parts=[]
for ds in meta['sets']:
 id=ds['id']
 a=np.memmap(d/(id+'.bin'),dtype='<f4',mode='c',shape=(n,len(ds['n']),35))
 if id in ('08','10'):
  a[:,:,34]=np.fromfile(d/(id+'.test'),dtype='<f4').reshape(n,-1)
 assert np.all((a[:,:,0]<0)|(a[:,:,1]==a[:,:,2:34].sum(axis=2)))
 grid=np.memmap(d/(id+'.grid'),dtype='u1',mode='r',shape=(n,len(ds['grid'])))
 parts.append((a,grid))
step=64
meta['step']=step
(out/'index.json').write_text(json.dumps(meta,separators=(',',':')),encoding='utf8')
for start in range(0,n,step):
 chunk=b''.join(arr[start:start+step].tobytes() for i in range(2) for arr in [p[i] for p in parts])
 (out/f'{start//step}.bin').write_bytes(gzip.compress(chunk,compresslevel=5,mtime=0))
print(n,sum(f.stat().st_size for f in out.iterdir()))
