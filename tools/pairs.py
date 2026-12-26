"""Compute aggregate paired P values only, no subject-level records leave private staging."""
import gzip,json,sys,itertools
from pathlib import Path
import numpy as np
src=Path(sys.argv[1]);public=Path(sys.argv[2])
info=json.loads((public/'index.json').read_text())
assert json.loads((src/'meta.json').read_text())['genes']==info['genes']
n=len(info['genes']); blocks=[]
for s in info['sets']:
 if s['id'] not in ('08','10'):continue
 m=len(s['types'])
 a=np.fromfile(src/(s['id']+'.pb'),dtype='<f8').reshape(n,m,3,3)
 pairs=[]
 for i,j in itertools.combinations(range(1,m),2):
  z=a[:,i]-a[:,j]
  count=np.isfinite(z).sum(axis=2)
  mean=np.nansum(z,axis=2)/count.clip(min=1)
  se=np.sqrt(np.nansum((z-mean[:,:,None])**2,axis=2)/(count*(count-1)).clip(min=1))
  ok=(count>=2)&(se>0)&(se>=10*np.finfo(float).eps*np.abs(mean))
  t=np.abs(mean)/np.where(ok,se,1)
  # Exact two-sided Student probabilities with either 1 or 2 df.
  p=np.where(count==2,2/np.pi*np.arctan2(1,t),2/(np.hypot(t,2**.5)*(np.hypot(t,2**.5)+t)))
  pairs.append(np.where(ok,p,-1))
 blocks.append(np.concatenate(pairs,axis=1))
data=np.concatenate(blocks,axis=1).astype('<f4')
out=public/'pairs';out.mkdir(exist_ok=True)
for i in range(0,n,128):
 (out/f'{i//128}.bin').write_bytes(gzip.compress(data[i:i+128].tobytes(),compresslevel=6,mtime=0))
print(data.shape,sum(f.stat().st_size for f in out.iterdir()))
