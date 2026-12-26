"""Dominant annotated class on overlapping 7x7 neighbourhoods, no point coordinates."""
import numpy as np,sys,csv,json,gzip
from pathlib import Path
src=Path(sys.argv[1]);out=Path(sys.argv[2])
meta=json.loads((out/'index.json').read_text())
atlas={}
for s in meta['sets']:
 rows=list(csv.DictReader(open(src/(s['id']+'.csv'),encoding='utf8')))
 def col(k,t):return np.array([r[k] for r in rows],dtype=t)
 g=col('g',int)
 ty=np.array([s['types'].index(r['t']) for r in rows],int)
 xy=np.stack([col('x',float),col('y',float)]).T;xy-=xy.min(0)
 xy=xy/xy.max()*139+4
 x,y=xy.astype(int).T
 def draw(sel):
  z=np.zeros((len(s['types']),148,148),dtype=int)
  np.add.at(z,(ty[sel],y[sel],x[sel]),1)
  f=np.pad(z,((0,0),(3,4),(3,4))).cumsum(1).cumsum(2)
  a=f[:,7:,7:]+f[:,:-7,:-7]-f[:,7:,:-7]-f[:,:-7,7:]
  a=np.roll(a,(1,1),axis=(1,2))
  m=a.argmax(0);m[a.sum(0)<10]=0
  return m.astype('uint8').tobytes()
 atlas[s['id']]=b''.join(draw(g==j if j!=3 else g>=0) for j in range(4))
(out/'atlas.bin').write_bytes(gzip.compress(b''.join(atlas.values()),mtime=0))
