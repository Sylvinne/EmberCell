"""Run from shiny/: python ../tools/summarize.py PRIVATE_STAGE
Only write grouped summaries. No barcodes, individual samples or exact coordinates.
"""
import csv,json,sys
from pathlib import Path
import numpy as np
d=Path(sys.argv[1])
ids='08 09 10 11 13 16'.split()
names={i:(d/(i+'.txt')).read_text(encoding='utf8').splitlines() for i in ids}
genes=sorted(set().union(*names.values()),key=lambda x:(x.lower(),x))
index={s:i for i,s in enumerate(genes)}
meta=[]
for id in ids:
 rows=list(csv.DictReader(open(d/(id+'.csv'),encoding='utf8')))
 def col(key,typ=int):return np.array([a[key] for a in rows],dtype=typ)
 g=col('g'); lib=col('l',float); rep=col('rep')-1
 types,ty=np.unique(col('t',str),return_inverse=True)
 r=ty*3+g+3; nr=(len(types)+1)*3
 def sums(key,w,n):return np.bincount(key,weights=w,minlength=n)
 def bytype(w):return sums(r,w,nr)+np.pad(sums(g,w,3),(0,nr-3))
 N=bytype(None).astype(int)
 xy=np.column_stack((col('x',float),col('y',float)))
 xy-=xy.min(axis=0);xy=np.floor(xy/xy.max()*47.99).astype(int)
 key=g*2304+xy[:,1]*48+xy[:,0]
 count=np.bincount(key,minlength=6912)
 bins=np.flatnonzero(count>=10)
 bid=np.full(6912,len(bins));bid[bins]=np.arange(len(bins));b=bid[key]
 major=np.bincount(key*len(types)+ty,minlength=6912*len(types)).reshape(-1,len(types)).argmax(1)
 meta.append(dict(id=id,types=['All']+types.tolist(),n=N.tolist(),grid=[[int(k),int(count[k]),int(major[k])+1] for k in bins]))
 p=np.fromfile(d/(id+'.p'),dtype='<i4')
 ii,xx=[np.memmap('cache/'+id+'.'+k,dtype='<i4',mode='r') for k in 'ix']
 assert len(p)==len(names[id])+1 and p[-1]==len(ii)==len(xx)
 # Columns per group: mean CP10K, detected count, 32 positive log bins, P or sentinel.
 a=np.memmap(d/(id+'.bin'),dtype='<f4',mode='w+',shape=(len(genes),nr,35))
 a[:,:,0]=-1;a[:,:,34]=-1
 grid=np.memmap(d/(id+'.grid'),dtype='u1',mode='w+',shape=(len(genes),len(bins)))
 test=id in ('08','10')
 if test:
  krep=rep%3
  assert all(len(set(rep[g==j]))==3 and len(set(krep[g==j]))==3 for j in range(3))
  def pb(sel,w):
   return (sums(r[sel]*3+krep[sel],w,nr*3)+np.pad(sums(g[sel]*3+krep[sel],w,9),(0,nr*3-9)))
  ns=pb(slice(None),None);ls=pb(slice(None),lib)
  pbout=np.full((len(genes),nr*3),np.nan,dtype='<f8')
 for j,name in enumerate(names[id]):
  k=index[name];sl=slice(p[j],p[j+1]);h=ii[sl];v=xx[sl];nz=v>0;h=h[nz];v=v[nz]
  cp=v*1e4/lib[h];log=np.log1p(cp);hist=np.minimum((log*4).astype(int),31)
  dest=a[k]
  for group,sz in [(r[h],nr),(g[h],3)]:
   dest[:sz,0]=sums(group,cp,sz)/N[:sz].clip(1)
   dest[:sz,1]=sums(group,None,sz)
   dest[:sz,2:34]=sums(group*32+hist,None,sz*32).reshape(sz,32)
  dest[N<10,:]=-1
  grid[k]=np.rint(255*np.minimum(sums(b[h],log,len(bins)+1)[:-1]/count[bins]/6,1))
  if test:
   pbout[k]=np.where(ns>=20,np.log2(1+pb(h,v)*1e6/ls.clip(1)),np.nan)
 a.flush();grid.flush()
 if test:pbout.tofile(d/(id+'.pb'))
 print(id,len(bins),len(names[id]),flush=True)
(d/'meta.json').write_text(json.dumps(dict(genes=genes,sets=meta),separators=(',',':')),encoding='utf8')
