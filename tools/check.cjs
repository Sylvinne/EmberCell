// Run from repository root. Optional private cache directory is not part of the repository.
const fs=require('node:fs'),vm=require('node:vm'),z=require('node:zlib'),assert=require('node:assert/strict')
const ctx={console,assert,fs,cache:process.argv[2],read:p=>JSON.parse(fs.readFileSync(p)),blob:fs.openAsBlob,
 binaryFile:p=>{const b=z.gunzipSync(fs.readFileSync(p));return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)}};
const src=['detail','atlas','app'].map(x=>fs.readFileSync('docs/'+x+'.js','utf8')).join('\n');
vm.runInNewContext(src+'\n('+check.toString()+')()',ctx).catch(e=>{console.error(e);process.exitCode=1})
async function check(){
 meta=read('docs/data/index.json');
 const k=meta.genes.indexOf('Lars2'),data='docs/data/';
 cur=unpack(meta,k,binaryFile(data+Math.floor(k/64)+'.bin'));
 attachPairs(cur,k,binaryFile(data+'pairs/'+Math.floor(k/128)+'.bin'));
 const w=meta.sets.reduce((a,v)=>a+v.grid.length,0);
 assert.equal(w,5643);
 assert.equal(binaryFile(data+'atlas.bin').byteLength,6*4*148*148);
 for(let j=0;j<meta.genes.length;j+=128)assert.equal(binaryFile(data+'pairs/'+j/128+'.bin').byteLength,4*444*Math.min(128,meta.genes.length-j));
 const els={};globalThis.document={getElementById:key=>els[key]};
 for(const s of cur.sets){els['c'+s.id]={checked:true};picks[s.id]=new Set()}
 const rows=selectRows();assert.ok(Math.abs(rows[0].gs[0].mean-22.543866)<.00001);
 assert.equal(comparisons(rows).filter(t=>t.q!=null).length,6);
 for(const s of cur.sets)for(let i=1;i<s.types.length;i++)picks[s.id].add(i);
 const all=selectRows();
 assert.equal(all.length,108);
 ref='Liver sn / Kup';
 ref=all.find(r=>r.label===names['08']&&r.type==='Kup').key;
 const ts=violinTests(all);
 assert.ok(ts.some(t=>t.q!=null));assert.ok(ts.every(t=>!t.q||t.r.s.id==='08'));
 if(!cache)return;
 for(const s of cur.sets){
  const f=cache+'/'+s.id;
  const a=parseIndex(fs.readFileSync(f+'.ec','utf8'),s);
  localCache.set(s.id,{...a,i:await blob(f+'.i'),x:await blob(f+'.x')})
 }
 await attachLocal(cur);
 const exact=selectRows();
 let tests=0;
 exact.forEach((r,j)=>r.gs.forEach((g,i)=>{
  const x=all[j].gs[i];
  if(x.mean!=null)assert.ok(Math.abs(x.mean-g.mean)<1e-4);
  if(!['08','10'].includes(r.s.id))return;
  for(const b of exact.filter(z=>z.s.id===r.s.id&&z.t>r.t)){
   const p=pairP(r,b,i),u=pairedLocal(g,b.gs[i],false);
   if(p!==null||u!==null){assert.ok(p!=null&&u!=null&&Math.abs(u-p)<.000001);tests++}
  }
 }));
 console.log('Verified',tests,'paired tests and',exact.length,'type rows');
}

