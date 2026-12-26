'use strict';
const localCache=new Map();
let atlas=null,ref='Y-NCD',viewGroup='All',testRows=[],mapPairs=null,privateJob=0;
function parseIndex(text,s){
 const lines=text.trim().split(/\r?\n/);
 if(lines[0]!=='EmberCell-1')throw Error('索引版本错误');
 const genes=lines[1].split('\t'),p=lines[2].split('\t').map(Number);
 const points=lines.slice(3).map(l=>{
  const [x,y,lib,g,t,sample]=l.split('\t');
  return {x:+x,y:+y,lib:+lib,g:+g,t:s.types.indexOf(t),sample}
 });
 if(p.length!==genes.length+1||points.length!==s.n.slice(0,3).reduce((x,y)=>x+y)||points.some(v=>v.t<1||!(v.lib>0)||!Number.isFinite(v.x+v.y)||![0,1,2].includes(v.g)))throw Error('索引与当前数据不匹配');
 return {genes,p,points}
}
async function connect(input){
 const ticket=++privateJob, files=Array.from(input.files),find=name=>files.find(f=>f.name===name);
 try{
  const bundle=new Map();
  for(const s of meta.sets){
   const ec=find(s.id+'.ec'),i=find(s.id+'.i'),x=find(s.id+'.x');
   if(!ec&&!i&&!x)continue;
   if(!ec||!i||!x)throw Error(s.id+' 需要同编号 .ec、.i、.x 三个文件');
   const m=parseIndex(await ec.text(),s);
   if(m.p.at(-1)*4!==i.size||i.size!==x.size)throw Error('文件尺寸与索引不符');
   bundle.set(s.id,{...m,i,x})
  }
  if(!bundle.size)throw Error('请选择完整索引');
  if(ticket!==privateJob)return;
  localCache.clear();for(const [id,item] of bundle)localCache.set(id,item);
  $('localStatus').textContent='已连接 '+[...bundle.keys()].join('、')+' · 仅本次会话有效';
  await search()
 }catch(e){$('localStatus').textContent=e.message}
}
async function attachLocal(next){
 for(const s of next.sets){
  const cache=localCache.get(s.id);if(!cache)continue;
  const k=cache.genes.indexOf(next.gene);if(k<0)continue;
  const part=async file=>new Int32Array(await file.slice(4*cache.p[k],4*cache.p[k+1]).arrayBuffer());
  const [i,x]=await Promise.all([part(cache.i),part(cache.x)]);
  const counts=new Float64Array(cache.points.length);
  for(let j=0;j<i.length;j++)counts[i[j]]=x[j];
  s.points=cache.points.map((p,j)=>({...p,raw:counts[j],value:Math.log1p(1e4*counts[j]/p.lib)}))
 }
}
function resetLocal(){
 privateJob++;localCache.clear();mapPairs=null;
 $('local').value='';$('pairs').value='';$('localStatus').textContent='本地文件已断开';$('pairStatus').textContent='';search()
}
async function loadPairMap(file){
 mapPairs=null;
 try{
  if(!file)throw Error('未加载配对表');
  const lines=(await file.text()).trim().replaceAll('"','').split(/\r?\n/);
  if(lines.shift().trim()!=='sample,mouse')throw Error('需要两列 sample,mouse');
  const seen=new Set(),group=new Map(),a=new Map();
  for(const line of lines){
   const [sample,id,...more]=line.split(',').map(s=>s.trim());
   const m=/^(Liver|Kidney)_(YC|YH|OC)[123]$/.exec(sample);
   if(!m||more.length||!id||seen.has(m[1]+':'+id)||a.has(sample)||(group.has(id)&&group.get(id)!==m[2]))throw Error('样本名、配对唯一性或组别有误');
   a.set(sample,id);seen.add(m[1]+':'+id);group.set(id,m[2])
  }
  mapPairs=a;$('pairStatus').textContent='已读取 '+a.size+' 条样本映射，仅用于本次会话'
 }catch(e){$('pairStatus').textContent=e.message}
 render()
}
function localGroup(s,t,g){
 const vals=[],units=new Map();let sum=0,pos=0;
 for(const v of s.points)if(v.g===g&&(!t||v.t===t)){
  vals.push(v.value);sum+=v.raw*1e4/v.lib;if(v.raw>0)pos++;
  const u=units.get(v.sample)||[0,0,0];u[0]++;u[1]+=v.raw;u[2]+=v.lib;units.set(v.sample,u)
 }
 vals.sort((a,b)=>a-b);
 return {vals,units,n:vals.length,mean:vals.length?sum/vals.length:null,pos:vals.length?pos*100/vals.length:null}
}
function pairedLocal(a,b,cross){
 if(!a?.units||!b?.units||(cross&&!mapPairs))return null;
 function samples(g){
  const r=new Map();for(const [s,[n,x,y]] of g.units){
   const id=cross?mapPairs.get(s):s;
   if(id&&n>=20)r.set(id,Math.log2(1+1e6*x/y))
  }return r
 }
 const left=samples(a),right=samples(b),v=[];
 for(const [id,y] of left)if(right.has(id))v.push(y-right.get(id));
 const n=v.length;if(n<2||n>3)return null;
 const mean=v.reduce((x,y)=>x+y)/n,se=Math.sqrt(v.reduce((x,y)=>x+(y-mean)**2,0)/(n*(n-1)));
 if(!(se>0)||se<10*Number.EPSILON*Math.abs(mean))return null;
 const t=Math.abs(mean/se),h=Math.hypot(t,Math.SQRT2);
 return n===2?2*Math.atan2(1,t)/Math.PI:2/(h*(h+t))
}
function pairP(r,b,g){
 if(!['08','10'].includes(r.s.id)||!['08','10'].includes(b.s.id))return null;
 if(r.s.id!==b.s.id)return pairedLocal(r.gs[g],b.gs[g],true);
 if(!r.t||!b.t)return null;
 const i=Math.min(r.t,b.t)-1,j=Math.max(r.t,b.t)-1,m=r.s.types.length-1;
 const k=i*(2*m-i-1)/2+j-i-1;
 const p=r.s.pairs?.[3*k+g];
 return p>=0?p:null
}
function attachPairs(next,k,buf){
 const n=next.sets.filter(s=>['08','10'].includes(s.id)),w=n.map(s=>3*(s.types.length-1)*(s.types.length-2)/2);
 let j=(k%128)*(w[0]+w[1]);
 n.forEach((s,i)=>{s.pairs=new Float32Array(buf,j*4,w[i]);j+=w[i]})
}
function violinTests(rows){
 const b=rows.find(r=>r.key===ref),rg=groups.indexOf(ref);
 const tests=rows.flatMap(r=>r.gs.map((a,i)=>{
  const other=b?b.gs[i]:r.gs[rg],base=b?r===b:i===rg;
  let p=null,status='NT';
  if(!base&&a.mean!=null&&other?.mean!=null){
   if(b){p=pairP(r,b,i);status='paired'}
   else{const j=i+rg-1;p=r.gs[j].p;status='Welch'}
  }
  return {r,i,base,p:Number.isFinite(p)&&p>=0?p:null,status}
 }));
 const valid=tests.filter(x=>x.p!=null).sort((x,y)=>x.p-y.p);
 let v=1;for(let j=valid.length-1;j>=0;j--)v=valid[j].q=Math.min(v,valid[j].p*valid.length/(j+1));
 for(const t of tests)t.symbol=t.r.gs[t.i].mean==null?'NA':t.base?'ref':stars(t.q);
 return tests
}
function density(g,limit,col){
 let samples=[],median;
 if(g.vals){
  const v=g.vals,n=v.length;median=(v[(n-1)>>1]+v[n>>1])/2;
  const m=v.reduce((a,b)=>a+b,0)/n,sd=Math.sqrt(v.reduce((a,b)=>a+(b-m)**2,0)/Math.max(1,n-1));
  const iqr=v[Math.floor(.75*n)]-v[Math.floor(.25*n)];
  const bw=.9*(Math.min(sd,iqr/1.34)||sd||.1)*n**(-.2);
  for(let j=0;j<=150;j++){
   const x=j*limit/150;
   let y=0;if(x>=v[0]&&x<=v[n-1])for(const z of v)if(Math.abs(z-x)<5*bw)y+=Math.exp(-.5*((z-x)/bw)**2);
   samples.push([x,y])
  }
 }else{
  const counts=[g.n-Array.from(g.hist).reduce((a,b)=>a+b,0),...g.hist];let cum=0;
  counts.forEach((c,i)=>{cum+=c;if(cum>=g.n/2&&median===undefined)median=i?i*.25-.125:0});
  for(let j=0;j<=128;j++){
   const x=j/16;
   samples.push([x,counts.reduce((sum,v,i)=>sum+v*Math.exp(-.5*((x-(i ? .25*i-.125 : 0))/.145)**2),0)])
  }
 }
 const X=x=>10+216*x/limit,peak=Math.max(1,...samples.map(x=>x[1]));
 const side=sign=>samples.map(([x,y])=>X(x).toFixed(1)+','+(36+sign*y/peak*28).toFixed(1));
 const point=X(median);
 return '<svg width="238" viewBox="0 0 238 86"><path d="M10 36H226" stroke="#ccb8b8"/><polygon fill="'+col+'" fill-opacity=".86" points="'+side(1).concat(side(-1).reverse()).join(' ')+'"/><circle cx="'+point+'" cy="36" r="4" stroke="#331d2b" fill="white"/>'+[0,2,4,6,8,10,12].filter(x=>x<=limit).map(x=>'<text x="'+X(x)+'" y="81" text-anchor="middle" font-size="10">'+x+'</text>').join('')+'</svg>'
}
function violinView(rows){
 if(!groups.includes(ref)&&!rows.some(r=>r.key===ref&&r.t))ref=groups[0];
 const opts=(choices,x)=>choices.map(([k,s])=>'<option value="'+esc(k)+'" '+(k===x?'selected':'')+'>'+esc(s)+'</option>').join('');
 const refs=groups.map(g=>[g,'同一行对比 '+g]).concat(rows.filter(r=>r.t).map(r=>[r.key,'同组对比 '+r.label+' / '+r.type]));
 const display=groups.map((g,i)=>[g,i]).filter(([g])=>viewGroup==='All'||g===viewGroup);
 testRows=violinTests(rows);
 const max=Math.ceil(Math.max(8,...rows.flatMap(r=>r.gs.map(g=>g.vals?.at(-1)||0))));
 let html='<div class="picker"><label>显著性参照<select id="reference">'+opts(refs,ref)+'</select></label><label>显示分组<select id="showGroup">'+opts([["All","全部三组"],...groups.map(g=>[g,g])],viewGroup)+'</select></label><button id="vexport">导出检验结果</button></div><p>左侧多选后每个细胞类型独立成行。横轴 ln(1 + CP10K)　白点为中位数　ref 参照　ns 未显著　NT 未检验</p>';
 for(const mode of ['sn','sc']){
  const a=rows.filter(r=>r.label.endsWith(mode));if(!a.length)continue;
  html+='<h2>'+(mode==='sn'?'单核':'单细胞')+' RNA-seq</h2>'+table(['组织 / 细胞类型',...display.map(x=>x[0])],a.map(r=>'<tr>'+rowTitle(r)+display.map(([name,i])=>{
   const g=r.gs[i],t=testRows.find(z=>z.r===r&&z.i===i);
   return g.mean==null?'<td>—</td>':'<td class="violin"><b>'+t.symbol+'</b>'+density(g,max,colors[i])+'<small>n='+g.n+' · '+(t.q==null?(g.vals?'逐细胞':'分箱'):'BH '+fmt(t.q))+'</small></td>'
  }).join('')+'</tr>').join(''))
 }
 html+='<details><summary>查看检验明细 · 原始 P 与 BH 校正值</summary>'+table(['细胞类型','实验组','方法','P','BH','标记'],testRows.filter(t=>viewGroup==='All'||groups[t.i]===viewGroup).map(t=>'<tr>'+rowTitle(t.r)+'<td>'+groups[t.i]+'</td><td>'+(t.p==null?'—':t.status)+'</td><td>'+fmt(t.p)+'</td><td>'+fmt(t.q)+'</td><td>'+t.symbol+'</td></tr>').join(''))+'</details>';
 $('chart').innerHTML=html;
 $('reference').onchange=e=>{ref=e.target.value;render()};
 $('showGroup').onchange=e=>{viewGroup=e.target.value;render()};
 $('vexport').onclick=()=>csvFile([['gene','dataset','type','group','n','reference','method','P','BH','symbol'],...testRows.map(t=>[cur.gene,t.r.label,t.r.type,groups[t.i],t.r.gs[t.i].n,ref,t.p==null?'':t.status,t.p,t.q,t.symbol])],cur.gene+'_violin.csv')
}
