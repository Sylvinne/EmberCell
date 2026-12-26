'use strict';
const $=id=>document.getElementById(id), groups=['Y-NCD','Y-HFD','O-NCD'], colors=['#48233d','#e45a4e','#ac7629'];
const names={'08':'肝脏 · sn','09':'肝脏 · sc','10':'肾脏 · sn','11':'肾脏 · sc','13':'脑 · sn','16':'棕色脂肪 · sc'};
const tabs=['表达丰度','器官间分布','小提琴图','UMAP 网格','组间差异'];
let meta,cur,tab=0,request=0,mapId='08';
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const fmt=x=>Number.isFinite(x)?String(+x.toPrecision(3)):'—';
const stars=q=>q==null?'NT':q<.0001?'****':q<.001?'***':q<.01?'**':q<.05?'*':'ns';
async function load(url){
 const res=await fetch(url);if(!res.ok)throw Error('HTTP '+res.status);return res
}
function unpack(m,k,buf){
 const n=Math.min(m.step,m.genes.length-Math.floor(k/m.step)*m.step),j=k%m.step;
 let offset=0;const sets=m.sets.map(s=>{
 const width=s.n.length*35;
 const raw=new Float32Array(buf,offset+j*width*4,width);
 offset+=width*n*4;return {...s,raw}
 });
 for(const s of sets){s.map=new Uint8Array(buf,offset+j*s.grid.length,s.grid.length);offset+=s.grid.length*n}
 if(offset!==buf.byteLength)throw Error('数据块长度不匹配');
 return {gene:m.genes[k],sets}
}
async function search(e){
 e?.preventDefault();let i=++request;
 let g=$('gene').value.trim(),k=meta.genes.indexOf(g);
 if(k<0)k=meta.genes.findIndex(x=>x.toLowerCase()===g.toLowerCase());
 if(k<0){$('hint').textContent='未找到该基因，请选择候选符号。';return}
 $('hint').textContent='载入分组数据…';
 try{
 const r=await load('data/'+Math.floor(k/meta.step)+'.bin');
 const buf=await new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
 if(i!==request)return;
 cur=unpack(meta,k,buf);$('gene').value=cur.gene;$('hint').textContent='';render()
 }catch(err){if(i===request)$('hint').textContent='载入失败，请使用新版浏览器重试。'+err.message}
}
function selectRows(){
 return cur.sets.filter(s=>$('c'+s.id).checked).map(s=>{
 const t=+$('t'+s.id).value;
 const gs=groups.map((g,j)=>{
 const h=t*3+j,a=s.raw.subarray(35*h,35*h+35),n=s.n[h];
 return {g,n,mean:a[0]<0?null:a[0],pos:a[0]<0?null:a[1]*100/n,hist:a.slice(2,34),p:a[34]}
 });
 return {s,t,gs,label:names[s.id],type:s.types[t]}
 })
}
function comparisons(rows){
 const all=rows.flatMap(r=>[[1,0],[2,0],[1,2]].map(([a,b],j)=>{
 let x=r.gs[a],y=r.gs[b],ok=x.mean!=null&&y.mean!=null;
 return {r,contrast:x.g+' / '+y.g,fc:ok?Math.log2((x.mean+.01)/(y.mean+.01)):null,
 delta:ok?x.pos-y.pos:null,p:ok&&r.gs[j].p>=0?r.gs[j].p:null}
 }));
 const valid=all.filter(d=>d.p!=null).sort((a,b)=>a.p-b.p);let prev=1;
 for(let i=valid.length-1;i>=0;i--)prev=valid[i].q=Math.min(prev,valid[i].p*valid.length/(i+1));
 return all
}
const table=(cols,body)=>'<div class="scroll"><table><thead><tr>'+cols.map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+body+'</tbody></table></div>';
const rowTitle=r=>'<th>'+r.label+'<small>'+esc(r.type)+'</small></th>';
function grid(rows,fn){
 return ['sn','sc'].map(a=>{
 let list=rows.filter(r=>r.label.endsWith(a));if(!list.length)return '';
 return '<h2>'+(a==='sc'?'单细胞':'单核')+' RNA-seq</h2>'+table(['组织 / 细胞类型',...groups],list.map(r=>'<tr>'+rowTitle(r)+r.gs.map((g,j)=>g.mean==null?'<td>—</td>':fn(g,j,r)).join('')+'</tr>').join(''))
 }).join('')
}
function dist(g,violin){
 const hist=[g.n-Array.from(g.hist).reduce((a,b)=>a+b,0),...g.hist];
 const max=Math.max(...hist);let left=g.n,points=[],lo=[];
 for(let i=0;i<hist.length;i++){
  left-=hist[i];let x=10+5.5*i,y=hist[i]*25/max;
  points.push(x+','+(violin?30-y:56-50*left/g.n));lo.unshift(x+','+(30+y))
 }
 const shape=violin?'<polygon points="'+points.concat(lo).join(' ')+'" fill="#b44542"/>':'<polyline fill="none" stroke="#6b2a47" stroke-width="2" points="'+points.join(' ')+'"/>';
 return '<td><svg viewBox="0 0 196 74" width="205"><path d="M10 6V56H186 M54 6V56 M98 6V56 M142 6V56" stroke="#e2d6cf" fill="none"/>'+shape+
 [0,2,4,6,8].map(v=>'<text x="'+(10+22*v)+'" y="70" text-anchor="middle" font-size="10">'+v+'</text>').join('')+'</svg><small>检出 '+fmt(g.pos)+'% · n='+g.n+'</small></td>'
}
function maps(rows){
 if(!rows.some(r=>r.s.id===mapId))mapId=rows[0].s.id;
 const {s,t}=rows.find(r=>r.s.id===mapId);
 $('chart').innerHTML='<select aria-label="UMAP 组织" id="mapChoice">'+rows.map(r=>'<option value="'+r.s.id+'" '+(r.s.id===mapId?'selected':'')+'>'+r.label+'</option>').join('')+'</select>'+
 ['主要细胞类型','全组织基因表达'].map((title,i)=>'<h2>'+title+'</h2><div class="plots">'+groups.map((g,j)=>'<div>'+g+'<canvas width="432" height="432" id="m'+i+j+'"></canvas></div>').join('')+'</div>'+(i?'<p>浅橙 → 深梅色　网格平均 ln(1 + CP10K) 从 0 到 '+fmt(Math.max(...s.map)*6/255)+'</p>':s.types.slice(1).map((x,k)=>'<span class="key"><i style="background:'+hue(k+1)+'"></i>'+esc(x)+'</span>').join(''))).join('');
 $('mapChoice').onchange=e=>{mapId=e.target.value;render()};
 function hue(i){return 'hsl('+((i*137)%360)+' 55% 46%)'}
 const peak=Math.max(1,...s.map);
 s.grid.forEach(([k,n,type],i)=>{
 const j=Math.floor(k/2304),x=k%48,y=47-Math.floor(k%2304/48);
 for(let a=0;a<2;a++){
  const c=$('m'+a+j).getContext('2d');c.fillStyle=a?heat(s.map[i]/peak):t&&type!==t?'#dbd3d3':hue(type);
  if(a&&s.raw[j*35]<0)continue;
  c.fillRect(x*9,y*9,8.7,8.7)
 }
 })
}
const heat=f=>'rgb('+[255-199*f,235-207*f,210-166*f].join(',')+')';
const explain=[
 '每个细胞或核的目标基因计数除以该细胞全部 RNA 计数，再乘 10,000。表内为含零均值，颜色按 ln(1 + 均值) 缩放。下方为检出率和样本中的细胞或核数。',
 '横轴为 ln(1 + CP10K) 阈值，纵向范围为 0–100%。最左端为检出率，曲线显示高于各阈值的比例。x = 2 对应 6.39 CP10K。使用 0.25 宽度分箱近似，最右箱包含尾部。逐行比较相同测序方式。',
 '横轴为 ln(1 + CP10K)，零值单独计数。宽度取每个表达区间的相对频数，各小提琴按自身峰值缩放，末箱合并 ≥7.75 的值。此为分箱近似，逐细胞核密度及配对分析见本地版。',
 '作者的二维 UMAP 按文件等比例映射到 48 × 48 网格。每格至少 10 个细胞或核。上图显示占比最高的注释，选定类型时淡化其他类别。下图始终显示全组织网格平均对数表达，截断于 6 后量化为 256 级，三组共用色标。空白格表示未展示，不能据此推断表达为零。',
 '效应量为 log₂[(前组均值 + 0.01)/(后组均值 + 0.01)]，检出率差以百分点表示。仅肝、肾单核数据按小鼠合计计数，比较 log₂(CPM + 1)。每只至少 20 个核，每组至少 2 只，双侧 Welch 检验。BH 校正本次可检验的组间比较。NT 未检验，ns 未显著，*、**、***、**** 分别对应 BH < 0.05、0.01、0.001、0.0001。'
];
function render(){
 if(!cur)return;
 const rows=selectRows();$('save').disabled=!rows.length;
 $('title').textContent=cur.gene+' · '+tabs[tab];
 $('method').innerHTML='<b>如何计算</b>'+explain[tab]+'<p>— 表示该数据集没有此基因或分组少于 10 个细胞。测序方式、细胞组成及捕获效率均影响表达量。</p>';
 document.querySelectorAll('nav button').forEach((b,i)=>b.classList.toggle('active',tab===i));
 if(!rows.length){$('chart').textContent='请至少勾选一个数据集。';return}
 if(tab===3)return maps(rows);
 if(tab===4){$('chart').innerHTML=table(['组织','组间比较','log₂FC','检出率差','P','BH','标记'],comparisons(rows).map(d=>'<tr>'+rowTitle(d.r)+'<td>'+d.contrast+'</td>'+[d.fc,d.delta,d.p,d.q].map(x=>'<td>'+fmt(x)+'</td>').join('')+'<td>'+stars(d.q)+'</td></tr>').join(''));return}
 const peak=Math.max(.001,...rows.flatMap(r=>r.gs.map(g=>Math.log1p(g.mean||0))));
 $('chart').innerHTML=grid(rows,(g,j)=>{
 if(tab)return dist(g,tab===2);
 const f=Math.log1p(g.mean)/peak;
 return '<td style="background:'+heat(f)+';color:'+(f>.52?'white':'#351d2b')+'"><b>'+fmt(g.mean)+'</b> CP10K<div class="bar"><i style="width:'+g.pos+'%"></i></div><small>检出 '+fmt(g.pos)+'% · n='+g.n+'</small></td>'
 })
}
function save(){
 const rows=selectRows(),csv=[['gene','dataset','type','group','n','meanCP10K','detected_pct','contrast','log2FC','delta_pp','P','BH','symbol']];
 for(const r of rows)for(const g of r.gs)csv.push([cur.gene,r.s.id,r.type,g.g,g.n,g.mean,g.pos,'','','','','','']);
 for(const d of comparisons(rows))csv.push([cur.gene,d.r.s.id,d.r.type,'','','','',d.contrast,d.fc,d.delta,d.p,d.q,stars(d.q)]);
 const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(['\uFEFF'+csv.map(row=>row.map(v=>'"'+String(v??'').replaceAll('"','""')+'"').join(',')).join('\r\n')],{type:'text/csv'}));a.download=cur.gene+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000)
}
async function init(){
 meta=await (await load('data/index.json')).json();
 $('controls').innerHTML=meta.sets.map(s=>'<div><label><input type="checkbox" id="c'+s.id+'" checked> '+s.id+' '+names[s.id]+'</label><select aria-label="'+names[s.id]+'" id="t'+s.id+'">'+s.types.map((x,j)=>'<option value="'+j+'">'+(j?esc(x):'全部细胞类型')+'</option>').join('')+'</select></div>').join('');
 $('nav').innerHTML=tabs.map(t=>'<button>'+t+'</button>').join('');
 Array.from($('nav').children).forEach((b,i)=>b.onclick=()=>{tab=i;render()});
 $('gene').oninput=()=>{const s=$('gene').value.toLowerCase();$('suggest').innerHTML=meta.genes.filter(x=>x.toLowerCase().startsWith(s)).slice(0,40).map(x=>'<option value="'+esc(x)+'"></option>').join('')};
 for(const g of ['Lars2','Apoe','Trem2','Arsa']){let b=document.createElement('button');b.type='button';b.textContent=g;b.onclick=()=>{$('gene').value=g;search()};$('examples').append(b)}
 $('controls').onchange=render;$('save').onclick=save;$('search').onsubmit=search;await search()
}
if(typeof document!=='undefined')init().catch(e=>$('hint').textContent='无法加载索引，请刷新。'+e.message);
if(typeof module!=='undefined')module.exports={unpack,comparisons};
