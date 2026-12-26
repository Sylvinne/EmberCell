'use strict';
const hue=i=>'hsl('+((i*137+220)%360)+' 56% '+(41+8*(i%3))+'%)';
function atlasView(rows){
 const unique=[...new Set(rows.map(r=>r.s))];
 if(!unique.some(s=>s.id===mapId))mapId=unique[0].id;
 const s=unique.find(s=>s.id===mapId),chosen=new Set(rows.filter(r=>r.s===s).map(r=>r.t));
 const selected=i=>chosen.has(0)||chosen.has(i);
 const exact=!!s.points;
 const chart=$('chart');
 function panels(prefix){return '<div class="plots">'+groups.map((g,i)=>'<div>'+g+'<canvas width="620" height="620" id="'+prefix+i+'"></canvas></div>').join('')+'</div>'}
 chart.innerHTML='<select aria-label="UMAP 组织" id="mapChoice">'+unique.map(o=>'<option value="'+o.id+'" '+(o===s?'selected':'')+'>'+names[o.id]+'</option>').join('')+'</select> <b>'+(exact?'本地逐细胞':'公开分群摘要')+'</b><h2>01　细胞类型总览</h2><div class="overview"><canvas id="total" width="940" height="940"></canvas><div class="keys">'+s.types.slice(1).map((t,j)=>'<button class="key" data-type="'+(j+1)+'" aria-pressed="'+selected(j+1)+'"><i style="background:'+hue(j+1)+'"></i>'+esc(t)+'</button>').join('')+'<button id="resetMap" class="key">全部类型</button></div></div><h2>02　三组细胞分布</h2>'+panels('cluster')+'<h2>03　'+esc(cur.gene)+(exact?' · 所选细胞表达':' · 全组织网格表达')+'</h2>'+panels('expr')+'<p id="scale"></p>';
 $('mapChoice').onchange=e=>{mapId=e.target.value;render()};
 chart.querySelectorAll('[data-type]').forEach(b=>b.onclick=()=>toggleType(s.id,+b.dataset.type));
 $('resetMap').onclick=()=>toggleType(s.id,0);
 let peak=0,ox=0,oy=0,scale=1;
 if(exact){
  let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity;
  for(const p of s.points){
   if(selected(p.t))peak=Math.max(peak,p.value);
   x0=Math.min(p.x,x0);x1=Math.max(p.x,x1);y0=Math.min(p.y,y0);y1=Math.max(p.y,y1)
  }
  scale=.90/Math.max(x1-x0,y1-y0);ox=(x0+x1)/2;oy=(y0+y1)/2
 }else peak=Math.max(...s.map)*6/255;
 $('scale').innerHTML='<i class="gradient"></i>　ln(1 + CP10K)　0 → '+fmt(peak)+(exact?'　浅灰为未选，灰蓝为零表达。':'　空白处未展示。分群由局部优势类型估算，稀有群可能无法显示。');
 const offset=meta.sets.findIndex(v=>v.id===s.id)*4*148*148;
 const marked={};
 function draw(id,g,expr){
  const c=$(id).getContext('2d'),w=c.canvas.width;
  function mark(x,y,t){if(g===3&&selected(t))(marked[t]??=[]).push([x,y])}
  if(exact){
   const ordered=s.points.filter(p=>g===3||p.g===g).sort((a,b)=>Number(selected(a.t))-Number(selected(b.t))||(expr?a.value-b.value:0));
   for(const p of ordered){
    const x=((p.x-ox)*scale+.5)*w,y=(.5-(p.y-oy)*scale)*w;
    c.fillStyle=!selected(p.t)?'#ebe5e4':!expr?hue(p.t):p.value?heat(.26+.74*p.value/(peak||1)):'#c1c9d3';
    const r=ordered.length>25000?2.5:3.6;c.fillRect(x-r/2,y-r/2,r,r);mark(x,y,p.t)
   }
  }else if(expr){
   if(s.raw[g*35]<0){c.fillStyle='#83505a';c.font='26px sans-serif';c.fillText('未收录该基因',200,310);return}
   s.grid.forEach(([k],i)=>{if(Math.floor(k/2304)!==g)return;
    const a=w/48;c.fillStyle=heat(s.map[i]*6/255/(peak||1));c.fillRect(k%48*a,(47-Math.floor(k%2304/48))*a,a,a)
   })
  }else{
   const a=w/148;
   for(let j=0;j<148*148;j++){
    const t=atlas[offset+g*148*148+j];if(!t)continue;
    const x=j%148*a,y=(147-Math.floor(j/148))*a;
    c.fillStyle=selected(t)?hue(t):'#eee9e7';c.fillRect(x,y,a+.4,a+.4);mark(x,y,t)
   }
  }
 }
 draw('total',3,false);
 for(let j=0;j<3;j++){draw('cluster'+j,j,false);draw('expr'+j,j,true)}
 const c=$('total').getContext('2d'),labels=[];
 c.font='bold 21px sans-serif';c.textAlign='center';c.textBaseline='middle';
 for(const [t,pts] of Object.entries(marked)){
  const center=j=>pts.map(p=>p[j]).sort((a,b)=>a-b)[Math.floor(pts.length/2)];
  const mx=center(0),my=center(1),dist=p=>(p[0]-mx)**2+(p[1]-my)**2;
  const [x,y]=pts.reduce((a,b)=>dist(a)<dist(b)?a:b);
  const text=s.types[t],half=c.measureText(text).width/2+8;
  let a,b;
  for(let j=0;j<300;j++){
   a=Math.min(938-half,Math.max(half+2,x+Math.cos(2.4*j)*12*Math.sqrt(j)));
   b=Math.min(920,Math.max(20,y+Math.sin(2.4*j)*12*Math.sqrt(j)));
   if(!labels.some(l=>Math.abs(a-l.a)<l.half+half+3&&Math.abs(b-l.b)<35))break
  }
  labels.push({a,b,half,text});c.strokeStyle='#392033';c.lineWidth=1.5;c.beginPath();c.moveTo(x,y);c.lineTo(a,b);c.stroke()
 }
 for(const {a,b,half,text} of labels){c.fillStyle='#fffaf4ed';c.fillRect(a-half,b-15,2*half,30);c.fillStyle='#361c30';c.fillText(text,a,b)}
}
