/* Bounded, exact automorphism enumeration by simultaneous individualization/refinement.
   Each returned permutation is checked against the actual adjacency matrix. */
(function(root){
'use strict';
const TAU=2*Math.PI;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const order=p=>{let seen=new Set(),o=1;for(let i=0;i<p.length;i++){if(seen.has(i))continue;let j=i,len=0;do{seen.add(j);j=p[j];len++}while(j!==i);o=o/gcd(o,len)*len;if(!Number.isSafeInteger(o)||o>1e8)return Infinity}return o};
function cycles(p){let seen=new Set(),out=[];for(let i=0;i<p.length;i++){if(seen.has(i))continue;let row=[],j=i;do{seen.add(j);row.push(j);j=p[j]}while(j!==i);out.push(row)}return out}
function inverse(p){const q=[];p.forEach((x,i)=>q[x]=i);return q}
function verify(p,adj){let n=p.length;if(new Set(p).size!==n)return false;for(let i=0;i<n;i++){if(adj[i].size!==adj[p[i]].size)return false;for(let j of adj[i])if(!adj[p[i]].has(p[j]))return false}return true}
function automorphisms(neighbors,{ms=1300,maxNodes=6500,maxAutos=2500}={}){
 let n=neighbors.length,adj=neighbors.map(s=>new Set(s)),start=Date.now(),visited=0,complete=true,autos=[];
 if(n>80)return {autos:[],complete:false,reason:'Exact symmetry analysis is limited to 80 vertices.'};
 function refine(a,b){
  while(true){
   let map=new Map(),next=0;
   function coloring(c){return c.map((x,i)=>{let key=x+'|'+[...adj[i]].map(j=>c[j]).sort((u,v)=>u-v).join(',');if(!map.has(key))map.set(key,next++);return map.get(key)})}
   const aa=coloring(a),bb=coloring(b),ca=Array(next).fill(0),cb=Array(next).fill(0);
   aa.forEach(x=>ca[x]++);bb.forEach(x=>cb[x]++);
   if(ca.some((x,i)=>x!==cb[i]))return null;
   if(new Set(a).size===new Set(aa).size)return [aa,bb];
   a=aa;b=bb;
  }
 }
 function dfs(a,b){
  if(!complete)return;if(++visited>maxNodes||Date.now()-start>ms||autos.length>=maxAutos){complete=false;return;}
  let r=refine(a,b);if(!r)return;[a,b]=r;
  const classes=new Map(),targets=new Map();for(let i=0;i<n;i++){if(!classes.has(a[i]))classes.set(a[i],[]);classes.get(a[i]).push(i);if(!targets.has(b[i]))targets.set(b[i],[]);targets.get(b[i]).push(i)}
  let best=null;for(const row of classes.values())if(row.length>1&&(!best||row.length<best.length))best=row;
  if(!best){const p=a.map(x=>targets.get(x)[0]);if(verify(p,adj))autos.push(p);return}
  const i=best[0],color=Math.max(...a,...b)+1;
  for(const j of targets.get(a[i])){const aa=a.slice(),bb=b.slice();aa[i]=color;bb[j]=color;dfs(aa,bb);if(!complete)break;}
 }
 dfs(adj.map(s=>s.size),adj.map(s=>s.size));
 return {autos,complete,reason:complete?'':'Search budget reached; only verified automorphisms are reported.',visited,elapsed:Date.now()-start};
}
function jumpsFor(p,adj){const ring=cycles(p)[0],index=new Map(ring.map((v,i)=>[v,i])),n=p.length;return [...new Set([...adj[ring[0]]].map(v=>{let d=index.get(v);return Math.min(d,n-d)}))].sort((a,b)=>a-b)}
function reflection(rot,autos){let ri=inverse(rot);return autos.find(q=>order(q)===2&&q.every((v,i)=>q[rot[i]]===ri[v])&&q.some((v,i)=>v===i))}
function compareArrays(a,b){for(let i=0;i<Math.min(a.length,b.length);i++)if(a[i]!==b[i])return a[i]-b[i];return a.length-b.length}
function analyze(result,opts){
 const n=result.neighbors.length,degree=result.degree,counts=new Map();for(let d of degree)counts.set(d,(counts.get(d)||0)+1);
 let classes=[...counts].sort((a,b)=>a[0]-b[0]).map(([degree,count])=>({degree,count}));
 let out={classes,positions:null,rings:null,jumps:null,index:null,mirror:false,autCount:null,complete:false,description:'',kind:'degree rings'};
 if(opts.directed||result.loopCount){out.description='Symmetry analysis requires a simple undirected graph.';return out}
 let {autos,complete,reason}=automorphisms(result.neighbors);out.complete=complete;out.autCount=autos.length;out.reason=reason;
 if(!autos.length){out.description=reason||'Symmetry not determined.';return out}
 let candidates=autos.filter(p=>order(p)===n&&cycles(p).length===1);
 let rot,ref,ord;
 if(candidates.length&&n>2){
  candidates=candidates.map(p=>({p,jumps:jumpsFor(p,result.neighbors)})).sort((a,b)=>compareArrays(a.jumps,b.jumps)||a.p[0]-b.p[0]);
  ({p:rot,jumps:out.jumps}=candidates[0]);ord=n;ref=reflection(rot,autos);
  const ring=cycles(rot)[0],index=new Array(n);out.positions=new Array(n);out.rings=Array(n).fill(0);
  ring.forEach((v,k)=>{let t=TAU*k/n;index[v]=k;out.positions[v]={x:210*Math.sin(t),y:-210*Math.cos(t)}});out.index=index;out.kind='circulant';
  // In the displayed coordinates, a vertical mirror requires the reflection fixing ring[0].
  const ri=inverse(rot);ref=autos.find(q=>q[ring[0]]===ring[0]&&order(q)===2&&q.every((v,i)=>q[rot[i]]===ri[v]));
  out.mirror=!!ref;
 }else{
  // Pick a verified rotation of maximum finite order whose nontrivial cycles share that order,
  // and a reflection that conjugates it to its inverse.
  const rots=autos.map(p=>({p,o:order(p),cs:cycles(p)})).filter(x=>x.o>=3&&x.o<=n&&x.cs.every(c=>c.length===1||c.length===x.o)).sort((a,b)=>b.o-a.o);
  for(const c of rots){let q=reflection(c.p,autos);if(q){rot=c.p;ord=c.o;ref=q;break}}
  if(rot&&ref){
   const cs=cycles(rot),which=new Array(n);cs.forEach((c,k)=>c.forEach(v=>which[v]=k));
   const seen=new Set(),groups=[];for(let i=0;i<cs.length;i++){if(seen.has(i))continue;let j=which[ref[cs[i][0]]];seen.add(i);seen.add(j);let ids=i===j?[i]:[i,j],vs=ids.flatMap(k=>cs[k]),internal=vs.reduce((s,v)=>s+[...result.neighbors[v]].filter(w=>vs.includes(w)).length,0)/2;groups.push({ids,vs,internal,deg:degree[vs[0]]});}
   // Fewer within-orbit edges outside; dense orbit graphs nearer the center.
   groups.sort((a,b)=>a.internal/a.vs.length-b.internal/b.vs.length||a.deg-b.deg||a.vs[0]-b.vs[0]);
   out.positions=new Array(n);out.rings=new Array(n);
   let regular=groups.filter(g=>g.vs.length>1),step=regular.length>1?135/(regular.length-1):0;
   let ringIndex=0;for(const g of groups){let radius=g.vs.length===1?0:210-step*ringIndex;const c=cs[g.ids[0]],p=c.length;
    if(g.ids.length===1){
      const fixed=c.find(v=>ref[v]===v);let start=fixed===undefined?c[0]:fixed;let shift=fixed===undefined?Math.PI/p:0;
      if(fixed===undefined&&p>1){let k=c.indexOf(ref[start]);shift=-Math.PI*k/p;}
      for(let k=0,v=start;k<p;k++,v=rot[v]){let t=TAU*k/p+shift;out.positions[v]={x:radius*Math.sin(t),y:-radius*Math.cos(t)};out.rings[v]=ringIndex}
    }else{
      let start=c[0],shift=Math.PI/(2*p);
      // Choose the alternating offset orientation that reduces distance to already placed neighbors.
      let best=null;for(let k0=0;k0<p;k0++)for(let sign of [-1,1]){let coords=[],cost=0;for(let k=0,v=c[k0];k<p;k++,v=rot[v]){let t=TAU*k/p+sign*shift;coords.push([v,t],[ref[v],-t])}
       for(const [v,t] of coords){let x=radius*Math.sin(t),y=-radius*Math.cos(t);for(const w of result.neighbors[v])if(out.positions[w])cost+=(x-out.positions[w].x)**2+(y-out.positions[w].y)**2}
       if(!best||cost<best.cost)best={coords,cost};}
      for(const [v,t] of best.coords){out.positions[v]={x:radius*Math.sin(t),y:-radius*Math.cos(t)};out.rings[v]=ringIndex}
    }
    if(g.vs.length>1)ringIndex++;
   }
   // Collapse risk for multiple singleton orbits: use generic degree layout instead.
   if(groups.filter(g=>g.vs.length===1).length>1){out.positions=null;out.rings=null}else{out.kind='symmetry rings';out.mirror=true;}
  }
 }
 if(rot&&ord>2&&ref&&complete&&autos.length===2*ord){out.description='Aut = dihedral group of order '+autos.length;out.dihedral=ord}
 else if(complete)out.description='|Aut| = '+autos.length;
 else out.description='At least '+autos.length+' automorphisms verified (search bounded)';
 return out;
}
const api={automorphisms,analyze,order,cycles,verify};if(typeof module!=='undefined')module.exports=api;else root.CASymmetry=api;
})(globalThis);
