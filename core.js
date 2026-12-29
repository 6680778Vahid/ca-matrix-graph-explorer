/* Pure computation; used by UI and tests. */
(function(root){
'use strict';
const mod=(x,n)=>((x%n)+n)%n;
function parseMatrix(raw,baseChoice='auto'){
 let s=raw.trim().replace(/^\uFEFF/,''); if(!s)throw Error('Enter a matrix first.');
 let m;
 try{const value=JSON.parse(s);if(Array.isArray(value)&&value.every(Array.isArray))m=value;}catch{}
 if(!m){
  s=s.replace(/\\begin\{(?:bmatrix|pmatrix|matrix|array)\}(?:\{[^{}]*\})?/g,'').replace(/\\end\{(?:bmatrix|pmatrix|matrix|array)\}/g,'').replace(/\\\\/g,'\n');
  m=s.replace(/\]\s*,?\s*\[/g,'\n').replace(/[\[\]()]/g,'').split(/[\r\n;]+/).map(row=>row.trim()).filter(Boolean).map(row=>row.split(/[\s,&]+/).filter(Boolean).map(x=>/^-?\d+$/.test(x)?Number(x):NaN));
 }
 const n=m.length;
 if(n<1||n>1000)throw Error('Matrix order must be between 1 and 1,000.');
 let min=Infinity,max=-Infinity;
 for(let i=0;i<n;i++){if(m[i].length!==n)throw Error('Expected '+n+' entries in row '+(i+1)+', found '+m[i].length+'. A square matrix is required.');for(let j=0;j<n;j++){let v=m[i][j];if(!Number.isSafeInteger(v))throw Error('Entry at row '+(i+1)+', column '+(j+1)+' must be an integer.');min=Math.min(min,v);max=Math.max(max,v);}}
 let base=baseChoice==='auto'?(min===0?0:max===n?1:0):Number(baseChoice);
 if(min<base||max>base+n-1)throw Error('Rank entries must be between '+base+' and '+(base+n-1)+'. Check rank indexing.');
 return {m,n,base,ambiguous:baseChoice==='auto'&&min>0&&max<n};
}
function parseRanks(s,n,base){let out=new Set();for(const token of s.trim().split(/[\s,;]+/).filter(Boolean)){let r=token.match(/^(\d+)[–—-](\d+)$/);if(r){let a=+r[1],b=+r[2];if(a>b||a<base||b>=base+n)throw Error('Rank range '+token+' is outside the valid range.');for(let i=a;i<=b;i++)out.add(i);}else{if(!/^\d+$/.test(token)||+token<base||+token>=base+n)throw Error('Included rank '+token+' is not between '+base+' and '+(base+n-1)+'.');out.add(+token);}}if(!out.size)throw Error('Choose at least one included rank.');return out;}
function construct(data,options){
 let {m,n,base}=data,{mode,directed,loops,rankSet,row=0,wrap=false}=options;
 if(mode==='cycle'){directed=false;loops=false;}
 const map=new Map();let omittedLoops=0,nonPermutationRows=0;
 function add(a,b,val){if(a===b&&!loops){omittedLoops++;return;}if(!directed&&a>b)[a,b]=[b,a];const key=a*n+b;let e=map.get(key);if(e){e.count++;if(val!==null&&!e.values.includes(val)){e.values.push(val);}}else map.set(key,{a,b,count:1,values:val===null?[]:[val]});}
 if(mode==='cycle'){
  for(let t=0;t<n;t++)if(new Set(m[t]).size!==n)nonPermutationRows++;
  for(let t=0;t<n;t++)for(let j=0;j<n;j++)add(m[t][j]-base,m[t][(j+1)%n]-base,null);
 }
 else if(mode==='row'){if(!Number.isInteger(row)||row<0||row>=n)throw Error('Time row must be from 0 to '+(n-1)+'.');for(let j=0;j<n;j++)add(j,m[row][j]-base,null);}
 else if(mode==='temporal'){for(let t=0;t<n-(wrap?0:1);t++){const next=(t+1)%n;for(let j=0;j<n;j++)add(m[t][j]-base,m[next][j]-base,null);}}
 else for(let i=0;i<n;i++)for(let j=0;j<n;j++){const v=m[i][j];if(mode==='symbol'?rankSet.has(v):v!==0)add(i,j,v);}
 const edges=[...map.values()],parent=Array.from({length:n},(_,i)=>i);const find=x=>{while(parent[x]!==x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
 const indeg=Array(n).fill(0),outdeg=Array(n).fill(0),degree=Array(n).fill(0),neighbors=Array.from({length:n},()=>new Set());let loopCount=0;
 for(const {a,b} of edges){if(a===b)loopCount++;parent[find(a)]=find(b);outdeg[a]++;indeg[b]++;degree[a]++;degree[b]++;neighbors[a].add(b);neighbors[b].add(a);}
 return {edges,indeg,outdeg,degree,neighbors,components:new Set(parent.map((_,i)=>find(i))).size,loopCount,omittedLoops,nonPermutationRows};
}
function example(kind){
 let coords, mul, inv, label;
 if(kind==='c7'||kind==='c11'){let n=kind==='c7'?7:11;coords=Array.from({length:n},(_,i)=>[i]);mul=(a,b)=>[mod(a[0]+b[0],n)];inv=a=>[mod(-a[0],n)];}
 else if(['c3x3','c5x5','c7x7'].includes(kind)){let p=Number(kind[1]);coords=Array.from({length:p*p},(_,i)=>[Math.floor(i/p),i%p]);mul=(a,b)=>[mod(a[0]+b[0],p),mod(a[1]+b[1],p)];inv=a=>[mod(-a[0],p),mod(-a[1],p)];}
 else if(kind==='h27'){coords=Array.from({length:27},(_,i)=>[Math.floor(i/9),Math.floor(i/3)%3,i%3]);mul=(a,b)=>[mod(a[0]+b[0],3),mod(a[1]+b[1],3),mod(a[2]+b[2]+a[0]*b[1],3)];inv=a=>[mod(-a[0],3),mod(-a[1],3),mod(a[0]*a[1]-a[2],3)];}
 else throw Error('Unknown example');
 const ranks=new Map(coords.map((v,i)=>[v.join(','),i])),n=coords.length;
 let row=coords, m=[];for(let t=0;t<n;t++){m.push(row.map(v=>ranks.get(v.join(','))));row=row.map((v,j)=>mul(mul(row[mod(j-1,n)],v),inv(row[(j+1)%n])));}
 return m;
}
const core={parseMatrix,parseRanks,construct,example};if(typeof module!=='undefined')module.exports=core;else root.CACore=core;
})(globalThis);
