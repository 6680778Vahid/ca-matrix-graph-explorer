/* Deterministic circular seriation of the graph's neighbourhood profiles.
   This changes positions only; ranks, edges, and the CA matrix remain untouched. */
(function(root){
'use strict';
function popcount(x){x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
function circularOrder(neighbors,degree){
 const n=neighbors.length;if(n<2)return Array.from({length:n},(_,i)=>i);
 const words=Math.ceil(n/32),profiles=neighbors.map(s=>{const bits=new Uint32Array(words);for(const v of s)bits[v>>>5]|=1<<(v&31);return bits;});
 // Jaccard distance between open neighbourhoods (weak neighbourhoods for digraphs).
 const sizes=neighbors.map(s=>s.size),dist=new Float32Array(n*n);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  let shared=0;for(let w=0;w<words;w++)shared+=popcount(profiles[a][w]&profiles[b][w]);
  const union=sizes[a]+sizes[b]-shared;dist[a*n+b]=dist[b*n+a]=union?1-shared/union:0;
 }
 const d=(a,b)=>dist[a*n+b];
 let start=0;for(let i=1;i<n;i++)if(degree[i]<degree[start])start=i;
 const order=[start],used=new Uint8Array(n);used[start]=1;
 for(let k=1;k<n;k++){
  const at=order[k-1];let best=-1,bestD=Infinity,bestDegree=Infinity;
  for(let v=0;v<n;v++)if(!used[v]){
   let score=d(at,v),dd=Math.abs(degree[at]-degree[v]);
   if(score<bestD||(score===bestD&&dd<bestDegree)){best=v;bestD=score;bestDegree=dd;}
  }
  order.push(best);used[best]=1;
 }
 // Improve the seam and nearby groups by bounded circular 2-opt. No random layout state.
 for(let pass=0;pass<10&&n>3;pass++){
  let bestGain=1e-7,lo=-1,hi=-1;
  for(let i=0;i<n-2;i++)for(let j=i+2;j<n;j++){
   if(i===0&&j===n-1)continue;
   const a=order[i],b=order[i+1],c=order[j],e=order[(j+1)%n],gain=d(a,b)+d(c,e)-d(a,c)-d(b,e);
   if(gain>bestGain){bestGain=gain;lo=i+1;hi=j;}
  }
  if(lo<0)break;while(lo<hi){[order[lo],order[hi]]=[order[hi],order[lo]];lo++;hi--;}
 }
 return order;
}
function circularPositions(order,radius=207){const n=order.length,positions=new Array(n);order.forEach((v,k)=>{const t=2*Math.PI*k/n-Math.PI/2;positions[v]=n===1?{x:0,y:0}:{x:radius*Math.cos(t),y:radius*Math.sin(t)};});return positions;}
// Sampled viridis colour ramp; interpolate numerically between anchors.
const palette=[[68,1,84],[72,40,120],[62,74,137],[49,104,142],[38,130,142],[31,158,137],[53,183,121],[110,206,88],[181,222,43],[253,231,37]];
function degreeColor(degree,min,max){const t=max===min?.5:Math.max(0,Math.min(1,(degree-min)/(max-min))),p=t*(palette.length-1),i=Math.min(palette.length-2,Math.floor(p)),f=p-i;return '#'+palette[i].map((x,j)=>Math.round(x+(palette[i+1][j]-x)*f).toString(16).padStart(2,'0')).join('');}
const api={circularOrder,circularPositions,degreeColor};if(typeof module!=='undefined')module.exports=api;else root.CASimilarity=api;
})(globalThis);
