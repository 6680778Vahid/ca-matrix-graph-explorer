const assert=require('node:assert/strict');
const {parseMatrix,parseRanks,construct,example}=require('./core.js');
const d=parseMatrix('0 1 2\n1 2 0\n2 0 1','auto');
assert.equal(d.n,3);assert.equal(d.base,0);
assert.deepEqual(parseMatrix('[[1,2],[2,1]]').m,[[1,2],[2,1]]);
assert.equal(parseMatrix('1,2\n2,1').base,1);
assert.throws(()=>parseMatrix('0 1\n1'));
assert.throws(()=>parseMatrix('0 3\n1 0'));
assert.deepEqual([...parseRanks('0, 1-2',3,0)],[0,1,2]);
assert.throws(()=>parseRanks('4',3,0));
let o={mode:'symbol',directed:true,loops:true,rankSet:new Set([0])};
let r=construct(d,o);assert.deepEqual(r.edges.map(({a,b})=>[a,b]),[[0,0],[1,2],[2,1]]);assert.equal(r.components,2);assert.equal(r.loopCount,1);
r=construct(d,{...o,directed:false,loops:false});assert.equal(r.edges.length,1);assert.equal(r.edges[0].count,2);assert.equal(r.components,2);
r=construct(d,{mode:'row',row:1,directed:true,loops:true});assert.deepEqual(r.edges.map(({a,b})=>[a,b]),[[0,1],[1,2],[2,0]]);assert.equal(r.components,1);
r=construct(d,{mode:'temporal',directed:true,loops:true,wrap:false});assert.equal(r.edges.length,3);assert.equal(r.edges.reduce((s,e)=>s+e.count,0),6);
r=construct(d,{mode:'temporal',directed:true,loops:true,wrap:true});assert.equal(r.edges.reduce((s,e)=>s+e.count,0),9);
r=construct(d,{mode:'adjacency',directed:true,loops:true});assert.equal(r.edges.length,6);
for (const k of ['c7','c11','c3x3','h27']) {
 const m=example(k);assert.ok(m.every(row=>row.length===m.length));assert.deepEqual(m[0],Array.from({length:m.length},(_,i)=>i));
 parseMatrix(JSON.stringify(m));
}
const m=example('c7');assert.deepEqual(m[1],[5,6,0,1,2,3,4]);
const e=parseMatrix('[[1,2],[2,1]]');r=construct(e,{mode:'row',row:1,directed:true,loops:true});assert.deepEqual(r.edges.map(({a,b})=>[a,b]),[[0,1],[1,0]]);
console.log('All core computation tests passed.');
const {analyze,automorphisms,verify}=require('./symmetry.js');
for(const [kind,n,edgeCount,classes,aut] of [
 ['c5x5',25,75,[{degree:6,count:25}],50],
 ['c7x7',49,203,[{degree:6,count:7},{degree:8,count:28},{degree:10,count:14}],14]
]){
 let m=example(kind).map(row=>row.map(x=>x+1));
 const d=parseMatrix(JSON.stringify(m)),o={mode:'cycle',directed:false,loops:false},r=construct(d,o),s=analyze(r,o);
 assert.equal(d.n,n);assert.equal(r.edges.length,edgeCount);assert.equal(r.loopCount,0);assert.equal(r.components,1);assert.equal(r.edges.reduce((a,e)=>a+e.count,0),n*n);
 assert.deepEqual(s.classes,classes);assert.equal(s.autCount,aut);assert.equal(s.complete,true);assert.equal(s.dihedral,aut/2);assert.ok(s.mirror);assert.equal(s.positions.length,n);
 // Reflection is an automorphism, independently verified from the displayed coordinates.
 const mirror=s.positions.map(p=>s.positions.findIndex(q=>Math.abs(p.x+q.x)<1e-6&&Math.abs(p.y-q.y)<1e-6));
 assert.ok(verify(mirror,r.neighbors));assert.ok(mirror.every(i=>i>=0));
 if(n===25){assert.deepEqual(s.jumps,[1,4,6]);assert.equal(s.kind,'circulant');}
 else{assert.deepEqual([...new Set(s.rings)].sort().map(k=>s.rings.filter(x=>x===k).length),[7,14,14,14]);assert.equal(s.kind,'symmetry rings');}
}
let bad=parseMatrix('0 1 2\n0 0 1\n2 1 0');r=construct(bad,{mode:'cycle'});assert.equal(r.nonPermutationRows,1);assert.equal(r.omittedLoops,1);assert.equal(r.edges.length,3);assert.equal(r.edges.reduce((a,e)=>a+e.count,0),8);
r=construct(parseMatrix('0 1 2\n0 1 2\n0 1 2'),{mode:'cycle',directed:true,loops:true});assert.equal(r.edges.length,3);assert.equal(r.edges.reduce((a,e)=>a+e.count,0),9);
console.log('Verified both requested graphs, exact automorphism groups, mirror axes and degree distributions.');
const groups=require('./groups.js');
const cases=[
 [{family:'abelian',factors:'5,5'},25,'c5x5'],
 [{family:'abelian',factors:'7,7'},49,'c7x7'],
 [{family:'ut',dimension:3,prime:3},27,'h27'],
 [{family:'abelian',factors:'2,3,5',ordering:'colex'},30],
 [{family:'ut',dimension:4,prime:2},64],
 [{family:'dihedral',m:5},10],
 [{family:'dicyclic',m:2},8],
 [{family:'symmetric',degree:4},24],
 [{family:'alternating',degree:4},12],
 [{family:'permutation',generators:'2 1 3\n2 3 1'},6],
 [{family:'table',table:'1 2 3\n2 3 1\n3 1 2'},3]
];
for(let [spec,n,oldExample] of cases){
 const g=groups.createGroup(spec,parseMatrix),mat=groups.evolve(g,0);
 assert.equal(g.n,n);assert.equal(mat.length,n);assert.deepEqual(mat[0],Array.from({length:n},(_,i)=>i));
 if(oldExample)assert.deepEqual(mat,example(oldExample));
 for(let a=0;a<n;a++){assert.equal(g.table[a][g.identity],a);assert.equal(g.table[g.identity][a],a);assert.equal(g.table[a][g.inv[a]],g.identity);assert.equal(g.table[g.inv[a]][a],g.identity);
  for(let b=0;b<n;b++)for(let c=0;c<n;c++)assert.equal(g.table[g.table[a][b]][c],g.table[a][g.table[b][c]]);
 }
 for(let t=0;t<n-1;t++)for(let j=0;j<n;j++)assert.equal(mat[t+1][j],g.table[g.table[mat[t][(j+n-1)%n]][mat[t][j]]][g.inv[mat[t][(j+1)%n]]]);
 const r=construct({n,m:mat,base:0},{mode:'cycle'});assert.equal(r.degree.length,n);assert.equal(r.edges.reduce((s,e)=>s+e.count,0)+r.omittedLoops,n*n);
 if(n===27){assert.equal(r.nonPermutationRows,24);assert.equal(r.omittedLoops,27);assert.equal(r.edges.length,168);assert.equal(r.components,1);}
 if(n===25||n===49){assert.equal(r.edges.length,n===25?75:203);assert.equal(r.nonPermutationRows,0);}
}
let colex=groups.createGroup({family:'abelian',factors:'2,3',ordering:'colex'},parseMatrix);assert.deepEqual(colex.labels,['(0, 0)','(1, 0)','(0, 1)','(1, 1)','(0, 2)','(1, 2)']);
assert.throws(()=>groups.createGroup({family:'ut',dimension:3,prime:4},parseMatrix),/prime/);
assert.throws(()=>groups.createGroup({family:'table',table:'1 1\n2 2'},parseMatrix),/row/i);
assert.throws(()=>groups.createGroup({family:'abelian',factors:'5,5,5,5,5'},parseMatrix),/order/i);
assert.throws(()=>groups.createGroup({family:'permutation',generators:'1 1 2'},parseMatrix),/Generator 1/);
let q8=groups.dicyclic(2);assert.equal(q8.table.filter((row,i)=>row[i]===q8.identity).length,2);
console.log('Group construction, group axioms, CA recurrence, non-permutation walks and original examples verified.');

// Circular similarity positions are a pure visualization of the same graph.
const similarity=require('./similarity.js');
for (const [spec,n,expectedEdges] of [
 [{family:'dihedral',m:20,ordering:'lex'},40,76],
 [{family:'dihedral',m:20,ordering:'colex'},40,353],
 [{family:'ut',dimension:3,prime:3},27,168],
 ...cases.map(([spec,n])=>[spec,n,null])
]) {
 const group=groups.createGroup(spec,parseMatrix),matrix=groups.evolve(group,1),r=construct({n,m:matrix,base:1},{mode:'cycle'}),before=JSON.stringify(r.edges),order=similarity.circularOrder(r.neighbors,r.degree),positions=similarity.circularPositions(order);
 if(expectedEdges!==null)assert.equal(r.edges.length,expectedEdges);
 assert.deepEqual([...order].sort((a,b)=>a-b),Array.from({length:n},(_,i)=>i));
 assert.deepEqual(order,similarity.circularOrder(r.neighbors,r.degree));
 assert.ok(positions.every(p=>Math.abs(Math.hypot(p.x,p.y)-207)<1e-7));
 assert.equal(JSON.stringify(r.edges),before);
 assert.equal(r.degree.reduce((a,b)=>a+b,0),2*r.edges.length);
}
const empty=Array.from({length:1000},()=>new Set());assert.equal(similarity.circularOrder(empty,Array(1000).fill(0)).length,1000);
assert.deepEqual(similarity.circularPositions([0]),[{x:0,y:0}]);
assert.equal(similarity.degreeColor(1,1,5),'#440154');assert.equal(similarity.degreeColor(5,1,5),'#fde725');assert.match(similarity.degreeColor(4,4,4),/^#[0-9a-f]{6}$/);
const twins=[new Set([2,3]),new Set([2,3]),new Set([0,1]),new Set([0,1])];
assert.deepEqual(similarity.circularOrder(twins,[2,2,2,2]),[0,1,2,3]);
console.log('Similarity circle verified across group families, deterministic ordering, colour scale, and unchanged edge counts.');

// Verify both update words for every supported group family and both rank bases.
for(const [spec,n] of [...cases,[{family:'dihedral',m:20,ordering:'colex'},40]]){
 const g=groups.createGroup(spec,parseMatrix);
 for(const base of [0,1]){
  const m=groups.evolve(g,base,'abc');
  assert.equal(m.length,n);assert.deepEqual(m[0],Array.from({length:n},(_,i)=>i+base));
  for(let t=0;t<n-1;t++)for(let j=0;j<n;j++){
   const a=m[t][(j+n-1)%n]-base,b=m[t][j]-base,c=m[t][(j+1)%n]-base;
   assert.equal(m[t+1][j],g.table[g.table[a][b]][c]+base);
  }
  const r=construct({m,n,base},{mode:'cycle'});
  assert.equal(r.degree.length,n);assert.equal(r.edges.reduce((s,e)=>s+e.count,0)+r.omittedLoops,n*n);
  assert.deepEqual(groups.evolve(g,base,'abc_inv'),groups.evolve(g,base));
 }
}
const c5=groups.abelian([5]);
assert.deepEqual(groups.evolve(c5,0,'abc')[1],[0,3,1,4,2]);
assert.notDeepEqual(groups.evolve(c5,0,'abc'),groups.evolve(c5,0,'abc_inv'));
assert.throws(()=>groups.evolve(c5,0,'unknown'),/Unknown CA update rule/);
console.log('Both selectable update rules verified across finite-group families, rank bases and graph construction.');
