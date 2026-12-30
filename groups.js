/* Finite group construction and synchronous CA evolution using a b c^{-1} or a b c.
   All internal indices are zero-based; display ranks are applied only after evolution. */
(function(root){
'use strict';
const MAX_N=1000, MAX_TABLE=128, MAX_DEGREE=50;
const mod=(x,n)=>((x%n)+n)%n;
const key=v=>v.join(',');
function integer(v,label,min,max){let x=String(v).trim();if(!/^\d+$/.test(x)||!Number.isSafeInteger(+x)||+x<min||+x>max)throw Error(label+' must be an integer from '+min+' to '+max+'.');return +x}
function checkOrder(n){if(!Number.isSafeInteger(n)||n<1||n>MAX_N)throw Error('The order of the group must be between 1 and '+MAX_N+'.');return n;}
function isPrime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
function tuples(sizes,ordering='lex'){
 const n=checkOrder(sizes.reduce((a,b)=>a*b,1)),k=sizes.length,arr=new Array(n);
 for(let i=0;i<n;i++){let x=i,v=Array(k);for(let j=k-1;j>=0;j--){let h=ordering==='colex'?k-1-j:j;v[h]=x%sizes[h];x=Math.floor(x/sizes[h]);}arr[i]=v;}
 return arr;
}
function tupleGroup(sizes,ordering,mul,label,formatter=v=>'('+v.join(', ')+')'){
 const elements=tuples(sizes,ordering),lookup=new Map(elements.map((v,i)=>[key(v),i]));
 const rank=v=>lookup.get(key(v));
 return makeGroup(elements,(a,b)=>rank(mul(elements[a],elements[b])),0,label,formatter,ordering);
}
function makeGroup(elements,multiply,identity,label,formatter,ordering='lex'){
 let n=checkOrder(elements.length),table=Array.from({length:n},()=>new Uint16Array(n)),inv=new Uint16Array(n);
 for(let a=0;a<n;a++){
  let inverse=-1;
  for(let b=0;b<n;b++){let c=multiply(a,b);if(!Number.isInteger(c)||c<0||c>=n)throw Error('The group operation is not closed.');table[a][b]=c;if(c===identity)inverse=b;}
  if(inverse===-1)throw Error('A group element has no inverse.');
  inv[a]=inverse;
 }
 return {n,table,inv,identity,label,ordering,labels:elements.map(formatter)};
}
function factorsFrom(s){let parts=String(s).trim().split(/[\s,x×*]+/i).filter(Boolean);if(!parts.length||parts.length>16)throw Error('Enter 1 to 16 cyclic factor orders, e.g. 5, 5.');return parts.map(v=>integer(v,'Factor order',1,MAX_N))}
function abelian(factors,ordering='lex'){
 return tupleGroup(factors,ordering,(a,b)=>a.map((x,i)=>mod(x+b[i],factors[i])),factors.map(x=>'C'+x).join(' × '));
}
// Upper-unitriangular entries are numbered by increasing superdiagonal distance,
// then increasing row index. For d=3 this is (x,y,z), matching UT(3,p) presets.
function ut(d,p,ordering='lex'){
 if(!isPrime(p))throw Error('The field characteristic p must be prime.');
 let indices=[],index=new Map();for(let gap=1;gap<d;gap++)for(let i=0;i<d-gap;i++){let j=i+gap;index.set(i*d+j,indices.length);indices.push([i,j]);}
 checkOrder(p**indices.length);
 const cross=indices.map(([i,j])=>{let r=[];for(let k=i+1;k<j;k++)r.push([index.get(i*d+k),index.get(k*d+j)]);return r});
 return tupleGroup(Array(indices.length).fill(p),ordering,(a,b)=>a.map((x,h)=>{let v=x+b[h];for(let [l,r] of cross[h])v+=a[l]*b[r];return mod(v,p)}),'UT('+d+', '+p+')');
}
function dihedral(m,ordering='lex'){
 return tupleGroup([m,2],ordering,(a,b)=>[mod(a[0]+(a[1]?-1:1)*b[0],m),(a[1]+b[1])%2],'D'+(2*m)+' (order '+(2*m)+')',v=>'r^'+v[0]+' s^'+v[1]);
}
function dicyclic(m,ordering='lex'){
 return tupleGroup([2*m,2],ordering,(a,b)=>[mod(a[0]+(a[1]?-1:1)*b[0]+m*a[1]*b[1],2*m),(a[1]+b[1])%2],'Dic('+m+') (order '+(4*m)+')',v=>'a^'+v[0]+' b^'+v[1]);
}
const compose=(a,b)=>b.map(i=>a[i]); // a after b, conventional right-to-left composition
function lexCompare(a,b){for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;}
function permutationGroup(gens,label,degree){
 const id=Array.from({length:degree},(_,i)=>i),elements=[id],seen=new Set([key(id)]);
 for(let i=0;i<elements.length;i++)for(let g of gens){let v=compose(elements[i],g),k=key(v);if(!seen.has(k)){seen.add(k);elements.push(v);if(elements.length>MAX_N)throw Error('These generators define a group of order greater than '+MAX_N+'.');}}
 elements.sort(lexCompare);let lookup=new Map(elements.map((v,i)=>[key(v),i]));
 return makeGroup(elements,(a,b)=>lookup.get(key(compose(elements[a],elements[b]))),lookup.get(key(id)),label,v=>'['+v.map(i=>i+1).join(' ')+']','lex');
}
function parseGenerators(raw){
 let rows;try{const r=JSON.parse(raw);if(Array.isArray(r)&&r.every(Array.isArray))rows=r;}catch{}
 if(!rows)rows=String(raw).trim().split(/[\r\n;]+/).map(r=>r.trim()).filter(Boolean).map(r=>r.replace(/[\[\]()]/g,'').split(/[\s,]+/).map(Number));
 if(!rows.length||rows.length>32)throw Error('Enter 1 to 32 permutation generators, one per line.');
 let degree=rows[0].length;if(degree<1||degree>MAX_DEGREE)throw Error('Permutation degree must be between 1 and '+MAX_DEGREE+'.');
 for(let i=0;i<rows.length;i++)if(rows[i].length!==degree||new Set(rows[i]).size!==degree||rows[i].some(x=>!Number.isInteger(x)||x<1||x>degree))throw Error('Generator '+(i+1)+' must be a permutation of 1 through '+degree+'.');
 return {gens:rows.map(r=>r.map(x=>x-1)),degree};
}
function symmetric(d,alt=false){
 let fact=1;for(let i=2;i<=d;i++)fact*=i;checkOrder(alt&&d>=2?fact/2:fact);
 let id=Array.from({length:d},(_,i)=>i),gens=[];
 if(alt){for(let j=2;j<d;j++){let p=id.slice();p[0]=1;p[1]=j;p[j]=0;gens.push(p);}}
 else for(let j=0;j<d-1;j++){let p=id.slice();p[j]=j+1;p[j+1]=j;gens.push(p);}
 return permutationGroup(gens,(alt?'A':'S')+d,d);
}
function customTable(parsed){
 const {m,n,base}=parsed; if(n>MAX_TABLE)throw Error('Custom multiplication tables are limited to order '+MAX_TABLE+' for full associativity validation.');
 let table=m.map(row=>Uint16Array.from(row.map(x=>x-base)));
 for(let i=0;i<n;i++){
  if(new Set(table[i]).size!==n)throw Error('Multiplication-table row '+(i+base)+' does not contain every element exactly once.');
  if(new Set(table.map(r=>r[i])).size!==n)throw Error('Multiplication-table column '+(i+base)+' does not contain every element exactly once.');
 }
 let identity=-1;for(let i=0;i<n;i++)if(table[i].every((x,j)=>x===j)&&table.every((r,j)=>r[i]===j)){identity=i;break;}
 if(identity<0)throw Error('The multiplication table has no two-sided identity.');
 let inv=new Uint16Array(n);
 for(let i=0;i<n;i++){let j=table[i].indexOf(identity);if(j<0||table[j][i]!==identity)throw Error('Element '+(i+base)+' has no two-sided inverse.');inv[i]=j;}
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)if(table[table[a][b]][c]!==table[a][table[b][c]])throw Error('Associativity fails for elements '+[a+base,b+base,c+base].join(', ')+'.');
 return {n,table,inv,identity,labels:Array.from({length:n},(_,i)=>String(i+base)),label:'Custom group (order '+n+')',ordering:'table'};
}
function createGroup(spec,parseMatrix){
 let family=spec.family,ordering=spec.ordering==='colex'?'colex':'lex';
 switch(family){
 case 'abelian':return abelian(factorsFrom(spec.factors),ordering);
 case 'ut':return ut(integer(spec.dimension,'Matrix dimension',2,6),integer(spec.prime,'Field characteristic',2,997),ordering);
 case 'dihedral':return dihedral(integer(spec.m,'Rotation order',2,500),ordering);
 case 'dicyclic':return dicyclic(integer(spec.m,'Dicyclic parameter',2,250),ordering);
 case 'symmetric':return symmetric(integer(spec.degree,'Permutation degree',1,7));
 case 'alternating':return symmetric(integer(spec.degree,'Permutation degree',1,7),true);
 case 'permutation':{let p=parseGenerators(spec.generators);return permutationGroup(p.gens,'Generated permutation group',p.degree)}
 case 'table':return customTable(parseMatrix(spec.table,'auto'));
 default:throw Error('Select a group family.');
 }
}
function evolve(group,base=1,updateRule='abc_inv'){
 if(updateRule!=='abc_inv'&&updateRule!=='abc')throw Error('Unknown CA update rule.');
 const invertRight=updateRule==='abc_inv';
 const {n,table,inv}=group;let row=Uint16Array.from({length:n},(_,i)=>i),m=new Array(n);
 for(let t=0;t<n;t++){
  m[t]=Array.from(row,v=>v+base);if(t===n-1)break;
  const next=new Uint16Array(n);
  for(let j=0;j<n;j++){const a=row[(j+n-1)%n],b=row[j],c=row[(j+1)%n];next[j]=table[table[a][b]][invertRight?inv[c]:c];}
  row=next;
 }
 return m;
}
const api={createGroup,evolve,abelian,ut,dihedral,dicyclic,symmetric,parseGenerators,customTable,MAX_N,MAX_TABLE};
if(typeof module!=='undefined')module.exports=api;else root.CAGroups=api;
})(globalThis);
