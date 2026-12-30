'use strict';
const $=id=>document.getElementById(id), {parseMatrix,parseRanks,construct,example}=CACore;
let symmetry=null,manuallyAdjusted=false,fallbackLayout='',sourceMode='group',generatedGroup=null,similarityOrder=null;
let data=null,result=null,opts=null,positions=[],selected=-1,hover=-1,zoom=1,pan={x:0,y:0},page=0,filtered=[],drawQueued=false,stale=false;
const graph=$('graphCanvas'),ctx=graph.getContext('2d'),heat=$('heat'),hctx=heat.getContext('2d'),wrap=$('canvasWrap');
const PAGE=12, MAX_DRAW=15000, num=n=>n.toLocaleString('en-US');
function updateWord(rule){return rule==='abc'?'abc':'abc⁻¹';}
function status(text,isError=false){$('message').textContent=text;$('message').className=isError?'error':'';}
function groupSpec(){return {family:$('groupFamily').value,ordering:$('ordering').value,factors:$('factors').value,dimension:$('dimension').value,prime:$('prime').value,m:$('mParameter').value,degree:$('permDegree').value,generators:$('generators').value,table:$('groupTable').value};}
function refreshGroupFields(){
 let family=$('groupFamily').value;
 for(const [id,visible] of Object.entries({abelianFields:family==='abelian',utFields:family==='ut',mFields:family==='dihedral'||family==='dicyclic',degreeFields:family==='symmetric'||family==='alternating',generatorFields:family==='permutation',tableFields:family==='table',orderingField:['abelian','ut','dihedral','dicyclic'].includes(family)}))$(id).hidden=!visible;
 $('mLabel').textContent=family==='dicyclic'?'Dicyclic parameter m':'Rotation order m';$('mParameter').max=family==='dicyclic'?250:500;
 $('mHint').textContent=family==='dicyclic'?'Dicyclic group of order 4m; m = a power of 2 gives a generalized quaternion group.':'Dihedral group of order 2m.';
 $('degreeHint').textContent=family==='alternating'?'Alternating group of order d!/2 for d ≥ 2.':'Symmetric group of order d!.';
}
function setSource(mode,mark=true){
 sourceMode=mode;let group=mode==='group';
 $('sourceGroup').classList.toggle('active',group);$('sourceMatrix').classList.toggle('active',!group);
 $('sourceGroup').setAttribute('aria-pressed',String(group));$('sourceMatrix').setAttribute('aria-pressed',String(!group));
 $('groupFields').hidden=!group;$('importArea').hidden=group;$('groupResult').hidden=!group;
 $('generate').textContent=group?'Generate CA matrix & graph':'Generate graph';
 $('matrixInput').readOnly=group;$('matrixSummary').textContent=group?'View generated CA matrix':'Edit CA matrix';
 $('matrixHint').textContent=group?'The n × n rank matrix, including the initial configuration.':'Paste rows separated by newlines; spaces, commas, or JSON arrays accepted.';
 $('base').querySelector('option[value="auto"]').hidden=group;
 if(group){if($('base').value==='auto')$('base').value='1';$('groupResult').after($('matrixPreview'));$('matrixPreview').open=false;refreshGroupFields();}
 else{$('importArea').append($('matrixPreview'));$('matrixPreview').open=true;$('base').value='auto';}
 $('downloadCayley').hidden=!group;$('downloadRanks').hidden=!group;
 if(mark)flagDirty();
}
function loadExample(kind){
 if(kind==='custom')return;
 setSource('group',false);
 $('ordering').value='lex';$('base').value='1';
 if(kind==='d40'){$('groupFamily').value='dihedral';$('mParameter').value='20';$('ordering').value='colex';$('layout').value='similarity';}
 else if(kind==='h27'){$('groupFamily').value='ut';$('dimension').value='3';$('prime').value='3';}
 else{$('groupFamily').value='abelian';$('factors').value=({c5x5:'5, 5',c7x7:'7, 7',c3x3:'3, 3',c7:'7',c11:'11'})[kind];}
 refreshGroupFields();$('symbols').value='1, 2';$('timeRow').value=1;generate();
}
function flagDirty(){
 stale=true;status(sourceMode==='group'?'Input changed. Generate to update the matrix and graph.':'Input changed. Generate to update the graph.');
 if(sourceMode==='group')return;
 try{const d=parseMatrix($('matrixInput').value,$('base').value);$('matrixBadge').textContent=d.n+' × '+d.n;$('vertexCount').value=d.n+' × '+d.n;$('timeRow').max=d.n-1;}catch{$('matrixBadge').textContent='Check input';$('vertexCount').value='—';}
}
function groupDirty(){if(sourceMode==='group'){$('examples').value='custom';$('groupName').textContent='Group definition changed';$('groupSummary').textContent='Generate to compute the new matrix and graph.';flagDirty();}}
const hints={cycle:'Connect consecutive entries of every row, including last to first. Non-permutation rows are closed walks; repeated edges merge and self-loops are omitted.',symbol:'Draw i → j if M(i,j) belongs to the included ranks.',row:'Draw j → M(t,j) for the selected time row t (zero-based).',temporal:'Draw M(t,j) → M(t+1,j) at each site. Repeated pairs are counted.',adjacency:'Draw i → j where M(i,j) ≠ 0, using the cell value as its label.'};
function changeMode(){let mode=$('mode').value;$('symbolsBox').hidden=mode!=='symbol';$('rowBox').hidden=mode!=='row';$('temporalBox').hidden=mode!=='temporal';$('edgeChecks').hidden=mode==='cycle';$('ruleHint').textContent=hints[mode];$('edgeRuleSummary').textContent='Graph rule: '+$('mode').selectedOptions[0].textContent;flagDirty();}
function generate(){
 try{
  const mode=$('mode').value;
  let d,freshGroup=null;
  if(sourceMode==='group'){
   freshGroup=CAGroups.createGroup(groupSpec(),parseMatrix);
   let base=$('base').value==='0'?0:1,updateRule=$('updateRule')?.value||'abc_inv',m=CAGroups.evolve(freshGroup,base,updateRule);
   d={m,n:freshGroup.n,base,ambiguous:false,updateRule};
   // Make an out-of-range default time row valid when the new group is smaller.
   $('timeRow').max=d.n-1;if(Number($('timeRow').value)>=d.n)$('timeRow').value=d.n-1;
  }else d=parseMatrix($('matrixInput').value,$('base').value);
  let o={mode,directed:$('directed').checked,loops:$('loops').checked,row:Number($('timeRow').value),wrap:$('wrapTime').checked};
  if(mode==='cycle'){o.directed=false;o.loops=false;}
  if(mode==='symbol')o.rankSet=parseRanks($('symbols').value,d.n,d.base);
  if(mode==='row'&&$('timeRow').value.trim()==='')throw Error('Enter a time row.');
  const r=construct(d,o);
  data=d;opts=o;result=r;generatedGroup=freshGroup;similarityOrder=null;symmetry=CASymmetry.analyze(r,o);
  if(freshGroup){$('matrixInput').value=d.m.map(row=>row.join(' ')).join('\n');$('groupName').textContent=freshGroup.label;$('groupSummary').textContent='Order '+num(d.n)+' · '+(freshGroup.ordering==='table'?'table rank order':freshGroup.ordering==='colex'?'colexicographic':'lexicographic')+' · identity rank '+(freshGroup.identity+d.base)+' · CA: '+updateWord(d.updateRule);}
  $('downloadCayley').disabled=!freshGroup;$('downloadRanks').disabled=!freshGroup;stale=false;selected=-1;hover=-1;zoom=1;pan={x:0,y:0};page=0;filtered=r.edges;$('searchEdge').value='';
  $('matrixBadge').textContent=d.n+' × '+d.n;$('vertexCount').value=d.n+' × '+d.n;$('timeRow').max=d.n-1;$('rankMin').textContent=d.base;$('rankMax').textContent=d.base+d.n-1;
  $('statN').textContent=num(d.n);$('statE').textContent=num(r.edges.length);$('statC').textContent=num(r.components);$('lastStatLabel').textContent=o.directed?'Self-loops':'Degree'+(symmetry.classes.length>1?'s':'');$('statL').textContent=o.directed?num(r.loopCount):symmetry.classes.length<=4?symmetry.classes.map(c=>c.degree).join(' / '):symmetry.classes[0].degree+'–'+symmetry.classes.at(-1).degree;
  $('edgeStatLabel').textContent=o.directed?'Directed edges':'Undirected edges';$('componentLabel').textContent=o.directed?'Weak components':'Components';
  let rule=mode==='cycle'?(r.nonPermutationRows?'Rows read as closed walks · '+r.nonPermutationRows+' non-permutation rows':'Each row read as a '+d.n+'-cycle'):mode==='symbol'?'Rank set: '+[...o.rankSet].sort((a,b)=>a-b).join(', '):mode==='row'?'Time row t = '+o.row:mode==='temporal'?'Consecutive time rows'+(o.wrap?' · cyclic':''):'Nonzero matrix entries';
  if(rule.length>95)rule=rule.slice(0,92)+'…';
  $('graphSubtitle').textContent=(freshGroup?freshGroup.label+' · CA: '+updateWord(d.updateRule)+' · ':'')+rule+(symmetry.kind==='circulant'?' · circulant C'+d.n+'('+symmetry.jumps.join(', ')+')':'')+' · '+symmetry.description;$('valueHeader').textContent=mode==='symbol'||mode==='adjacency'?'Rank / value':'Occurrences';
  $('edgeCount').textContent=num(r.edges.length)+' edges in graph';$('zoomLabel').textContent='100%';
  status((freshGroup?'CA matrix and graph generated. ':'Graph generated. ')+(r.nonPermutationRows?num(r.nonPermutationRows)+' of '+num(d.n)+' rows '+(r.nonPermutationRows===1?'is a non-permutation':'are non-permutations')+' (closed walks). '+num(r.omittedLoops)+' self-adjacent '+(r.omittedLoops===1?'pair':'pairs')+' omitted.':d.ambiguous?'Ambiguous indexing: using 0-based ranks.':'Matrix validated.'));
  rebuildReverse();
  layoutGraph();paintHeat();renderEdgeTable();updateSelection();scheduleDraw();
 }catch(e){status(e.message,true);}
}
function layoutGraph(){
 if(!data)return;let n=data.n,layout=$('layout').value;manuallyAdjusted=false;fallbackLayout='';
 // A graph with no computed rotational orbit structure must not be forced into many
 // narrowly spaced degree rings. Use a readable fallback and disclose it in the legend.
 if(layout==='symmetry'&&!symmetry?.positions){layout=n<=80&&result.edges.length?'force':'circle';fallbackLayout=layout;}
 if(layout==='degree'&&symmetry.classes.length>6){layout='circle';fallbackLayout=layout;}
 
 if(layout==='force'&&n>200){$('layout').value='circle';layout='circle';status('Force layout is limited to 200 vertices. Using the circular layout.');}
 positions=Array.from({length:n},(_,i)=>{
  if(n===1)return{x:0,y:0};
  if(layout==='grid'){let cols=Math.ceil(Math.sqrt(n*1.35)),rows=Math.ceil(n/cols);return{x:cols===1?0:(i%cols)/(cols-1)*520-260,y:rows===1?0:Math.floor(i/cols)/(rows-1)*370-185};}
  let a=2*Math.PI*i/n-Math.PI/2;return{x:Math.cos(a)*207,y:Math.sin(a)*207};
 });
 if(layout==='similarity'){similarityOrder??=CASimilarity.circularOrder(result.neighbors,result.degree);positions=CASimilarity.circularPositions(similarityOrder);}
 else if(layout==='symmetry'&&symmetry?.positions){positions=symmetry.positions.map(p=>({...p}));}
 else if(layout==='degree'||layout==='symmetry'){const groups=symmetry.classes;groups.forEach((g,k)=>{const vs=result.degree.map((d,i)=>d===g.degree?i:-1).filter(v=>v>=0);let r=groups.length===1?210:210-145*k/(groups.length-1);vs.forEach((v,i)=>{let a=2*Math.PI*i/vs.length-Math.PI/2+k*2.399963229728653;positions[v]={x:r*Math.cos(a),y:r*Math.sin(a)}})});if(n===1)positions=[{x:0,y:0}];}
 if(layout==='force'&&n>1){
  let side=370,k=side/Math.sqrt(n),iterations=n>100?75:125,edges=result.edges.filter(e=>e.a!==e.b);
  for(let iter=0;iter<iterations;iter++){
   let dx=new Float64Array(n),dy=new Float64Array(n);
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    let x=positions[i].x-positions[j].x,y=positions[i].y-positions[j].y,d=Math.hypot(x,y)||.001,f=k*k/d;dx[i]+=x/d*f;dy[i]+=y/d*f;dx[j]-=x/d*f;dy[j]-=y/d*f;
   }
   for(const e of edges){let a=e.a,b=e.b,x=positions[a].x-positions[b].x,y=positions[a].y-positions[b].y,d=Math.hypot(x,y)||.001,f=d*d/k*.5;dx[a]-=x/d*f;dy[a]-=y/d*f;dx[b]+=x/d*f;dy[b]+=y/d*f;}
   let temp=32*(1-iter/iterations)+.2;
   for(let i=0;i<n;i++){const p=positions[i];dx[i]-=p.x*.16;dy[i]-=p.y*.16;let d=Math.hypot(dx[i],dy[i])||1,scale=Math.min(d,temp)/d;p.x+=dx[i]*scale;p.y+=dy[i]*scale;}
  }
  let cx=positions.reduce((s,p)=>s+p.x,0)/n,cy=positions.reduce((s,p)=>s+p.y,0)/n,maxX=1,maxY=1;
  for(const p of positions){p.x-=cx;p.y-=cy;maxX=Math.max(maxX,Math.abs(p.x));maxY=Math.max(maxY,Math.abs(p.y));}
  let scale=Math.min(265/maxX,190/maxY);for(const p of positions){p.x*=scale;p.y*=scale;}
 }
 zoom=1;pan={x:0,y:0};$('zoomLabel').textContent='100%';
 const note=$('similarityNote');note.hidden=!similarityView();note.textContent=similarityView()?num(n)+' vertices · '+num(result.edges.length)+' '+(opts.directed?'directed edges':'edges')+' · circle order groups similar '+(opts.directed?'weak ':'')+'neighbourhoods; colour = '+(opts.directed?'total degree':'degree')+'.':'';
 renderLegend();scheduleDraw();
}
function similarityView(){return $('layout').value==='similarity';}
function radius(){if(similarityView())return data.n<=2?14:Math.min(14,207*Math.sin(Math.PI/data.n)*.72);return data.n<=12?14:data.n<=35?10.5:data.n<=75?7.1:data.n<=150?5:data.n<=350?3.5:2.3}
function scene(){let w=wrap.clientWidth,h=wrap.clientHeight,extent=similarityView()?530:480,s=Math.min(w/extent,h/extent)*zoom;return {w,h,s,cx:w/2+pan.x,cy:h/2+pan.y};}
function toWorld(x,y){let {s,cx,cy}=scene();return{x:(x-cx)/s,y:(y-cy)/s};}
function getHit(x,y){if(!data)return -1;let p=toWorld(x,y),r=radius()+5/scene().s;let best=-1,dist=r;for(let i=0;i<positions.length;i++){let d=Math.hypot(p.x-positions[i].x,p.y-positions[i].y);if(d<dist){dist=d;best=i;}}return best;}
function edgeGeometry(e){
 let a=positions[e.a],b=positions[e.b],r=radius(),direction=opts.directed,arrow=direction?Math.min(8,Math.max(3,r*.62)):0;
 if(e.a===e.b){
  let angle=Math.atan2(a.y,a.x);if(Math.hypot(a.x,a.y)<3)angle=-Math.PI/2;
  let L=Math.max(14,r*1.9),sx=a.x+r*Math.cos(angle-.65),sy=a.y+r*Math.sin(angle-.65),ex=a.x+r*Math.cos(angle+.65),ey=a.y+r*Math.sin(angle+.65),c1x=a.x+L*1.8*Math.cos(angle-.57),c1y=a.y+L*1.8*Math.sin(angle-.57),c2x=a.x+L*1.8*Math.cos(angle+.57),c2y=a.y+L*1.8*Math.sin(angle+.57);
  return {type:'c',sx,sy,ex,ey,c1x,c1y,c2x,c2y,angle:Math.atan2(ey-c2y,ex-c2x),lx:a.x+(L*1.7)*Math.cos(angle),ly:a.y+(L*1.7)*Math.sin(angle),arrow};
 }
 let dx=b.x-a.x,dy=b.y-a.y,d=Math.hypot(dx,dy)||1;
 let curved=opts.directed&&result.neighbors[e.a].has(e.b)&&reverseKeys.has(e.b*data.n+e.a);
 let bend=curved?Math.min(22,d*.17):0,cx=(a.x+b.x)/2-dy/d*bend,cy=(a.y+b.y)/2+dx/d*bend;
 let q1=Math.hypot(cx-a.x,cy-a.y)||1,q2=Math.hypot(b.x-cx,b.y-cy)||1;
 let sx=a.x+(cx-a.x)/q1*r,sy=a.y+(cy-a.y)/q1*r,ex=b.x-(b.x-cx)/q2*(r+1),ey=b.y-(b.y-cy)/q2*(r+1);
 return{type:'q',sx,sy,ex,ey,cx,cy,angle:Math.atan2(ey-cy,ex-cx),lx:(sx+2*cx+ex)/4,ly:(sy+2*cy+ey)/4,arrow};
}
let reverseKeys=new Set();
function displayedEdges(){
 if(!result)return[];
 let ed=result.edges;
 if(selected>=0)return ed.filter(e=>e.a===selected||e.b===selected);
 if(ed.length<=MAX_DRAW)return ed;
 const step=ed.length/MAX_DRAW;return Array.from({length:MAX_DRAW},(_,i)=>ed[Math.floor(i*step)]);
}
function edgeLabel(e){return e.values.length?e.values.join('/'):(e.count>1?String(e.count):'1')}
function scheduleDraw(){if(drawQueued)return;drawQueued=true;requestAnimationFrame(()=>{drawQueued=false;draw();});}
const DEG_COLORS=['#d49b26','#245575','#ae5556','#44877c','#7e62a5','#b77342','#405559','#ae467f','#789444','#3a80b5','#9a583f','#429dae','#756637','#a651ae','#585cd2','#be6036'],JUMP_COLORS=['#245575','#b65a59','#d4a037','#478d82','#7c65aa','#b9794a'];
function symmetryView(){return $('layout').value==='symmetry'&&symmetry?.positions&&!manuallyAdjusted;}
function degreeColor(i){if(opts.directed)return '#217e79';if(symmetry.classes.length===1)return '#29333b';let j=symmetry.classes.findIndex(c=>c.degree===result.degree[i]);return DEG_COLORS[j%DEG_COLORS.length];}
function jump(e){let d=Math.abs(symmetry.index[e.a]-symmetry.index[e.b]);return Math.min(d,data.n-d);}
function edgeStyle(e,dense=false,selection=false){
 if(selection)return {color:'#147e76',width:1.8,opacity:1};
 if(similarityView()){const avg=2*result.edges.length/data.n;return {color:'#6f8da8',width:avg>16?.72:.88,opacity:Math.max(.10,Math.min(.68,.88/Math.sqrt(Math.max(1,avg/3))))};}
 if(dense)return {color:'#8c9ca6',width:.75,opacity:.16};
 if(symmetryView()&&symmetry.kind==='circulant'){
  let k=symmetry.jumps.indexOf(jump(e));return {color:JUMP_COLORS[k%JUMP_COLORS.length]||'#a4aeb6',width:k===0?2.15:1,opacity:k===0?1:.68};
 }
 if(symmetryView()&&symmetry.kind==='symmetry rings'){
  let same=symmetry.rings[e.a]===symmetry.rings[e.b];return same?{color:'#4c555c',width:1.35,opacity:.85}:{color:'#96a9b8',width:.63,opacity:.42};
 }
 return {color:'#829ca8',width:1.1,opacity:.68};
}
function nodeStyle(i,selection=true){
 let active=selection&&i===selected,near=selection&&selected>=0&&result.neighbors[selected].has(i),dim=selection&&selected>=0&&!active&&!near;
 if(similarityView()){const c=symmetry.classes,fill=CASimilarity.degreeColor(result.degree[i],c[0].degree,c.at(-1).degree);return {fill:dim?'#e3e9ec':fill,stroke:active?'#b57817':dim?'#b2c0c7':'#253849',width:active?2.8:Math.min(1.6,radius()*.24),text:dim?'#9babaf':'#172a38'};}
 return {fill:active?'#fff1d8':'#fff',stroke:active?'#b57817':dim?'#cbd5da':degreeColor(i),width:active?2.8:data.n<=35?1.8:1.9,text:dim?'#9babaf':'#172a38'};
}
function visibleLabels(i,forExport=false){return $('labels').checked&&(data.n<=100||(!forExport&&zoom>=2)||(!forExport&&(i===selected||i===hover)));}
function labelFont(){if(similarityView())return data.n<=12?15:data.n<=48?12.3:data.n<=75?10.2:data.n<=100?8.5:7.5;return data.n<=12?13:data.n<=35?11.3:data.n<=75?8.8:7.5;}
function labelPosition(p,r){if(similarityView()){let len=Math.hypot(p.x,p.y),offset=r+labelFont()*.8;return len>1?{x:p.x+p.x/len*offset,y:p.y+p.y/len*offset}:{x:p.x,y:p.y-offset};}return {x:p.x,y:p.y+(r<6?-r-5:.35)};}
function legendItems(){
 let items=[];
 if(similarityView()){const c=symmetry.classes,min=c[0].degree,max=c.at(-1).degree;const values=[...new Set([min,Math.round((min+max)/2),max])];for(const v of values)items.push({type:'node',color:'#253849',fill:CASimilarity.degreeColor(v,min,max),label:(opts.directed?'total degree ':'degree ')+v});items.push({type:'line',color:'#6f8da8',label:opts.directed?'directed edge':'edge'});return items;}
 if(!opts.directed){
  for(let c of symmetry.classes.slice(0,16)){let j=symmetry.classes.indexOf(c),color=symmetry.classes.length===1?'#29333b':DEG_COLORS[j%DEG_COLORS.length];items.push({type:'node',color,label:'degree '+c.degree+' ('+num(c.count)+' '+(c.count===1?'vertex':'vertices')+')'});}
  if(symmetry.classes.length>16)items.push({type:'text',color:'#526978',label:'+'+(symmetry.classes.length-16)+' degree classes'});
 }
 if(symmetryView()&&symmetry.kind==='circulant')symmetry.jumps.slice(0,9).forEach((d,k)=>{const count=result.edges.filter(e=>jump(e)===d).length;items.push({type:'line',color:JUMP_COLORS[k%JUMP_COLORS.length],label:'jump ±'+d+' ('+num(count)+' edges)'});});
 else if(symmetryView()&&symmetry.kind==='symmetry rings')items.push({type:'line',color:'#4c555c',label:'edge within a ring'},{type:'line',color:'#a1b1bd',label:'edge between rings'});
 else items.push({type:'line',color:'#829ca8',label:opts.directed?'directed edge':'edge'});
 if(fallbackLayout)items.push({type:'text',color:'#526978',label:fallbackLayout==='force'?'Force-directed fallback':'Circular fallback'});
 if(symmetryView()&&symmetry.mirror)items.push({type:'dash',color:'#9ba2aa',label:symmetry.dihedral?'one of '+symmetry.dihedral+' mirror axes':'verified mirror axis'});
 return items;
}
function renderLegend(){if(!data)return;let box=$('graphLegend');box.replaceChildren();for(const item of legendItems()){let el=document.createElement('span');el.className='legend-item';if(item.type!=='text'){let sw=document.createElement('span');sw.className=item.type==='node'?'legend-symbol':'legend-segment'+(item.type==='dash'?' legend-dashed':'');sw.style.borderColor=item.color;if(item.fill)sw.style.backgroundColor=item.fill;el.append(sw);}let txt=document.createElement('span');txt.textContent=item.label;el.append(txt);box.append(el);}}
function sortEdges(edges){if(symmetryView()&&symmetry.kind==='symmetry rings')return [...edges].sort((a,b)=>Number(symmetry.rings[a.a]===symmetry.rings[a.b])-Number(symmetry.rings[b.a]===symmetry.rings[b.b]));if(symmetryView()&&symmetry.kind==='circulant')return [...edges].sort((a,b)=>jump(b)-jump(a));return edges;}
function draw(){
 let {w,h,s,cx,cy}=scene(),dpr=Math.min(2,window.devicePixelRatio||1);
 if(graph.width!==Math.round(w*dpr)||graph.height!==Math.round(h*dpr)){graph.width=Math.round(w*dpr);graph.height=Math.round(h*dpr);}
 ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);if(!data)return;
 ctx.translate(cx,cy);ctx.scale(s,s);let edges=sortEdges(displayedEdges()),dense=edges.length>2000,labelEdges=$('weights').checked&&edges.length<=250;
 if(symmetryView()&&symmetry.mirror){ctx.save();ctx.beginPath();ctx.setLineDash([3,3]);ctx.strokeStyle='#a3a9ad';ctx.lineWidth=.85;ctx.moveTo(0,-234);ctx.lineTo(0,234);ctx.stroke();ctx.restore();}
 for(const e of edges){
  const g=edgeGeometry(e);ctx.beginPath();ctx.moveTo(g.sx,g.sy);if(g.type==='c')ctx.bezierCurveTo(g.c1x,g.c1y,g.c2x,g.c2y,g.ex,g.ey);else ctx.quadraticCurveTo(g.cx,g.cy,g.ex,g.ey);
  let style=edgeStyle(e,dense,selected>=0);ctx.strokeStyle=style.color;ctx.globalAlpha=style.opacity;ctx.lineWidth=style.width;ctx.stroke();ctx.globalAlpha=1;
  if(g.arrow&&(!dense||selected>=0)){const z=g.arrow;ctx.beginPath();ctx.moveTo(g.ex,g.ey);ctx.lineTo(g.ex-z*Math.cos(g.angle-.42),g.ey-z*Math.sin(g.angle-.42));ctx.lineTo(g.ex-z*Math.cos(g.angle+.42),g.ey-z*Math.sin(g.angle+.42));ctx.closePath();ctx.fillStyle=style.color;ctx.fill();}
  if(labelEdges){const val=edgeLabel(e);ctx.font='10px ui-monospace, monospace';ctx.textAlign='center';ctx.textBaseline='middle';let tw=ctx.measureText(val).width;ctx.fillStyle='#fffffff2';ctx.fillRect(g.lx-tw/2-2,g.ly-6,tw+4,12);ctx.fillStyle='#365466';ctx.fillText(val,g.lx,g.ly);}
 }
 const r=radius();
 for(let i=0;i<positions.length;i++){
  let p=positions[i],style=nodeStyle(i),active=i===selected;ctx.beginPath();ctx.arc(p.x,p.y,r+(active?1:0),0,Math.PI*2);
  ctx.fillStyle=style.fill;ctx.fill();ctx.strokeStyle=i===hover&&selected!==i?'#d4a037':style.stroke;ctx.lineWidth=style.width;ctx.stroke();
  if(visibleLabels(i)){ctx.font='600 '+labelFont()+'px ui-sans-serif,system-ui';ctx.textAlign='center';ctx.textBaseline='middle';ctx.fillStyle=style.text;const l=labelPosition(p,r);ctx.fillText(i+data.base,l.x,l.y);}
 }
 $('graphStatus').textContent=selected>=0?'Showing '+num(edges.length)+' incident edges · all vertices retained':result.edges.length>MAX_DRAW?'Showing '+num(edges.length)+' sampled edges of '+num(result.edges.length)+' · select a vertex for all incident edges':'Drag vertices · scroll to zoom · select a vertex';
 if(opts.directed&&dense&&selected<0)$('graphStatus').textContent+=' · dense view hides arrowheads';
 if($('weights').checked&&!labelEdges)$('graphStatus').textContent+=' · edge labels hidden above 250 visible edges';
}
function updateSelection(){
 let card=$('selectedCard');card.hidden=selected<0;$('clearSelection').hidden=selected<0;
 if(selected<0)return;
 card.replaceChildren();let title=document.createElement('strong');title.textContent='Vertex '+(selected+data.base);card.append(title);
 const lines=opts.directed?['In-degree: '+result.indeg[selected],'Out-degree: '+result.outdeg[selected]]:['Degree: '+result.degree[selected]];
 if(generatedGroup)lines.unshift('Element: '+generatedGroup.labels[selected]);
 lines.push('Adjacent vertices: '+[...result.neighbors[selected]].filter(i=>i!==selected).length);
 for(const line of lines){let d=document.createElement('div');d.textContent=line;card.append(d);}
}
function selectVertex(i){selected=i;updateSelection();scheduleDraw();}
function renderEdgeTable(){
 if(!result)return;let query=$('searchEdge').value.trim();filtered=query?result.edges.filter(e=>String(e.a+data.base)===query||String(e.b+data.base)===query):result.edges;
 let pages=Math.max(1,Math.ceil(filtered.length/PAGE));page=Math.min(page,pages-1);let frag=document.createDocumentFragment();
 for(const e of filtered.slice(page*PAGE,(page+1)*PAGE)){
  let tr=document.createElement('tr');for(const v of [e.a+data.base,e.b+data.base,e.values.length?e.values.join(', '):e.count]){let td=document.createElement('td');td.textContent=v;tr.append(td);}tr.addEventListener('click',()=>selectVertex(e.a));frag.append(tr);
 }
 if(!filtered.length){let tr=document.createElement('tr'),td=document.createElement('td');td.colSpan=3;td.textContent='No matching edges';tr.append(td);frag.append(tr);}
 $('edgeBody').replaceChildren(frag);$('pageInfo').textContent=filtered.length?num(page*PAGE+1)+'–'+num(Math.min((page+1)*PAGE,filtered.length))+' of '+num(filtered.length):'0 edges';$('prev').disabled=page===0;$('next').disabled=page>=pages-1;
}
const palette=[[32,50,78],[26,118,124],[108,196,154],[235,222,121]];
function rgb(val){let x=data.n===1?0:(val-data.base)/(data.n-1),p=x*(palette.length-1),i=Math.min(palette.length-2,Math.floor(p)),f=p-i;return palette[i].map((a,j)=>Math.round(a+(palette[i+1][j]-a)*f));}
function paintHeat(){let n=data.n;heat.width=heat.height=n;let im=hctx.createImageData(n,n);for(let i=0;i<n;i++)for(let j=0;j<n;j++){const [r,g,b]=rgb(data.m[i][j]),k=4*(i*n+j);im.data[k]=r;im.data[k+1]=g;im.data[k+2]=b;im.data[k+3]=255;}hctx.putImageData(im,0,0);$('cellInfo').textContent='Hover over a cell to inspect its rank.';}
heat.addEventListener('pointermove',e=>{if(!data)return;let rect=heat.getBoundingClientRect(),i=Math.min(data.n-1,Math.max(0,Math.floor((e.clientY-rect.top)/rect.height*data.n))),j=Math.min(data.n-1,Math.max(0,Math.floor((e.clientX-rect.left)/rect.width*data.n)));$('cellInfo').textContent='Time '+i+' · site '+(j+data.base)+' · rank '+data.m[i][j];});
heat.addEventListener('pointerleave',()=>{$('cellInfo').textContent='Hover over a cell to inspect its rank.';});
function adjustZoom(factor,x,y){let prev=zoom,next=Math.max(.35,Math.min(8,prev*factor));let W=wrap.clientWidth,H=wrap.clientHeight;if(x!==undefined){pan.x=x-W/2-(x-W/2-pan.x)*next/prev;pan.y=y-H/2-(y-H/2-pan.y)*next/prev;}zoom=next;$('zoomLabel').textContent=Math.round(zoom*100)+'%';scheduleDraw();}
let drag=null;
graph.addEventListener('pointerdown',e=>{if(!data)return;let rect=graph.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top,hit=getHit(x,y);drag={hit,x,y,sx:x,sy:y,px:pan.x,py:pan.y,moved:false};graph.setPointerCapture(e.pointerId);});
graph.addEventListener('pointermove',e=>{let rect=graph.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top;if(!drag){let hit=getHit(x,y);if(hit!==hover){hover=hit;graph.style.cursor=hit>=0?'pointer':'grab';scheduleDraw();}return;}if(Math.hypot(x-drag.sx,y-drag.sy)>3)drag.moved=true;if(drag.moved){if(drag.hit>=0){positions[drag.hit]=toWorld(x,y);if(!manuallyAdjusted){manuallyAdjusted=true;renderLegend();}}else{pan.x=drag.px+x-drag.sx;pan.y=drag.py+y-drag.sy;}scheduleDraw();}});
graph.addEventListener('pointerup',e=>{if(drag&&!drag.moved)selectVertex(drag.hit===selected?-1:drag.hit);drag=null;});graph.addEventListener('pointercancel',()=>{drag=null;});
graph.addEventListener('wheel',e=>{e.preventDefault();let r=graph.getBoundingClientRect();adjustZoom(Math.exp(-e.deltaY*.0015),e.clientX-r.left,e.clientY-r.top);},{passive:false});
function download(blob,name){let url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),3000);}
function xml(s){return String(s).replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&apos;"}[c]));}
function figureSVG(){
 if(!data)return null;
 let r=radius(),all=result.edges,dense=all.length>2000,sampled=all.length>MAX_DRAW,edges=sortEdges(sampled?Array.from({length:MAX_DRAW},(_,i)=>all[Math.floor(i*all.length/MAX_DRAW)]):all),showEdge=$('weights').checked&&edges.length<=250;
 const W=650, plotH=590, legend=legendItems(),legendRows=Math.max(1,Math.ceil(legend.length/2)),H=plotH+48+legendRows*25+(sampled?24:0),cx=W/2,cy=322;
 const bound=Math.max(220,...positions.map(p=>Math.max(Math.abs(p.x),Math.abs(p.y)))),s=255/(bound+(similarityView()?radius()+labelFont()*1.6+10:10));
 const title=similarityView()?((generatedGroup&&generatedGroup.label.length<45?generatedGroup.label+': ':'')+num(data.n)+' vertices, '+num(all.length)+' '+(opts.directed?'directed edges':'edges')):(generatedGroup&&generatedGroup.label.length<34?generatedGroup.label+': ':'')+(opts.mode==='cycle'?'Graph from the '+data.n+'×'+data.n+' matrix ('+(result.nonPermutationRows?'rows read as closed walks':'each row read as a '+data.n+'-cycle')+')':'Graph from the '+data.n+'×'+data.n+' matrix');
 let deg=symmetry.classes.length<=6?symmetry.classes.map(c=>c.degree).join('/'):'range '+symmetry.classes[0].degree+'–'+symmetry.classes.at(-1).degree;
 let subtitle=(symmetry.kind==='circulant'?'≅ circulant C'+data.n+'('+symmetry.jumps.join(', ')+') · ':'')+(symmetry.classes.length===1&&!opts.directed?symmetry.classes[0].degree+'-regular · ':data.n+' vertices · ')+num(all.length)+' edges'+(symmetry.classes.length>1&&!opts.directed?' · degrees '+deg:'')+(symmetry.description?' · '+symmetry.description:'');
 if(subtitle.length>100)subtitle=subtitle.replace(' · '+symmetry.description,'');
 if(similarityView())subtitle='Circle order groups similar '+(opts.directed?'weak ':'')+'neighbourhoods; colour = '+(opts.directed?'total degree':'degree');
 const sub2=!similarityView()&&(subtitle.length>80||!subtitle.includes(symmetry.description))&&symmetry.description&&!subtitle.includes(symmetry.description)?symmetry.description:'';
 let parts=['<svg xmlns="http://www.w3.org/2000/svg" width="'+W+'" height="'+H+'" viewBox="0 0 '+W+' '+H+'"><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" fill="#17232e"><text x="325" y="23" text-anchor="middle" font-size="14">'+xml(data.updateRule?title+' · '+updateWord(data.updateRule):title)+'</text><text x="325" y="43" text-anchor="middle" font-size="12.5">'+xml(subtitle)+'</text>',sub2?'<text x="325" y="59" text-anchor="middle" font-size="12">'+xml(sub2)+'</text>':'','</g><g transform="translate('+cx+' '+cy+') scale('+s+')">'];
 if(symmetryView()&&symmetry.mirror)parts.push('<path d="M0 -234 L0 234" stroke="#a3a9ad" stroke-width=".85" stroke-dasharray="3 3" fill="none"/>');
 for(const e of edges){let g=edgeGeometry(e),st=edgeStyle(e,dense,false),path='M '+g.sx+' '+g.sy+(g.type==='c'?' C '+[g.c1x,g.c1y,g.c2x,g.c2y,g.ex,g.ey].join(' '):' Q '+[g.cx,g.cy,g.ex,g.ey].join(' '));
 parts.push('<path d="'+path+'" stroke="'+st.color+'" stroke-width="'+st.width+'" opacity="'+st.opacity+'" fill="none"/>');if(g.arrow&&!dense){let z=g.arrow;parts.push('<polygon points="'+[[g.ex,g.ey],[g.ex-z*Math.cos(g.angle-.42),g.ey-z*Math.sin(g.angle-.42)],[g.ex-z*Math.cos(g.angle+.42),g.ey-z*Math.sin(g.angle+.42)]].map(p=>p.join(',')).join(' ')+'" fill="'+st.color+'"/>');}if(showEdge)parts.push('<text x="'+g.lx+'" y="'+g.ly+'" text-anchor="middle" dominant-baseline="middle" font-family="monospace" font-size="10" paint-order="stroke" stroke="white" stroke-width="3" fill="#365466">'+xml(edgeLabel(e))+'</text>');
 }
 positions.forEach((p,i)=>{let st=nodeStyle(i,false);parts.push('<circle cx="'+p.x+'" cy="'+p.y+'" r="'+r+'" fill="'+st.fill+'" stroke="'+st.stroke+'" stroke-width="'+st.width+'"/>');if(visibleLabels(i,true)){const l=labelPosition(p,r);parts.push('<text x="'+l.x+'" y="'+l.y+'" text-anchor="middle" dominant-baseline="central" font-family="Arial,sans-serif" font-weight="600" font-size="'+labelFont()+'" fill="'+st.text+'">'+(i+data.base)+'</text>');}});parts.push('</g>');
 legend.forEach((item,i)=>{let x=90+(i%2)*268,y=plotH+21+Math.floor(i/2)*25;let glyph=item.type==='node'?'<circle cx="'+(x+10)+'" cy="'+(y-4)+'" r="5.5" fill="'+(item.fill||'white')+'" stroke="'+item.color+'" stroke-width="2.2"/>':item.type==='text'?'':'<path d="M'+x+' '+(y-4)+' h20" stroke="'+item.color+'" stroke-width="1.8" '+(item.type==='dash'?'stroke-dasharray="3 3"':'')+'/>';parts.push(glyph+'<text x="'+(x+29)+'" y="'+y+'" font-family="Arial,sans-serif" font-size="12" fill="#17232e">'+xml(item.label)+'</text>');});
 if(sampled)parts.push('<text x="325" y="'+(H-10)+'" text-anchor="middle" font-family="Arial,sans-serif" font-size="11" fill="#617384">Sampled '+num(edges.length)+' of '+num(all.length)+' edges; full graph available in CSV.</text>');parts.push('</svg>');return {svg:parts.join(''),W,H};
}
function exportSVG(){let f=figureSVG();if(f)download(new Blob([f.svg],{type:'image/svg+xml;charset=utf-8'}),'ca-graph-'+data.n+'.svg');}
function exportPNG(){let f=figureSVG();if(!f)return;let image=new Image(),url=URL.createObjectURL(new Blob([f.svg],{type:'image/svg+xml;charset=utf-8'})),n=data.n;image.onload=()=>{let c=document.createElement('canvas');c.width=f.W*3;c.height=f.H*3;let x=c.getContext('2d');x.fillStyle='white';x.fillRect(0,0,c.width,c.height);x.drawImage(image,0,0,c.width,c.height);c.toBlob(b=>{if(b)download(b,'ca-graph-'+n+'.png');},'image/png');URL.revokeObjectURL(url)};image.onerror=()=>{URL.revokeObjectURL(url);status('Could not create PNG. Export the SVG instead.',true)};image.src=url;}
function exportCSV(){if(!data)return;let header='source,target,occurrences,rank_values\n',rows=result.edges.map(e=>[e.a+data.base,e.b+data.base,e.count,'"'+e.values.join(';')+'"'].join(',')).join('\n');download(new Blob([header,rows],{type:'text/csv;charset=utf-8'}),'ca-graph-edges.csv');}
$('generate').addEventListener('click',()=>{generate();rebuildReverse();scheduleDraw();});
function rebuildReverse(){reverseKeys=opts?.directed?new Set(result.edges.map(e=>e.a*data.n+e.b)):new Set();}
$('examples').addEventListener('change',e=>{loadExample(e.target.value);scheduleDraw();});
$('sourceGroup').addEventListener('click',()=>{if(sourceMode!=='group')setSource('group');});
$('sourceMatrix').addEventListener('click',()=>{if(sourceMode!=='matrix')setSource('matrix');});
$('groupFamily').addEventListener('change',()=>{refreshGroupFields();groupDirty();});
for(const id of ['factors','dimension','prime','mParameter','permDegree','generators','groupTable','ordering'])$(id).addEventListener('input',groupDirty);
$('updateRule')?.addEventListener('change',flagDirty);
$('matrixInput').addEventListener('input',flagDirty);$('base').addEventListener('change',flagDirty);$('mode').addEventListener('change',changeMode);
for(const id of ['symbols','timeRow','wrapTime','directed','loops'])$(id).addEventListener('input',flagDirty);
$('layout').addEventListener('change',layoutGraph);$('labels').addEventListener('change',scheduleDraw);$('weights').addEventListener('change',scheduleDraw);
$('minus').addEventListener('click',()=>adjustZoom(.8));$('plus').addEventListener('click',()=>adjustZoom(1.25));$('resetView').addEventListener('click',()=>{layoutGraph();});
$('clearSelection').addEventListener('click',()=>selectVertex(-1));$('searchEdge').addEventListener('input',()=>{page=0;renderEdgeTable()});$('prev').addEventListener('click',()=>{page--;renderEdgeTable()});$('next').addEventListener('click',()=>{page++;renderEdgeTable()});
$('uploadBtn').addEventListener('click',()=>$('fileInput').click());$('fileInput').addEventListener('change',async e=>{try{const f=e.target.files[0];if(!f)return;if(f.size>25e6)throw Error('File is too large. Choose a matrix file under 25 MB.');setSource('matrix',false);$('matrixInput').value=await f.text();$('base').value='auto';flagDirty();}catch(e){status(e.message,true);}finally{$('fileInput').value='';}});
function exportCA(){if(data)download(new Blob([data.m.map(r=>r.join(',')).join('\n')],{type:'text/csv;charset=utf-8'}),'ca-matrix-'+data.n+'.csv');}
$('exportSvg').addEventListener('click',exportSVG);$('exportPng').addEventListener('click',exportPNG);$('exportEdges').addEventListener('click',exportCSV);$('exportMatrix').addEventListener('click',exportCA);$('downloadCA').addEventListener('click',exportCA);
$('downloadCayley').addEventListener('click',()=>{if(generatedGroup&&data)download(new Blob([generatedGroup.table.map(r=>Array.from(r,v=>v+data.base).join(',')).join('\n')],{type:'text/csv;charset=utf-8'}),'cayley-table-'+data.n+'.csv');});
$('downloadRanks').addEventListener('click',()=>{if(generatedGroup&&data){const csv='rank,element\n'+generatedGroup.labels.map((label,i)=>(i+data.base)+',"'+label.replace(/"/g,'""')+'"').join('\n');download(new Blob([csv],{type:'text/csv;charset=utf-8'}),'group-ranks-'+data.n+'.csv');}});

$('helpBtn').addEventListener('click',()=>$('help').showModal());$('closeHelp').addEventListener('click',()=>$('help').close());
new ResizeObserver(scheduleDraw).observe(wrap);
const brand=$('brandCanvas').getContext('2d');brand.strokeStyle='#b1dfd7';brand.lineWidth=1.8;for(const [a,b] of [[0,1],[1,2],[2,3],[3,0],[0,2]]){let p=[[21,8],[34,21],[21,34],[8,21]];brand.beginPath();brand.moveTo(...p[a]);brand.lineTo(...p[b]);brand.stroke();}for(const [x,y] of [[21,8],[34,21],[21,34],[8,21]]){brand.beginPath();brand.arc(x,y,3.7,0,Math.PI*2);brand.fillStyle='#8ed4c7';brand.fill();}
setSource('group',false);loadExample('c5x5');scheduleDraw();
