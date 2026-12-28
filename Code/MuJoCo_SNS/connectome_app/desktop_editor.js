// Desktop extensions to the original full editor. Graph fields are preserved.
let desktopBridge=null, desktopChangeTimer=null;
const desktopMeta=new WeakMap(), desktopCopy=x=>JSON.parse(JSON.stringify(x));
const desktopUuid=p=>crypto.randomUUID?crypto.randomUUID():'xxxxxxxx-xxxx-4xxx-yxxx-xxxxxxxxxxxx'.replace(/[xy]/g,c=>{const r=Math.random()*16|0;return(c==='x'?r:(r&3|8)).toString(16);});
function desktopClean(x){const y={};for(const[k,v]of Object.entries(x))if(k!=='el'&&!k.startsWith('_ui'))y[k]=v;return desktopCopy(y);}
function desktopMetaOf(g){const x=desktopCopy(g);delete x.nodes;delete x.edges;delete x.synapses;delete x.groups;delete x.hidden;return x;}
function desktopNodeModel(type){return ['MUSCLE','ADAPTER','SPINDLE','TENDON','PORT-load'].includes(type)?{kind:'physical'}:{kind:'graded',capacitance_nF:30,conductance_uS:1,rest_mV:0,bias_nA:0};}
function desktopSyn(e){return e.synapse||{gmax_uS:e.gain===undefined?.5:e.gain,reversal_mV:e.sign==='inh'?-5:8,threshold_mV:0,saturation_mV:5};}
function desktopEnsureTab(){const m=models[activeTab];if(!m.desktopId)m.desktopId=desktopUuid('tab');return m;}
function specOf(ns,es,gn,hid){const by=new Map(ns.map(n=>[n.id,n]));return desktopCopy({...desktopMeta.get(ns),schema:'sns-connectome-project/1',nodes:ns.map(desktopClean),edges:es.map(e=>{if(!by.has(e.from)||!by.has(e.to))throw Error('Unresolved edge '+e.id);return{...desktopClean(e),fromId:e.from,toId:e.to,from:by.get(e.from).label,to:by.get(e.to).label};}),groups:desktopCopy(gn),hidden:[...hid]});}
function specOfLocal(ns,es){const root=desktopMeta.get(nodes)||{};desktopMeta.set(ns,{schema:'sns-connectome-project/1',clock:desktopCopy(root.clock||{dt_ms:2}),presentation:desktopCopy(root.presentation||{style:'schematic'})});return specOf(ns,es,{},new Set());}
function materialize(spec){const ns=[],es=[],byid=new Map(),bylabel=new Map();
 for(const raw of spec.nodes||[]){const n={...desktopCopy(raw),id:raw.id||desktopUuid('n')};ns.push(n);byid.set(n.id,n);bylabel.set(n.label,n);}
 for(const raw of spec.edges||spec.synapses||[]){const a=byid.get(raw.fromId)||bylabel.get(raw.from),b=byid.get(raw.toId)||bylabel.get(raw.to);if(!a||!b)throw Error('Unresolved edge endpoint '+JSON.stringify(raw));es.push({...desktopCopy(raw),id:raw.id||desktopUuid('e'),from:a.id,to:b.id,pts:(raw.pts||[]).map(p=>Array.isArray(p)?{x:p[0],y:p[1]}:desktopCopy(p))});}
 desktopMeta.set(ns,desktopMetaOf(spec));return{nodes:ns,edges:es};}
function reloadCurrent(spec,keepUndo){if(!keepUndo)snapshot();const m=materialize(spec);clearCanvasDom();if(bandRect){bandRect.remove();bandRect=null;}band=null;nodes=m.nodes;edges=m.edges;sel=null;selSet.clear();linkFrom=null;hiddenG=new Set(spec.hidden||[]);grpNames=spec.groups||{};selGrp=null;nodes.forEach(n=>renderNode(n,false));redrawEdges();renderTree();fitView();desktopStyleState();persist();}
const desktopOriginalAdd=addNode;
addNode=function(type,x,y,label,silent,grp,sub){if(!silent)snapshot();const n=desktopOriginalAdd(type,x,y,label,true,grp,sub);n.id=desktopUuid('n');n.model=desktopNodeModel(type);if(n.el){n.el.remove();renderNode(n,false);}if(!silent){renderTree();persist();}return n;};
// Preserve actual child identities behind the display endpoint of packed modules.
function packSub(){if(!selSet.size){status('Select nodes to pack.');return;}const ids=new Set(selSet),packed=nodes.filter(n=>ids.has(n.id)),inner=edges.filter(e=>ids.has(e.from)&&ids.has(e.to));const name=prompt('Subsystem name:','Subnetwork');if(!name)return;snapshot();const sub=specOfLocal(packed,inner);let x=0,y=0;packed.forEach(n=>{x+=n.x;y+=n.y;n.el?.remove();});const host={id:desktopUuid('n'),type:'SUB',label:uniqueLabel(name),x:x/packed.length,y:y/packed.length,sub};
 edges=edges.filter(e=>!inner.includes(e)).map(e=>{const r={...e};if(ids.has(e.from)){r.fromPath=[e.from,...(e.fromPath||[])];r.from=host.id;}if(ids.has(e.to)){r.toPath=[e.to,...(e.toPath||[])];r.to=host.id;}return r;});const metadata=desktopMeta.get(nodes);for(const p of metadata?.inputs||[])if(ids.has(p.node_id)){p.node_path=[p.node_id,...(p.node_path||[])];p.node_id=host.id;}nodes=nodes.filter(n=>!ids.has(n.id));desktopMeta.set(nodes,metadata);nodes.push(host);renderNode(host,false);redrawEdges();renderTree();sel={kind:'node',id:host.id};selSet=new Set([host.id]);applySelClasses();updatePanel();persist();}
function unpackSub(){
 const id=sel?.kind==='node'?sel.id:selSet.size===1?[...selSet][0]:null,host=nodeById(id);
 if(!host?.sub){status('Select a subsystem to unpack.');return;}
 const boundary=edges.filter(e=>e.from===host.id||e.to===host.id);
 for(const e of boundary)for(const side of['from','to'])if(e[side]===host.id&&!(e[side+'Path']||[]).length){status('This legacy module lacks a child boundary binding. Bind it before unpacking.');return;}
 snapshot();const m=materialize(host.sub),cx=m.nodes.reduce((s,n)=>s+n.x,0)/(m.nodes.length||1),cy=m.nodes.reduce((s,n)=>s+n.y,0)/(m.nodes.length||1),dx=host.x-cx,dy=host.y-cy;
 for(const n of m.nodes){n.x+=dx;n.y+=dy;if(n.sub&&n.scope?.layer&&n.scope?.side&&/^(Left|Right|Shared) ·/.test(n.label))n.label=n.scope.side+' '+n.scope.layer+'\n'+n.sub.nodes.length+' cells';}
 for(const e of m.edges)e.pts=(e.pts||[]).map(p=>({x:p.x+dx,y:p.y+dy}));
 for(const e of boundary)for(const side of['from','to'])if(e[side]===host.id){const path=[...e[side+'Path']];e[side]=path.shift();e[side+'Path']=path;}
 host.el?.remove();const metadata=desktopMeta.get(nodes);
 for(const p of metadata?.inputs||[])if(p.node_id===host.id){const path=[...(p.node_path||[])];p.node_id=path.shift();p.node_path=path;}
 grpNames={...grpNames,...host.sub.groups};nodes=nodes.filter(n=>n!==host);desktopMeta.set(nodes,metadata);nodes.push(...m.nodes);edges.push(...m.edges);m.nodes.forEach(n=>renderNode(n,false));redrawEdges();renderTree();clearSel();persist();
}
const desktopOriginalEnter=enterSub,desktopOriginalExit=exitSub;
enterSub=function(n){desktopOriginalEnter(n);desktopStyleState();desktopBoundaryNote();};
exitSub=function(){desktopOriginalExit();desktopStyleState();};
function desktopBoundaryNote(){if(!ctxStack.length)return;const f=ctxStack.at(-1),count=f.edges.filter(e=>e.from===f.hostNode.id||e.to===f.hostNode.id).length;status(`Editing ${f.hostNode.label}; ${count} external connections retain their child endpoint bindings. Ctrl+S saves the parent project.`);}
function copySel(){if(!selSet.size){status('Nothing selected.');return;}clip=specOfLocal(nodes.filter(n=>selSet.has(n.id)),edges.filter(e=>selSet.has(e.from)&&selSet.has(e.to)));const inputs=(desktopMeta.get(nodes)?.inputs||[]).filter(p=>selSet.has(p.node_id));if(inputs.length)clip.inputs=desktopCopy(inputs);status('Copied selected nodes, internal connections, and nested subnetworks.');}
function desktopCloneIds(spec){const x=desktopCopy(spec),map=new Map();function collect(g){for(const n of g.nodes){map.set(n.id,desktopUuid('n'));if(n.sub)collect(n.sub);}for(const e of g.edges||[])map.set(e.id,desktopUuid('e'));}collect(x);function apply(g){for(const n of g.nodes){n.id=map.get(n.id);if(n.sub)apply(n.sub);}for(const e of g.edges||[]){e.id=map.get(e.id);for(const s of['from','to']){if(e[s+'Id'])e[s+'Id']=map.get(e[s+'Id'])||e[s+'Id'];if(e[s+'Path'])e[s+'Path']=e[s+'Path'].map(id=>map.get(id)||id);}}for(const p of g.inputs||[]){if(map.has(p.node_id))p.node_id=map.get(p.node_id);if(p.node_path)p.node_path=p.node_path.map(id=>map.get(id)||id);}}apply(x);return x;}
function pasteClip(){if(!clip)return;const data=desktopCloneIds(clip),names=new Map(),taken=new Set(nodes.map(n=>n.label));for(const n of data.nodes){const old=n.label;let label=old,i=2;while(taken.has(label))label=old+'_'+i++;taken.add(label);n.label=label;names.set(old,label);}for(const e of data.edges||[]){e.from=names.get(e.from)||e.from;e.to=names.get(e.to)||e.to;}const m=materialize(data),x0=Math.min(...m.nodes.map(n=>n.x)),y0=Math.min(...m.nodes.map(n=>n.y)),dx=lastMouseWorld.x-x0,dy=lastMouseWorld.y-y0;snapshot();for(const n of m.nodes){n.x+=dx;n.y+=dy;nodes.push(n);renderNode(n,false);}for(const e of m.edges){e.pts=e.pts.map(p=>({x:p.x+dx,y:p.y+dy}));edges.push(e);}if(data.inputs?.length){const meta=desktopMeta.get(nodes)||{};meta.inputs=[...(meta.inputs||[]),...desktopCopy(data.inputs)];desktopMeta.set(nodes,meta);}sel=null;selSet=new Set(m.nodes.map(n=>n.id));redrawEdges();renderTree();applySelClasses();updatePanel();persist();}
// A destination marker sits at the actual object boundary; ports are view fields.
function desktopSchematic(){return (desktopMeta.get(nodes)?.presentation?.style||'schematic')!=='legacy';}
function desktopGeom(n){const old=!desktopSchematic(),t=TYPES[n.type]||TYPES.MN;return{w:n.view?.width||(old?(t.shape==='ellipse'?60:t.shape==='rect'?52:36):n.type==='ADAPTER'?54:n.type==='MUSCLE'?140:130),h:n.view?.height||(old?(t.shape==='ellipse'?26:t.shape==='rect'?26:36):n.type==='MUSCLE'?94:54),shape:n.view?.shape||(n.type==='ADAPTER'?'circle':n.type==='MUSCLE'?'muscle':n.type==='SPINDLE'?'spindle':n.type==='TENDON'?'tendon':old?t.shape:'box')};}
function desktopNodeHit(n,p){const g=desktopGeom(n);return Math.abs(p.x-n.x)<=g.w/2&&Math.abs(p.y-n.y)<=g.h/2;}
function anchor(n,tx,ty,port){const g=desktopGeom(n),dx=tx-n.x,dy=ty-n.y;if(port){const o=Math.max(0,Math.min(1,port.offset??.5));return port.side==='left'?{x:n.x-g.w/2,y:n.y-g.h/2+g.h*o}:port.side==='right'?{x:n.x+g.w/2,y:n.y-g.h/2+g.h*o}:port.side==='top'?{x:n.x-g.w/2+g.w*o,y:n.y-g.h/2}:{x:n.x-g.w/2+g.w*o,y:n.y+g.h/2};}const scale=g.shape==='circle'||g.shape==='ellipse'?1/(Math.hypot(dx/(g.w/2),dy/(g.h/2))||1):Math.min(g.w/2/(Math.abs(dx)||1e-12),g.h/2/(Math.abs(dy)||1e-12));return{x:n.x+dx*scale,y:n.y+dy*scale};}
function edgeVerts(e){const a=nodeById(e.from),b=nodeById(e.to);if(!a||!b)return null;const ps=e.pts?.length?e.pts:e._uiPts||[],first=ps[0]||b,last=ps.at(-1)||a,vs=[anchor(a,first.x,first.y,e.fromPort||e._uiFromPort),...ps.map(p=>({...p})),anchor(b,last.x,last.y,e.toPort||e._uiToPort)],segs=[];for(let i=0;i<vs.length-1;i++)segs.push({x1:vs[i].x,y1:vs[i].y,x2:vs[i+1].x,y2:vs[i+1].y});return{vs,segs};}
const dEl=(tag,attrs={},value)=>{const e=document.createElementNS(NS,tag);for(const[k,v]of Object.entries(attrs))e.setAttribute(k,v);if(value!==undefined)e.textContent=value;return e;};
const schematicFont = 'Arial, Helvetica, sans-serif';
let labelMeasure;

function renderSchematicLabel(text, node, geometry) {
 const caption = geometry.shape === 'spindle';
 const compactSymbol = ['circle','ellipse','muscle','tendon'].includes(geometry.shape);
 const maxWidth = Math.max(1, geometry.w * (compactSymbol ? .78 : 1) - (compactSymbol ? 2 : 16));
 const maxHeight = caption ? Infinity : Math.max(1, geometry.h - 10);
 labelMeasure ??= document.createElement('canvas').getContext('2d');
 const paragraphs = node.label.split('\n');
 let fontSize = desktopSchematic() ? (node.sub ? 34 : 32) : 16;
 let lines;
 for (;;) {
  labelMeasure.font = `700 ${fontSize}px ${schematicFont}`;
  lines = paragraphs.flatMap(paragraph => {
   if (compactSymbol || labelMeasure.measureText(paragraph).width <= maxWidth) return [paragraph];
   const wrapped = [''];
   for (const word of paragraph.split(/\s+/)) {
    const current = wrapped.at(-1);
    const next = current ? current + ' ' + word : word;
    if (current && labelMeasure.measureText(next).width > maxWidth) wrapped.push(word);
    else wrapped[wrapped.length - 1] = next;
   }
   return wrapped;
  });
  const width = Math.max(...lines.map(line => labelMeasure.measureText(line).width));
  const height = (lines.length - 1) * fontSize * 1.04 + fontSize * .84;
  if (fontSize <= 1 || (width <= maxWidth && height <= maxHeight)) break;
  fontSize--;
 }
 const lineHeight = fontSize * 1.04;
 const span = (lines.length - 1) * lineHeight;
 const baseline = caption ? node.y - geometry.h / 2 - fontSize * .28 - 5 - span
                          : node.y + fontSize * .32 - span / 2;
 text.replaceChildren();
 text.style.fontFamily = schematicFont;
 text.style.fontWeight = '700';
 text.style.fontSize = `${fontSize}px`;
 text.setAttribute('fill', '#17232d');
 text.setAttribute('x', node.x);
 text.setAttribute('y', baseline);
 lines.forEach((line, i) => text.appendChild(dEl('tspan', {x:node.x, dy:i ? lineHeight : 0}, line)));
}

const desktopOriginalRenderNode=renderNode;
renderNode=function(n,keep){desktopOriginalRenderNode(n,keep);if(!n.el)return;const g=desktopGeom(n),el=n.el,old=el.querySelector('circle,ellipse,rect');if(old)old.remove();const x=n.x-g.w/2,y=n.y-g.h/2,color=n.view?.fill||(['HC-PF-E','HC-PF-F','HC-RG-E','HC-RG-F'].includes(n.type)?'#FFE52E':n.type==='SUB'?'#DDEBCC':n.type==='ADAPTER'?'#FA8E80':['MUSCLE','SPINDLE','TENDON'].includes(n.type)?'#F4D8BE':'#9AD8F1');let shape;
 if(g.shape==='circle'||g.shape==='ellipse')shape=dEl('ellipse',{cx:n.x,cy:n.y,rx:g.w/2,ry:g.h/2});else if(g.shape==='muscle')shape=dEl('path',{d:`M ${n.x} ${y} C ${x+g.w*7/6} ${y+g.h*.17} ${x+g.w*7/6} ${y+g.h*.83} ${n.x} ${y+g.h} C ${x-g.w/6} ${y+g.h*.83} ${x-g.w/6} ${y+g.h*.17} ${n.x} ${y} Z`});else if(g.shape==='tendon')shape=dEl('path',{d:`M ${n.x} ${y} L ${x+g.w} ${n.y} L ${n.x} ${y+g.h} L ${x} ${n.y} Z`});else shape=dEl('rect',{x,y,width:g.w,height:g.h,rx:12});shape.setAttribute('fill',desktopSchematic()?(n.type==='PF'?'#FFE52E':color):'#fff');shape.setAttribute('stroke','#263238');shape.setAttribute('stroke-width','1.5');el.insertBefore(shape,el.firstChild);
 const txt=el.querySelector('text');renderSchematicLabel(txt,n,g);
 if(g.shape==='spindle'){const pts=[];for(let k=0;k<11;k++)pts.push(`${x+g.w*.15+k*g.w*.07},${n.y+(k%2?8:-8)}`);el.insertBefore(dEl('polyline',{points:pts.join(' '),fill:'none',stroke:'#73533E','stroke-width':1.4}),txt);}
 const ring=el.querySelector('.subring');if(ring){ring.remove();el.appendChild(dEl('rect',{x:x-5,y:y-5,width:g.w+10,height:g.h+10,rx:14,fill:'none',stroke:'#526B45','stroke-dasharray':'4 3','pointer-events':'none'}));}
};
function desktopPath(G,hm){let d=`M ${G.vs[0].x} ${G.vs[0].y}`;for(let i=0;i<G.segs.length;i++){const a=G.vs[i],b=G.vs[i+1],len=Math.hypot(b.x-a.x,b.y-a.y)||1,ux=(b.x-a.x)/len,uy=(b.y-a.y)/len,r0=i?Math.min(10,len/3,Math.hypot(a.x-G.vs[i-1].x,a.y-G.vs[i-1].y)/3):0,r1=i<G.segs.length-1?Math.min(10,len/3,Math.hypot(b.x-G.vs[i+2].x,b.y-G.vs[i+2].y)/3):0;if(i)d+=` Q ${a.x} ${a.y} ${a.x+ux*r0} ${a.y+uy*r0}`;let done=r0;for(const h of(hm?.[i]||[]).slice().sort((a,b)=>a.t-b.t)){const c=h.t*len;if(c-7<=done+1||c+7>=len-r1-1)continue;d+=` L ${a.x+ux*(c-7)} ${a.y+uy*(c-7)} A 7 7 0 0 1 ${a.x+ux*(c+7)} ${a.y+uy*(c+7)}`;done=c+7;}d+=` L ${b.x-ux*r1} ${b.y-uy*r1}`;}return d;}
function renderEdge(e,hm){const G=edgeVerts(e);if(!G||isHiddenNode(nodeById(e.from))||isHiddenNode(nodeById(e.to)))return;const g=dEl('g',{class:'edge','data-id':e.id}),physical=e.kind==='physical'||['ADAPTER','MUSCLE','SPINDLE','TENDON'].includes(nodeById(e.from).type)||['ADAPTER','MUSCLE','SPINDLE','TENDON'].includes(nodeById(e.to).type),color=physical?'#9E5F45':/^#[0-9a-f]{6}$/i.test(e.view?.stroke)?e.view.stroke:'#333',p=desktopSyn(e),off=!physical&&p.gmax_uS===0;if(physical)e.kind='physical';
 const target=nodeById(e.to);
 const triangle=physical||e.sign==='inh' ? null : excitatoryTerminal(G,target,desktopGeom(target),12);
 const d=desktopPath(G,hm);
 g.append(dEl('path',{d,fill:'none',stroke:'white','stroke-width':6.5}),dEl('path',{d,fill:'none',stroke:color,'stroke-width':2,'stroke-linejoin':'round','stroke-dasharray':off?'9 6':'none','pointer-events':'none'}));const end=G.vs.at(-1),before=G.vs.at(-2),L=Math.hypot(end.x-before.x,end.y-before.y)||1,ux=(end.x-before.x)/L,uy=(end.y-before.y)/L;
 if(physical)g.append(dEl('polyline',{points:`${end.x-ux*10-uy*4},${end.y-uy*10+ux*4} ${end.x},${end.y} ${end.x-ux*10+uy*4},${end.y-uy*10-ux*4}`,fill:'none',stroke:color,'stroke-width':1.7}));else if(e.sign==='inh')g.append(dEl('circle',{cx:end.x-ux*6,cy:end.y-uy*6,r:6,fill:color}));else g.append(dEl('polygon',{points:triangle,fill:'white',stroke:color,'stroke-width':1.6}));
 G.segs.forEach((s,i)=>{const l=Math.hypot(s.x2-s.x1,s.y2-s.y1);if(l<18)return;const dx=(s.x2-s.x1)/l,dy=(s.y2-s.y1)/l;g.append(dEl('line',{x1:s.x1+dx*7,y1:s.y1+dy*7,x2:s.x2-dx*7,y2:s.y2-dy*7,stroke:'transparent','stroke-width':12,'pointer-events':'stroke','data-seg':i}));});
 if(!physical&&!e.synapse)e.synapse=desktopSyn(e);
 if(sel?.kind==='edge'&&sel.id===e.id)(e.pts||[]).forEach((p,k)=>{const h=dEl('circle',{cx:p.x,cy:p.y,r:4.5,fill:'white',stroke:'#CD34B5','stroke-width':2,class:'bend'});h.addEventListener('mousedown',ev=>{ev.stopPropagation();startBendDrag(ev,e,k);});g.append(h);});g.addEventListener('click',ev=>{ev.stopPropagation();if(suppressClick){suppressClick=false;return;}if(ev.altKey&&ev.target.tagName==='line'){addBend(e,+ev.target.dataset.seg);return;}selectEdge(e.id);});e.el=g;world.append(g);}
const desktopOriginalSelectEdge=selectEdge,desktopOriginalSelectNode=selectNode,desktopOriginalClearSel=clearSel;
function desktopEndpointNode(e,side){let n=nodeById(e[side]);for(const id of e[side+'Path']||[])n=n?.sub?.nodes.find(n=>n.id===id);return n;}
function desktopDisplayEdges(){
 const buckets=new Map(),display=[];
 for(const e of edges){delete e._uiBundle;delete e._uiPts;delete e._uiFromPort;delete e._uiToPort;const a=nodeById(e.from),b=nodeById(e.to);if(!a?.sub&&!b?.sub){display.push(e);continue;}const key=JSON.stringify([e.from,e.to,e.sign,e.kind,desktopSyn(e).gmax_uS===0]);if(!buckets.has(key))buckets.set(key,[]);buckets.get(key).push(e);}
 const bounds=nodes.map(n=>({n,g:desktopGeom(n)})),left=Math.min(...bounds.map(({n,g})=>n.x-g.w/2))-80,right=Math.max(...bounds.map(({n,g})=>n.x+g.w/2))+80;
 let lane=0;const ports=new Map();
 for(const members of buckets.values()){
  const ids=members.map(e=>e.id),e=members.find(e=>sel?.kind==='edge'&&sel.id===e.id)||members[0],a=nodeById(e.from),b=nodeById(e.to);for(const item of members)item._uiBundle=ids;
  const blocked=nodes.some(n=>n!==a&&n!==b&&Math.abs(n.x-a.x)<desktopGeom(n).w/2+10&&n.y>Math.min(a.y,b.y)&&n.y<Math.max(a.y,b.y));
  if(Math.abs(a.y-b.y)<10){e._uiFromPort={side:a.x<b.x?'right':'left',offset:.5};e._uiToPort={side:a.x<b.x?'left':'right',offset:.5};}
  else if(Math.abs(a.x-b.x)<10&&!blocked){e._uiFromPort={side:a.y<b.y?'bottom':'top',offset:.5};e._uiToPort={side:a.y<b.y?'top':'bottom',offset:.5};}
  else{const isLeft=(a.x+b.x)/2<(left+right)/2||e.sign==='inh',x=isLeft?left-lane*17:right+lane*17;lane++;const face=isLeft?'left':'right';e._uiFromPort={side:face,offset:.5};e._uiToPort={side:face,offset:.5};e._uiPts=[{x,y:a.y},{x,y:b.y}];}
  for(const side of['from','to']){const port=e[side==='from'?'_uiFromPort':'_uiToPort'],key=e[side]+':'+port.side;if(!ports.has(key))ports.set(key,[]);ports.get(key).push({e,side});}display.push(e);
 }
 for(const list of ports.values())list.forEach(({e,side},i)=>e[side==='from'?'_uiFromPort':'_uiToPort'].offset=(i+1)/(list.length+1));
 return display;
}
function redrawEdges(){
 for(const e of edges){e.el?.remove();e.el=null;}const display=desktopDisplayEdges(),all=edges;let hops;
 try{edges=display;hops=computeHops();}finally{edges=all;}
 for(const e of display){renderEdge(e,hops.get(e.id));if(e.el&&e._uiBundle?.length>1){const G=edgeVerts(e),p=pointAtFrac(G.segs,.52);e.el.append(dEl('text',{x:p.x+10,y:p.y-8,'font-family':schematicFont,'font-weight':700,'font-size':26,fill:'#17232d',stroke:'white','stroke-width':4,'paint-order':'stroke','pointer-events':'none'},'×'+e._uiBundle.length));}}
}
selectEdge=function(id){desktopOriginalSelectEdge(id);redrawEdges();applySelClasses();};
selectNode=function(id){desktopOriginalSelectNode(id);redrawEdges();};
clearSel=function(){desktopOriginalClearSel();redrawEdges();};
function desktopField(parent,label,value,callback,type='number'){const l=document.createElement('label');l.textContent=label;const input=document.createElement('input');input.type=type;if(value!==null&&value!==undefined)input.value=value;if(type==='number')input.step='any';let editing=false;input.oninput=()=>{if(!editing){snapshot();editing=true;}callback(type==='number'?(input.value===''?null:Number(input.value)):input.value);redrawEdges();persist();};input.onchange=()=>editing=false;parent.append(l,input);return input;}
function desktopRaw(parent,value){const d=document.createElement('details'),s=document.createElement('summary'),p=document.createElement('pre');s.textContent='Preserved source / extra fields';p.style.cssText='white-space:pre-wrap;overflow-wrap:anywhere;font-size:10px';p.textContent=JSON.stringify(value,null,2);d.append(s,p);parent.append(d);}
function showNodePanel(n){document.getElementById('pTitle').textContent=n.type;const panel=document.getElementById('pBody');panel.replaceChildren();desktopField(panel,'Name / label',n.label,v=>{n.label=v;n.el.remove();renderNode(n,true);renderTree();},'text');if(n.sub){const p=document.createElement('p');p.textContent='Double-click to enter. Boundary connections keep their child neuron IDs.';panel.append(p);desktopRaw(panel,n);return;}if(!n.model)n.model={kind:'unresolved'};const l=document.createElement('label');l.textContent='Neuron / physical model';const select=document.createElement('select');for(const value of new Set([n.model.kind,'graded','physical','unresolved'].filter(Boolean))){const o=document.createElement('option');o.value=value;o.textContent=value;select.append(o);}select.value=n.model.kind;select.onchange=()=>{snapshot();n.model={...desktopNodeModel(n.type),...n.model,kind:select.value};if(select.value==='graded')n.model={...desktopNodeModel('MN'),...n.model};showNodePanel(n);persist();};panel.append(l,select);if(n.model.kind==='graded')for(const[k,label]of[['capacitance_nF','Capacitance (nF)'],['conductance_uS','Membrane conductance (µS)'],['rest_mV','Resting potential (mV)'],['bias_nA','Bias current (nA)']])desktopField(panel,label,n.model[k],v=>n.model[k]=v);desktopRaw(panel,desktopClean(n));}
function showEdgePanel(e){document.getElementById('pTitle').textContent=e.kind==='physical'?'Physical map':'Synapse';const panel=document.getElementById('pBody');panel.replaceChildren();if(e._uiBundle?.length>1){const note=document.createElement('p');note.textContent=`This line displays ${e._uiBundle.length} individual synapses. Choose one to edit its own parameters.`;const choose=document.createElement('select');choose.style.width='100%';for(const id of e._uiBundle){const member=edgeById(id),a=desktopEndpointNode(member,'from'),b=desktopEndpointNode(member,'to'),o=document.createElement('option');o.value=id;o.textContent=`${a?.label} → ${b?.label} [${id}]`;choose.append(o);}choose.value=e.id;choose.onchange=()=>selectEdge(choose.value);panel.append(note,choose);}if(e.kind!=='physical'){if(!e.synapse)e.synapse=desktopSyn(e);for(const[k,label]of[['gmax_uS','Maximum conductance (µS)'],['reversal_mV','Reversal potential (mV)'],['threshold_mV','Presynaptic threshold (mV)'],['saturation_mV','Presynaptic saturation (mV)']])desktopField(panel,label,e.synapse[k],v=>{e.synapse[k]=v;e.gain=e.synapse.gmax_uS;const target=desktopEndpointNode(e,'to');if(k==='reversal_mV'&&e.synapse.reversal_mV!==null&&target?.model?.rest_mV!==undefined)e.sign=e.synapse.reversal_mV<target.model.rest_mV?'inh':'exc';});}else desktopField(panel,'Map / adapter parameters (JSON)',JSON.stringify(e.map||{}),v=>{try{e.map=JSON.parse(v);}catch(err){status('Invalid adapter JSON: '+err.message);}},'text');
 desktopField(panel,'Tuning tag',e.tag||'',v=>e.tag=v,'text');for(const side of['from','to']){const label=document.createElement('label');label.textContent=side==='from'?'Source port':'Destination port';const s=document.createElement('select');for(const face of['auto','left','right','top','bottom']){const o=document.createElement('option');o.value=face;o.textContent=face;s.append(o);}s.value=e[side+'Port']?.side||'auto';s.onchange=()=>{snapshot();e[side+'Port']=s.value==='auto'?undefined:{side:s.value,offset:.5};redrawEdges();persist();};panel.append(label,s);if(e[side+'Port'])desktopField(panel,'Position along side (0–1)',e[side+'Port'].offset,v=>e[side+'Port'].offset=Math.max(0,Math.min(1,v)));}
 const b=document.createElement('button');b.textContent='Remove bend points';b.onclick=()=>{snapshot();e.pts=[];redrawEdges();persist();};panel.append(b);desktopRaw(panel,desktopClean(e));}
function desktopStyleState(){const e=document.getElementById('dStyle');if(e)e.checked=desktopSchematic();}
function fitView(){
 const visible=nodes.filter(n=>!isHiddenNode(n));
 if(!visible.length)return;
 const points=[];
 for(const n of visible){
  const g=desktopGeom(n);
  points.push({x:n.x-g.w/2,y:n.y-g.h/2},{x:n.x+g.w/2,y:n.y+g.h/2});
  const label=g.shape==='spindle' ? n.el?.querySelector('text')?.getBBox() : null;
  if(label)points.push({x:label.x,y:label.y},{x:label.x+label.width,y:label.y+label.height});
 }
 for(const e of edges)if(e.el)points.push(...(edgeVerts(e)?.vs||[]));
 const x0=Math.min(...points.map(p=>p.x)),x1=Math.max(...points.map(p=>p.x));
 const y0=Math.min(...points.map(p=>p.y)),y1=Math.max(...points.map(p=>p.y));
 const rect=svg.getBoundingClientRect();
 view.k=Math.max(.01,Math.min((rect.width-80)/(x1-x0||1),(rect.height-80)/(y1-y0||1)));
 view.x=rect.width/2-(x0+x1)/2*view.k;view.y=rect.height/2-(y0+y1)/2*view.k;applyView();
}
const desktopOriginalStartDrag=startDrag;
startDrag=function(ev,id){if(!ev.shiftKey&&!ev.altKey)snapshot();desktopOriginalStartDrag(ev,id);};
const desktopOriginalTabs=renderTabs;
renderTabs=function(){desktopOriginalTabs();document.querySelectorAll('#tabs .tab').forEach((tab,i)=>{const close=tab.querySelector('.x');if(!close)return;const prior=close.onclick,m=models[i];close.onclick=ev=>{if(m.dirty&&!confirm('Close this tab without saving its edits?')){ev.stopPropagation();return;}if(desktopBridge&&m.desktopId)desktopBridge.closed(m.desktopId);prior(ev);};});};
window.desktopChanged=function(){if(desktopChangeTimer)clearTimeout(desktopChangeTimer);desktopChangeTimer=setTimeout(()=>{const m=desktopEnsureTab();m.data=modelSpec();m.dirty=JSON.stringify(m.data)!==m.saved;document.getElementById('desktopPath').textContent=(m.path||'Unsaved project')+(m.dirty?' • modified':'');if(desktopBridge)desktopBridge.changed(JSON.stringify({tab:m.desktopId,name:m.name,dirty:m.dirty,path:m.path||null}));},0);};
function desktopWorkspace(){models[activeTab].data=modelSpec();return models.map(m=>({tab:m.desktopId,name:m.name,dirty:m.dirty,document:m.data}));}
function desktopOpenDocument(payload){const data=typeof payload==='string'?JSON.parse(payload):payload;while(ctxStack.length)exitSub();models[activeTab].data=modelSpec();if(models.length===1&&!models[0].path&&!nodes.length&&!edges.length)models=[];models.push({name:data.document.title||data.path.split(/[\\/]/).pop(),desktopId:data.tab,path:data.path,data:data.document});activeTab=models.length-1;undoStack=[];redoStack=[];loadIntoCanvas(data.document,true);const m=desktopEnsureTab();m.saved=JSON.stringify(modelSpec());m.dirty=false;renderTabs();persist();if(data.document.editor_notice)status(data.document.editor_notice);}
function desktopSave(kind){if(!desktopBridge){status('Open the desktop app for native project Save.');return;}const m=desktopEnsureTab(),doc=kind==='subnetwork'?serialize():modelSpec();if(kind==='subnetwork'){doc.title=ctxStack.length?ctxStack.at(-1).hostNode.label:m.name;doc.interface={scope:'subnetwork copy',boundary_bindings:ctxStack.length?ctxStack.at(-1).edges.filter(e=>e.from===ctxStack.at(-1).hostNode.id||e.to===ctxStack.at(-1).hostNode.id).map(desktopClean):[]};}desktopBridge.save(JSON.stringify({tab:m.desktopId,name:(doc.title||m.name).replace(/[<>:"/\\|?*]/g,'_'),kind,document:doc}));}
function desktopBuild(){if(desktopBridge)desktopBridge.build(JSON.stringify(modelSpec()));}
function desktopNew(){while(ctxStack.length)exitSub();models[activeTab].data=modelSpec();models.push({name:'Untitled',desktopId:desktopUuid('tab'),data:{schema:'sns-connectome-project/1',nodes:[],edges:[],presentation:{style:'schematic'},clock:{dt_ms:2}}});activeTab=models.length-1;undoStack=[];redoStack=[];loadIntoCanvas(cur(),true);desktopEnsureTab().saved=JSON.stringify(modelSpec());renderTabs();persist();}
function desktopInitialize(){
 const style=document.createElement('label');style.style.fontSize='12px';const toggle=document.createElement('input');toggle.type='checkbox';toggle.id='dStyle';toggle.checked=desktopSchematic();toggle.onchange=()=>{snapshot();const meta=desktopMeta.get(nodes)||{};meta.presentation={...meta.presentation,style:toggle.checked?'schematic':'legacy'};desktopMeta.set(nodes,meta);loadIntoCanvas(serialize(),true);persist();};style.append(toggle,document.createTextNode(' Schematic style'));document.getElementById('topbar').append(style);
 document.getElementById('bSave').onclick=()=>desktopSave('save');document.getElementById('dSaveAs').onclick=()=>desktopSave('save_as');document.getElementById('dSubSave').onclick=()=>desktopSave('subnetwork');document.getElementById('dBuild').onclick=desktopBuild;document.getElementById('bLoad').onclick=()=>desktopBridge?.open();document.getElementById('dSvg').onclick=()=>{if(!desktopBridge)return;const exported=document.createElementNS(NS,'svg');const b=world.getBBox();exported.setAttribute('xmlns',NS);exported.setAttribute('viewBox',`${b.x-20} ${b.y-20} ${b.width+40} ${b.height+40}`);exported.append(world.cloneNode(true));exported.firstChild.removeAttribute('transform');exported.querySelectorAll('.bend').forEach(x=>x.remove());desktopBridge.export_svg(new XMLSerializer().serializeToString(exported));};
 const m=desktopEnsureTab();m.saved=JSON.stringify(modelSpec());if(typeof QWebChannel==='undefined'){status('Desktop bridge not available.');return;}
 new QWebChannel(qt.webChannelTransport,channel=>{desktopBridge=channel.objects.desktop;desktopBridge.opened.connect(desktopOpenDocument);desktopBridge.saved.connect(payload=>{const response=JSON.parse(payload);if(response.kind==='subnetwork'){status('Subnetwork copy saved: '+response.path);return;}desktopAcceptSaved(response);const m=models.find(m=>m.desktopId===response.tab);if(m){m.path=response.path;m.saved=JSON.stringify(m===models[activeTab]?modelSpec():m.data);m.dirty=false;m.name=response.document.title||response.path.split(/[\\/]/).pop();}renderTabs();persist();status('Saved '+response.path);});desktopBridge.report.connect(message=>{status(message);const panel=document.getElementById('pBody');const p=document.createElement('pre');p.style.cssText='white-space:pre-wrap;font-size:11px;overflow-wrap:anywhere';p.textContent=message;panel.replaceChildren(p);document.getElementById('pTitle').textContent='Build / file result';});desktopBridge.ready();});
}
