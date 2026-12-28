// Exercise the live SVG generation in memory, without opening an editor.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const read = name => fs.readFileSync(path.resolve(__dirname, '..', name), 'utf8');
const browser = read('../spinal/connectome_block_editor.html');
const desktop = read('desktop_editor.js');
const section = (source, first, next) => {
  const start = source.indexOf(first), stop = source.indexOf(next, start);
  assert(start >= 0 && stop > start);
  return source.slice(start, stop);
};
class Element {
  constructor(tag) { this.tag = tag; this.children = []; this.dataset = {}; }
  setAttribute(key, value) { this[key] = String(value); }
  append(...nodes) { this.children.push(...nodes); }
  appendChild(node) { this.append(node); }
  addEventListener() {}
}
const near = (a, b) => assert(Math.abs(a - b) < 1e-6, a + ' differs from ' + b);
function renderer(isDesktop) {
  const nodes = [{id:'p', type:'PF', x:0, y:0}, {id:'m', type:'MN', x:0, y:0}];
  const sandbox = vm.createContext({
    nodes, nodeById: id => nodes.find(n => n.id === id), isHiddenNode: () => false,
    TYPES: {PF:{shape:'rect'}, MN:{shape:'circle'}, MUSCLE:{shape:'ellipse'}},
    document: {createElementNS: (_, tag) => new Element(tag)},
    world:new Element('g'), NS:'svg', sel:null,
  });
  vm.runInContext(section(browser,'function nodeRadius()', 'function renderNode(') +
                  section(browser,'const HOP_R =', 'function redrawEdges()'), sandbox);
  if (isDesktop) {
    vm.runInContext(section(desktop,'const desktopMeta=', 'function desktopEnsureTab(') +
                    section(desktop,'function desktopSchematic()', 'const schematicFont') +
                    section(desktop,'function desktopPath(', 'const desktopOriginalSelectEdge'), sandbox);
  }
  return (x, y, target = {}, options = {}) => {
    Object.assign(nodes[0], {x,y});
    nodes[1] = {id:'m',type:'MN',x:0,y:0,...target};
    const edge = {from:'p',to:'m',id:'s',gain:0.5,sign:'exc',pts:[],...options};
    const saved = JSON.stringify(edge.pts);
    sandbox.renderEdge(edge);
    assert.equal(JSON.stringify(edge.pts),saved);
    return edge.el.children;
  };
}
function terminal(elements) {
  const polygons = elements.filter(v => v.tag === 'polygon');
  assert.equal(polygons.length, 1, 'extra direction arrow on an excitatory terminal');
  assert.match(polygons[0].fill, /^(white|#fff)$/);
  const [[tx,ty],[ax,ay],[bx,by]] = polygons[0].points.split(' ').map(p=>p.split(',').map(Number));
  const x=(ax+bx)/2, y=(ay+by)/2;
  const triangle = {x,y,tx,ty,dx:bx-ax,dy:by-ay};
  assert(Object.values(triangle).every(Number.isFinite));
  assert(Math.hypot(triangle.dx,triangle.dy)>0);
  return triangle;
}
const app = renderer(true);
for (const side of [-1,1]) {
  for (const vertical of [false,true]) {
    const x=vertical?30:side*330, y=vertical?side*250:30;
    const t=terminal(app(x,y));
    near(vertical?t.y:t.x, side*(vertical?27:65));
    near(vertical?t.dy:t.dx,0);
    assert(side*(vertical?t.ty-t.y:t.tx-t.x)>0,'apex must be on the wire side');
    near((t.tx-t.x)*(y-t.y)-(t.ty-t.y)*(x-t.x),0);
  }
}
const port=terminal(app(-300,-160,{}, {pts:[{x:-200,y:-20}],toPort:{side:'left',offset:0.5}}));
near(port.x,-65); near(port.y,0); near(port.dx,0);
const corner=terminal(app(-650,-270));
near(Math.hypot(corner.x+53,corner.y+15),12);
near(corner.dx*(corner.x+53)+corner.dy*(corner.y+15),0);
const oval=terminal(app(-360,100,{view:{shape:'ellipse',width:100,height:60}}));
near((oval.x/50)**2+(oval.y/30)**2,1);
near(oval.dx*oval.x/2500+oval.dy*oval.y/900,0);
const tiny=terminal(app(-300,0,{}, {pts:[{x:-68,y:0}]}));
assert(tiny.tx>=-68 && tiny.tx<-65);
assert(app(-200,0,{}, {sign:'inh'}).some(v=>v.tag==='circle' && v.r==='6'));
assert(app(-200,0,{type:'MUSCLE'}).some(v=>v.tag==='polyline'));
const web = renderer(false);
const round=terminal(web(210,-70));
near(Math.hypot(round.x,round.y),18);
near(round.dx*round.x+round.dy*round.y,0);
assert(Math.hypot(round.tx,round.ty)>18);
const box=terminal(web(-300,50,{type:'PF'}));
near(box.x,-26); near(box.dx,0); assert(box.tx<-26);
console.log('PASS: desktop and browser SVG terminals face the target on straight, oblique, short, and routed wires.');
