// Functional execution of the delivered page. This is not browser rendering.
const fs=require('fs'),path=require('path'),vm=require('vm'),assert=require('assert');
const root=path.resolve(__dirname,'../..'),ids=new Map();
class Element{
 constructor(tag='div'){this.tagName=tag;this.children=[];this.attributes={};this.textContent='';this.value='';}
 set id(v){this._id=v;ids.set(v,this)}get id(){return this._id}
 setAttribute(k,v){this.attributes[k]=String(v);if(k==='id')this.id=v}
 getAttribute(k){return Object.hasOwn(this.attributes,k)?this.attributes[k]:null}
 append(...items){this.children.push(...items)}replaceChildren(...items){this.children=items;this.textContent=''}
 addEventListener(){}
}
const html=fs.readFileSync(path.join(root,'web/10_boundaries_shadows_lab.html'),'utf8');
for(const match of html.matchAll(/\bid="([^"]+)"/g)){const e=new Element();e.id=match[1]}
for(const[id,value]of Object.entries({order:'row_major',step:'0',group:'12',size:'2',mask:'0',left:'A',right:'0'}))ids.get(id).value=value;
const document={getElementById:id=>ids.get(id),createElementNS:(_ns,tag)=>new Element(tag)};
const context=vm.createContext({document,console,Math,Array,Number,Object,JSON,Set,BigInt});
vm.runInContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],context);
const execute=s=>vm.runInContext(s,context),get=id=>ids.get(id).textContent;
function finiteTree(node){for(const[k,v]of Object.entries(node.attributes??{}))assert(!/NaN|Infinity/.test(v),`${k}: ${v}`);for(const child of node.children??[])finiteTree(child)}
const payload=JSON.parse(execute('JSON.stringify(DATA)'));
const boundarySource=JSON.parse(fs.readFileSync(path.join(__dirname,'boundary_results.json'))).example;
let prefixes=0;
for(const[name,run]of Object.entries(payload.boundary.runs)){
 ids.get('order').value=name;
 const original=boundarySource.runs.find(r=>r.order_name===name);
 assert.equal(run.count,original.count_decimal);
 assert.equal(run.status,original.status);
 assert.equal(run.trace[0].step,0);
 for(const row of run.trace){
  ids.get('step').value=String(row.step);const displayed=execute('boundary()');
  assert.equal(displayed.states,row.states);assert.equal(get('width'),String(row.frontier.length));
  assert.equal(BigInt(get('potential')),2n**BigInt(row.frontier.length));
  assert(row.states<=2**row.frontier.length);
  finiteTree(ids.get('graph'));finiteTree(ids.get('trace'));prefixes++;
 }
 if(run.status==='UNKNOWN'){
  assert.equal(run.count,null);assert(run.cap_step>run.trace.at(-1).step);
  assert(get('countNote').includes('UNKNOWN')||get('countNote').includes('interrupted'));
 }
}
const shadowSource=JSON.parse(fs.readFileSync(path.join(__dirname,'shadow_results.json')));
let cells=0;
for(const group of payload.censuses){
 ids.get('group').value=String(group.N);execute('census()');
 const original=shadowSource.censuses.find(c=>c.N===group.N);
 assert.equal(group.cells.length,original.potential_pairs);
 assert.equal(group.realized,original.realized_pairs);
 for(const cell of group.cells){
  const selected=execute(`selectCell(${cell.size},${cell.shadow_mask})`),source=original.cells.find(c=>c.size===cell.size&&c.shadow_mask===cell.shadow_mask);
  assert.equal(selected.status,source.status);assert.equal(selected.realizations,source.realizations);
  assert.deepEqual(JSON.parse(JSON.stringify(selected.representative_A)),source.representative_A);
  if(cell.status==='realized')assert.equal(cell.representative_A.length,cell.size);
  finiteTree(ids.get('census'));cells++;
 }
}
const products=[];
for(const left of ['A','B'])for(const right of ['0','1']){
 ids.get('left').value=left;ids.get('right').value=right;
 const result=execute('collision()'),expected=(left==='A'&&right==='0')||(left==='B'&&right==='1')?1:0;
 assert.equal(result,expected);products.push(result);
}
assert.deepEqual(products,[1,0,0,1]);
const report={method:'Actual inline page JavaScript executed in a minimal Node DOM fixture',boundary_prefixes:prefixes,shadow_cells:cells,exact_gluing_products:products,finite_SVG_coordinates:true,recorded_source_consistency:true,capped_partial_tables_excluded:true,large_counts_preserved_as_decimal_strings:true,browser_rendered:false,limitation:'CSS layout and real browser rendering were not verified; no working browser executable is available in this environment.'};
fs.writeFileSync(path.join(__dirname,'web_checks.json'),JSON.stringify(report,null,2)+'\n');
console.log(JSON.stringify(report));
