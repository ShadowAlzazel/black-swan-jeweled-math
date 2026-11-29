// Execute the actual offline lab JavaScript in a minimal DOM fixture.
// This tests controls and calculations, not CSS layout or browser rendering.
const fs=require('fs'),path=require('path'),vm=require('vm'),assert=require('assert');
const root=path.resolve(__dirname,'../..'),ids=new Map();
class Element{
 constructor(tag='div'){this.tagName=tag;this.children=[];this.attributes={};this.textContent='';this.value='';this.checked=false;}
 set id(v){this._id=v;ids.set(v,this)}get id(){return this._id}
 setAttribute(k,v){this.attributes[k]=String(v);if(k==='id')this.id=v}
 append(...items){this.children.push(...items)}replaceChildren(...items){this.children=items;this.textContent=''}
 addEventListener(){}
}
const html=fs.readFileSync(path.join(root,'web/09_spectral_crystal_lab.html'),'utf8');
for(const match of html.matchAll(/\bid="([^"]+)"/g)){let e=new Element();e.id=match[1]}
for(const[id,value]of Object.entries({degree:'2',sampler:'regular',budget:'12',view:'25',ringPattern:'clustered',aliasSampler:'regular',eta:'1.2',lag:'1'}))ids.get(id).value=value;
ids.get('relief').checked=true;
const document={getElementById:id=>ids.get(id),createElementNS:(_ns,tag)=>new Element(tag)};
const context=vm.createContext({document,console,Math,Array,Number,Object,JSON});
vm.runInContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],context);
const execute=s=>vm.runInContext(s,context),read=id=>ids.get(id).textContent;
const num=id=>Number(read(id).replaceAll(',','').split(' ')[0]);
function finiteTree(e){for(const[k,v]of Object.entries(e.attributes??{}))assert(!/NaN|Infinity/.test(v),`${k}: ${v}`);for(const c of e.children??[])finiteTree(c)}
const cases=[];
for(const degree of [2,6,12,24])for(const method of ['regular','fibonacci','random','adaptive'])for(const n of [12,40,200]){
 ids.get('degree').value=String(degree);ids.get('sampler').value=method;ids.get('budget').value=String(n);execute('crystal()');
 for(const id of ['sampleSD','holdoutSD','fitRadius'])assert(Number.isFinite(num(id))&&num(id)>0,`${id}/${degree}/${method}/${n}`);
 finiteTree(ids.get('crystal'));cases.push({degree,method,n});
}
const before=['sampleSD','holdoutSD','fitRadius'].map(read);ids.get('view').value='-137';ids.get('relief').checked=false;execute('crystal()');assert.deepEqual(['sampleSD','holdoutSD','fitRadius'].map(read),before);
for(const[pattern,expected]of [['clustered',8],['alternating',48]]){
 ids.get('ringPattern').value=pattern;const r=execute('ring()');assert.equal(r.energy,expected);assert(Math.abs(r.sd-Math.sqrt(12/11))<1e-12);
 assert(Math.abs(r.power.reduce((s,p)=>s+p,0)-1)<1e-12);
 const energy=r.power.reduce((s,p,k)=>s+12*4*Math.sin(Math.PI*k/12)**2*p,0);assert(Math.abs(energy-expected)<1e-10);
}
ids.get('aliasSampler').value='regular';assert(execute('alias()')<1e-12);
for(const method of ['golden','random']){ids.get('aliasSampler').value=method;assert(execute('alias()')>.5);finiteTree(ids.get('alias'))}
for(const eta of ['0.4','0.8','1.2','1.6'])for(const lag of ['1','4','16']){
 ids.get('eta').value=eta;ids.get('lag').value=lag;const r=execute('delay()');assert(r.current.every(Number.isFinite)&&r.delayed.every(Number.isFinite));finiteTree(ids.get('delay'));
}
const current=execute('simulate(1.2,0)'),delayed=execute('simulate(1.2,1)');assert(Math.abs(current.at(-1))<1e-40);assert(Math.max(...delayed.map(Math.abs))>100);
const examplePayload=JSON.parse(execute('JSON.stringify(DATA)'));
const source=JSON.parse(fs.readFileSync(path.join(__dirname,'crystal_results.json'),'utf8'));
assert.equal(examplePayload.cases.length,48);
for(const c of examplePayload.cases){const e=source.sphere_examples.find(e=>e.degree===c.degree),method={regular:'latitude_longitude',fibonacci:'fibonacci',random:'random',adaptive:'adaptive_observed'}[c.method],row=e.cases.find(r=>r.n===c.n&&r.method===method);assert.equal(c.sample_sd,row.sample_sd);assert.equal(c.holdout_sd,row.holdout_sd);assert.equal(c.radius,row.fitted_radius);assert.equal(c.points.length,c.n);}
const report={method:'Execution of the actual inline JavaScript in a minimal Node DOM fixture',crystal_control_cases:cases.length,all_coordinates_and_metrics_finite:true,rotation_and_relief_preserve_metrics:true,ring_equal_variance_and_different_energies:true,DFT_Parseval_and_Laplacian_identity:true,exact_regular_alias_blind_spot:true,delay_control_cases:12,embedded_metrics_match_recorded_cases:true,browser_rendered:false,limitation:'Chromium executable unavailable in this workspace; CSS layout and browser rendering were not verified.'};
fs.writeFileSync(path.join(__dirname,'web_checks.json'),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report));
