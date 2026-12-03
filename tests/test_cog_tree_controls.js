// Run with: node tests/test_cog_tree_controls.js
// Execute the generated pages against a lightweight DOM and check selection controls.
const assert = require('assert');
const fs = require('fs');
const vm = require('vm');

function page(path, fastme) {
  const html = fs.readFileSync(path, 'utf8');
  const markup = html.split('<script id=')[0];
  const ids = new Set([...markup.matchAll(/\bid="([^"]+)"/g)].map(m => m[1]));
  for(const id of ['data','node-data','coordinate-data','neighborhood-data','distance-meta','layout-meta','score-data','significance-data']) ids.add(id);
  const data = id => (html.match(new RegExp('<script id="'+id+'" type="application/json">(.*?)</script>', 's')) || [,''])[1];
  let script = html.split('<script>').pop().split('</script>')[0];
  if (!fastme) script = script.replace('}init();', '}'); // The network uses an asynchronous decompressor.
  const context2d = new Proxy({measureText:s=>({width:s.length*4}),setTransform(){}},{get:(o,p)=>p in o?o[p]:(()=>{}),set:(o,p,v)=>(o[p]=v,true)});
  const els = {}, submissions = [], opened = [];
  function make(id) {
    return {id, value:id==='rank'||id==='taxRank'?'domain':id==='mode'?'gray':id==='taxDisplayMode'?'fade':id==='taxSort'?'count':'',
      clientWidth:900,clientHeight:700,width:360,height:240,
      style:(id==='treeSidePanel'||id==='selectedNeighborhoodPanel')?{display:'none'}:{},
      children:[],events:{},dataset:{},classList:{toggle(){},remove(){},add(){}},
      get options(){return this.children},get selectedOptions(){return this.children.filter(x=>x.selected)},
      getContext:()=>context2d,append(...x){for(const e of x){const old=this.children.indexOf(e);if(old>=0)this.children.splice(old,1);this.children.push(e)}},
      replaceChildren(...x){this.children=x},addEventListener(k,f){this.events[k]=f},
      querySelectorAll(){return []},getBoundingClientRect:()=>({width:900,height:700,left:0,top:0}),
      setAttribute(k,v){this[k]=v},getAttribute(k){return this[k]},remove(){},
      submit(){submissions.push(this)},scrollLeft:0,scrollTop:0,
      click(){if(this.onclick)this.onclick();if(this.events.click)this.events.click()}};
  }
  function elem(id) {
    if (!els[id]) {els[id]=make(id);if(id==='data'||id.endsWith('-data')||id==='distance-meta'||id==='layout-meta')els[id].textContent=data(id)}
    return els[id];
  }
  const doc={getElementById(id){if(!ids.has(id))throw Error('Missing element '+id);return elem(id)},
    createElement:()=>make(Symbol()),createTextNode:t=>({textContent:t}),
    querySelector:selector=>elem(selector),querySelectorAll:()=>[],body:{append(){}}};
  const timers=[];
  const env={document:doc,window:{devicePixelRatio:1,addEventListener(){},innerWidth:1500,innerHeight:800,open(...args){opened.push(args)}},
    innerWidth:1500,innerHeight:800,console,Map,Set,Math,JSON,Symbol,URLSearchParams,parseInt,encodeURIComponent,
    setTimeout:f=>{timers.push(f);return timers.length},clearTimeout(){},requestAnimationFrame:f=>f()};
  vm.runInNewContext(script,env,{timeout:30000});
  return {env,elem,submissions,opened,timers,run:source=>vm.runInNewContext(source,env,{timeout:30000})};
}

{
  const p=page('figures/cog1061/cog1061_domain_fastme_tree.html',true),e=p.elem;
  p.run('choose(leaves[5]);choose(leaves[5]);globalThis.selectionSize=selected.size;globalThis.testIds=[nodes[leaves[5]].id,nodes[leaves[1]].id]');
  assert.equal(p.env.selectionSize,1,'Repeated selection must not deselect or duplicate');
  e('search').value=p.env.testIds[1];e('find').click();assert.equal(p.run('selected.size'),2);
  e('cobalt').click();assert.equal(p.submissions.length,1);
  e('selectedList').children[0].children[0].click();assert.equal(p.run('selected.size'),1);
  e('selectedNeighborhoods').click();assert.equal(e('selectedNeighborhoodPanel').style.display,'block');
  e('selectedNeighborhoods').click();assert.equal(e('selectedNeighborhoodPanel').style.display,'none');
  e('accessionList').value=[p.env.testIds[0],p.env.testIds[0],p.env.testIds[1]].join('\n');e('markAccessions').click();
  assert.equal(p.run('selected.size'),2);assert.equal(p.run('cobaltAccessions.length'),2,'COBALT inputs should be deduplicated');
  e('nextAccession').click();assert.equal(p.run('accessionNavigationIndex'),1);
  e('previousAccession').click();assert.equal(p.run('accessionNavigationIndex'),0);
  e('listCobalt').click();assert.equal(p.submissions.length,2);
  e('clear').click();e('clear').click();assert.equal(p.run('selected.size'),0);assert.equal(p.run('accessionNavigation.length'),0);
  assert.equal(e('accessionList').value,'');assert(e('previousAccession').disabled&&e('nextAccession').disabled&&e('listCobalt').disabled);
  e('toggleSidePanel').click();assert.equal(e('treeSidePanel').style.display,'');e('toggleSidePanel').click();assert.equal(e('treeSidePanel').style.display,'none');
  e('none').click();assert.equal(p.run('selectedTaxa.size'),0);e('all').click();assert(p.run('selectedTaxa.size')>0);
  e('rank').value='family';e('rank').onchange();e('sort').value='name';e('sort').onchange();e('mode').value='hide';e('mode').onchange();
  e('zoomIn').click();assert(p.run('zoom')>1);e('zoomOut').click();assert.equal(p.run('zoom'),1);e('reset').click();assert.equal(p.run('zoom'),1);
  e('size').click();assert.equal(e('size').textContent,'1× view');e('size').click();assert.equal(e('size').textContent,'2× view');
  console.log('FastME controls: repeated selection, list, navigation, COBALT, clear, panels, taxa, zoom and size passed');
}
{
  const p=page('figures/cog1061/cog1061_domain_maximum_score_tree.html',false),e=p.elem;
  p.run('scores=new Uint16Array(1);select=i=>{selected=i};draw=()=>{};bestPath=(a,b)=>({nodes:[a,9,b],distance:1});showPath=r=>{pathNodes=r.nodes};choose(5);choose(5);choose(7);globalThis.ids=[nodes[5].id,nodes[7].id]');
  assert.equal(p.run('neighborhoodSelection.length'),2,'Repeated graph selection must be idempotent');assert.equal(p.run('pathNodes.length'),0,'Clicking nodes must not find a path');
  e('selectedNeighborhoods').click();assert.equal(e('selectedNeighborhoodPanel').style.display,'block');
  const box=e('selectedNeighborhoodGrid').children.slice(13).flatMap(cell=>cell.children).find(x=>x.events&&x.events.click);
  assert(box,'Expected a neighboring protein box');box.events.click();assert(p.opened[0][0].startsWith('https://www.ncbi.nlm.nih.gov/ipg/'));
  e('selectedNeighborhoods').click();assert.equal(e('selectedNeighborhoodPanel').style.display,'none');
  e('protein1').value=p.env.ids[0];e('protein2').value=p.env.ids[1];e('findPair').click();assert.equal(p.timers.length,1);p.timers.shift()();
  assert.deepEqual(Array.from(p.run('pathNodes')),[5,9,7]);assert(p.run('pathNodes.every(i=>neighborhoodSelection.includes(i))'));
  e('openCobalt').click();assert(p.opened[p.opened.length-1][0].startsWith('https://www.ncbi.nlm.nih.gov/tools/cobalt/'));
  e('clearPath').click();e('clearPath').click();assert.equal(p.run('neighborhoodSelection.length'),0);assert.equal(p.run('pathNodes.length'),0);assert.equal(p.run('selected'),-1);
  assert.equal(e('protein1').value,'');assert.equal(e('protein2').value,'');assert(e('selectedNeighborhoods').disabled);
  e('search').value=p.env.ids[0];e('find').click();assert.equal(p.run('neighborhoodSelection.length'),1);
  e('protein1').value='not-an-accession';e('protein2').value=p.env.ids[1];e('findPair').click();assert.equal(e('pathStatus').textContent,'Enter two valid protein accessions.');
  e('protein1').value=p.env.ids[0];e('protein2').value=p.env.ids[1];e('findPair').click();assert.equal(p.timers.length,1);e('clearPath').click();p.timers.shift()();assert.equal(p.run('neighborhoodSelection.length'),0,'Clear must cancel a pending path');
  p.run('configureTaxa()');e('clearTaxFilter').click();assert.equal(e('taxFilter').selectedOptions.length,0);e('selectAllTaxa').click();assert.equal(e('taxFilter').selectedOptions.length,e('taxFilter').options.length);e('clearTax').click();
  e('toggleBesthitSide').click();assert.equal(e('main aside').style.display,'none');
  e('toggleViewSize').click();assert.equal(e('toggleViewSize').textContent,'1× view');assert(!e('main').style.gridTemplateColumns.includes('390px'));
  e('toggleBesthitSide').click();assert.equal(e('main aside').style.display,'');assert(e('main').style.gridTemplateColumns.includes('390px'));
  e('toggleViewSize').click();assert.equal(e('toggleViewSize').textContent,'2× view');e('resetView').click();assert.equal(p.run('zoom'),1);
  console.log('Best-hit controls: repeated selection, path, IPG, COBALT, clear, taxa, panels, reset and size passed');
}
