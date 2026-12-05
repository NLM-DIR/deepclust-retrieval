// Added to the maximum-score tree when neighborhood data are supplied.
const neighborhoodData=JSON.parse(document.getElementById('neighborhood-data').textContent);
const neighborhoodSelection=[];
const neighborhoodByProtein=new Map();
for(const [protein,records] of Object.entries(neighborhoodData.neighborhoods)){
 const slots=new Map();
 for(const record of records){
  const center=record.genes.find(g=>g.offset===0);
  for(const gene of record.genes){
   let groups=slots.get(gene.offset);if(!groups){groups=new Map();slots.set(gene.offset,groups)}
   const cogs=[...gene.cogs].sort(),key=JSON.stringify([gene.protein,cogs]);
   let group=groups.get(key);if(!group){group={protein:gene.protein,name:(neighborhoodData.protein_names||{})[gene.protein]||'',cogs,observations:[],directions:new Set()};groups.set(key,group)}
   group.observations.push({gene:gene.gene,assembly:gene.assembly,nucleotide:gene.nucleotide,position:gene.position,strand:gene.strand});
   group.directions.add(gene.strand===center.strand?1:-1);
  }
 }
 neighborhoodByProtein.set(protein,slots);
}
const neighborPanel=document.getElementById('selectedNeighborhoodPanel');
const neighborGrid=document.getElementById('selectedNeighborhoodGrid');
const neighborButton=document.getElementById('selectedNeighborhoods');
let neighborhoodTimer=null,neighborhoodHideTimer=null,neighborhoodActiveGroup=null;
const neighborhoodTip=document.getElementById('neighborhoodTooltip');
function clearNeighborhoodTip(){if(neighborhoodTimer!==null){clearTimeout(neighborhoodTimer);neighborhoodTimer=null}if(neighborhoodHideTimer===null)neighborhoodHideTimer=setTimeout(()=>{neighborhoodTip.style.display='none';neighborhoodHideTimer=null;neighborhoodActiveGroup=null},500)}
neighborhoodTip.addEventListener('pointerenter',()=>{if(neighborhoodHideTimer!==null){clearTimeout(neighborhoodHideTimer);neighborhoodHideTimer=null}});
neighborhoodTip.addEventListener('pointerleave',clearNeighborhoodTip);
function recordNeighborhoodPath(path){
 const already=new Set(neighborhoodSelection);
 for(const i of path)if(!already.has(i)){neighborhoodSelection.push(i);already.add(i)}
 neighborButton.disabled=!neighborhoodSelection.length;
 document.getElementById('openCobalt').disabled=neighborhoodSelection.length<2;
 document.getElementById('neighborhoodSelectionCount').textContent=neighborhoodSelection.length+' selected';
 if(neighborPanel.style.display!=='none')renderSelectedNeighborhoods();
}
function recordNeighborhoodSelection(i){recordNeighborhoodPath([i])}
function removeNeighborhoodSelection(i){const index=neighborhoodSelection.indexOf(i);if(index<0)return false;neighborhoodSelection.splice(index,1);neighborButton.disabled=!neighborhoodSelection.length;document.getElementById('openCobalt').disabled=neighborhoodSelection.length<2;document.getElementById('neighborhoodSelectionCount').textContent=neighborhoodSelection.length+' selected';if(neighborPanel.style.display!=='none'){if(neighborhoodSelection.length)renderSelectedNeighborhoods();else{neighborPanel.style.display='none';neighborButton.textContent='Show selected neighborhoods';neighborButton.setAttribute('aria-expanded','false');neighborGrid.replaceChildren()}}clearNeighborhoodTip();return true}
function renderSelectedNeighborhoods(){
 neighborGrid.replaceChildren();
 function heading(text){const e=document.createElement('div');e.className='selHeading';e.textContent=text;neighborGrid.append(e)}
 heading('Protein');for(let offset=-5;offset<=5;offset++)heading(offset===0?neighborhoodData.cog_id:(offset>0?'+':'')+offset);
 for(const i of neighborhoodSelection){
  const node=nodes[i],label=document.createElement('div');label.className='selLabel';label.textContent=node.id+' — '+(node.organism||'Organism unavailable');neighborGrid.append(label);
  const slots=neighborhoodByProtein.get(node.source_protein_id)||new Map();
  for(let offset=-5;offset<=5;offset++){
   const cell=document.createElement('div');cell.className='selCell';const groups=slots.get(offset);
   if(groups)for(const group of [...groups.values()].sort((a,b)=>a.protein.localeCompare(b.protein)||a.cogs.join(',').localeCompare(b.cogs.join(',')))){
    const box=document.createElement('div');box.className='selBox'+(offset===0?' center':'');
    for(const cog of (group.cogs.length?group.cogs:[''])){const seg=document.createElement('div');seg.className='selCog';seg.style.backgroundColor=cog?'hsl('+((parseInt(cog.replace(/\D/g,''),10)*137.508)%360)+',55%,38%)':'#aeb8bd';seg.textContent=cog?cog.replace(/^COG/,''):'—';box.append(seg)}
    if(group.directions.size===1){const arrow=document.createElement('span'),direction=[...group.directions][0];arrow.className='selDirection';arrow.textContent=direction===1?'▶':'◀';arrow.style[direction===1?'right':'left']='0';box.append(arrow)}
    box.addEventListener('pointermove',event=>{if(neighborhoodActiveGroup===group&&neighborhoodTip.style.display==='block'){if(neighborhoodHideTimer!==null){clearTimeout(neighborhoodHideTimer);neighborhoodHideTimer=null}return}clearNeighborhoodTip();const x=event.clientX,y=event.clientY;neighborhoodTimer=setTimeout(()=>{neighborhoodTimer=null;const tip=document.getElementById('neighborhoodTooltip'),examples=group.observations.slice(0,8).map(o=>o.gene+' — '+o.assembly+' / '+o.nucleotide+' '+o.position+' ('+o.strand+')');if(neighborhoodHideTimer!==null){clearTimeout(neighborhoodHideTimer);neighborhoodHideTimer=null}neighborhoodActiveGroup=group;const key=JSON.stringify([group.protein,group.cogs]),keepPosition=tip.style.display==='block'&&tip.dataset.tooltipKey===key;tip.dataset.tooltipKey=key;tip.textContent=group.cogs.length?group.protein+'\n'+group.cogs.map(c=>c+' '+(neighborhoodData.cog_names[c]||'')).join('\n')+'\n'+examples.join('\n'):(group.name||'Protein name unavailable');tip.style.display='block';if(keepPosition)return;tip.style.left=Math.max(0,Math.min(window.innerWidth-tip.offsetWidth-8,x+15))+'px';tip.style.top=Math.max(0,Math.min(window.innerHeight-tip.offsetHeight-8,y+15))+'px'},500)});
    box.addEventListener('pointerleave',clearNeighborhoodTip);
    box.addEventListener('click',()=>window.open('https://www.ncbi.nlm.nih.gov/ipg/'+encodeURIComponent(group.protein),'_blank','noopener,noreferrer'));
    cell.append(box);
   }
   neighborGrid.append(cell);
  }
 }
}
neighborButton.onclick=()=>{const show=neighborPanel.style.display==='none';neighborPanel.style.display=show?'block':'none';neighborButton.textContent=show?'Hide selected neighborhoods':'Show selected neighborhoods';neighborButton.setAttribute('aria-expanded',String(show));if(show)renderSelectedNeighborhoods();clearNeighborhoodTip()};
function clearNeighborhoodSelection(){neighborhoodSelection.length=0;document.getElementById('openCobalt').disabled=true;neighborGrid.replaceChildren();neighborPanel.style.display='none';neighborButton.textContent='Show selected neighborhoods';neighborButton.setAttribute('aria-expanded','false');neighborButton.disabled=true;document.getElementById('neighborhoodSelectionCount').textContent='0 selected';clearNeighborhoodTip()}
const clearTreeSelection=document.getElementById('clearPath').onclick;
document.getElementById('clearPath').onclick=()=>{subtreeEdges=[];clearTreeSelection();clearNeighborhoodSelection();selected=-1;search.value='';details.textContent='';lineage.replaceChildren();document.getElementById('pointTooltip').style.display='none';draw()};
function minimalTreeSubtree(edges,selectedNodes,count){
 if(selectedNodes.length<2)throw Error('Select at least two proteins.');
 const adjacency=Array.from({length:count},()=>[]);
 for(const [a,b] of edges){adjacency[a].push(b);adjacency[b].push(a)}
 const parent=new Int32Array(count);parent.fill(-2);const root=selectedNodes[0],queue=[root];parent[root]=-1;
 for(let q=0;q<queue.length;q++){const u=queue[q];for(const v of adjacency[u])if(parent[v]===-2){parent[v]=u;queue.push(v)}}
 const seen=new Set([root]),included=[];
 for(const target of selectedNodes){if(parent[target]===-2)throw Error('Selected proteins are not connected in this tree.');let u=target;while(!seen.has(u)){seen.add(u);included.push([parent[u],u]);u=parent[u]}}
 return {nodes:[...seen],edges:included};
}
document.getElementById('findPair').addEventListener('click',()=>{
 const status=document.getElementById('pathStatus'),box=document.getElementById('pathSteps');
 if(!scores||!treeEdges.length){status.textContent='Tree is still loading.';return}
 try{
  const terminals=[...neighborhoodSelection],result=minimalTreeSubtree(treeEdges,terminals,n);
  subtreeEdges=result.edges;pathNodes=result.nodes;chosen=terminals;box.replaceChildren();
  status.textContent=`${terminals.length} selected proteins; minimal subtree: ${result.nodes.length} proteins and ${result.edges.length} links in the displayed tree.`;
  for(const i of result.nodes){const button=document.createElement('button');button.textContent=nodes[i].id+' — '+(nodes[i].organism||'Organism unavailable');button.onclick=()=>select(i);box.appendChild(button)}
  recordNeighborhoodPath(result.nodes);draw();
 }catch(error){status.textContent=error.message}
});
neighborPanel.addEventListener('scroll',clearNeighborhoodTip,{passive:true});
function syncBesthitLayout(){const sideHidden=document.querySelector('main aside').style.display==='none',wrap=document.getElementById('plotWrap'),enlarged=document.getElementById('toggleViewSize').getAttribute('aria-pressed')==='true';document.querySelector('main').style.gridTemplateColumns=enlarged?(parseFloat(wrap.style.width)+26)+'px'+(sideHidden?'':' 390px'):(sideHidden?'minmax(0,1fr)':'')}
document.getElementById('toggleBesthitSide').onclick=()=>{const side=document.querySelector('main aside'),show=side.style.display==='none';side.style.display=show?'':'none';const button=document.getElementById('toggleBesthitSide');button.textContent=show?'Hide tree details':'Show tree details';button.setAttribute('aria-expanded',String(show));syncBesthitLayout();sizeCanvas();requestAnimationFrame(sizeCanvas)};

const taxonPaletteCache=new Map();
function labColor(r,g,b){const f=v=>{v/=255;return v<=0.04045?v/12.92:Math.pow((v+0.055)/1.055,2.4)},R=f(r),G=f(g),B=f(b),x=(0.4124564*R+0.3575761*G+0.1804375*B)/0.95047,y=0.2126729*R+0.7151522*G+0.072175*B,z=(0.0193339*R+0.119192*G+0.9503041*B)/1.08883,q=v=>v>0.008856?Math.cbrt(v):7.787*v+16/116;return [116*q(y)-16,500*(q(x)-q(y)),200*(q(y)-q(z))]}
function distinctTaxonColors(count){if(!count)return [];if(taxonPaletteCache.has(count))return taxonPaletteCache.get(count);const seedColors=['#0052a5','#c6222d','#8b2eb2','#dc6a00','#007b4c','#d62c93','#5e3b28','#008f9c'].slice(0,count),seedLabs=seedColors.map(h=>labColor(parseInt(h.slice(1,3),16),parseInt(h.slice(3,5),16),parseInt(h.slice(5,7),16))),gray=labColor(136,136,136),distance=(a,b)=>(a[0]-b[0])**2+(a[1]-b[1])**2+(a[2]-b[2])**2,candidates=[];for(let r=0;r<=255;r+=17)for(let g=0;g<=255;g+=17)for(let b=0;b<=255;b+=17){const lab=labColor(r,g,b);if(lab[0]<27||lab[0]>78||Math.hypot(lab[1],lab[2])<20)continue;candidates.push({lab,color:'#'+[r,g,b].map(x=>x.toString(16).padStart(2,'0')).join(''),nearest:Math.min(distance(lab,gray),...seedLabs.map(seed=>distance(lab,seed)))})}const colors=[...seedColors];while(colors.length<count&&candidates.length){let best=0;for(let i=1;i<candidates.length;i++)if(candidates[i].nearest>candidates[best].nearest)best=i;const chosen=candidates.splice(best,1)[0];colors.push(chosen.color);for(const c of candidates)c.nearest=Math.min(c.nearest,distance(c.lab,chosen.lab))}if(colors.length<count)throw Error('Not enough distinct taxonomy colors');taxonPaletteCache.set(count,colors);return colors}
