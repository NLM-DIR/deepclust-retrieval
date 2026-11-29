#!/usr/bin/env python3
"""Make an interactive tree from its SVG positions and recorded edges."""
import argparse, base64, csv, gzip, json, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
for name in ('proteins','edges','svg','significance','template','heatmap-template','output'):
    p.add_argument('--'+name, type=Path, required=True)
p.add_argument('--node-kind', choices=['proteins','domain entries'], default='proteins')
p.add_argument('--domain-fasta', type=Path, help='Domain sequences for COBALT export, in node order')
p.add_argument('--link-stability', type=Path, help='Per-link recurrence table to display on hover')
p.add_argument('--pair-list', type=Path, help='TSV of archaeal and bacterial tree pairs to navigate')
p.add_argument('--score-min', type=float, default=37)
p.add_argument('--score-max', type=float, default=2310)
p.add_argument('--overwrite', action='store_true')
a=p.parse_args()
if a.output.exists() and not a.overwrite: raise FileExistsError(a.output)
if a.score_min>=a.score_max: raise ValueError('score-min must be less than score-max')
if a.node_kind=='domain entries' and a.domain_fasta is None: raise ValueError('domain entries require --domain-fasta for COBALT export')
nodes=json.loads(a.proteins.read_text()); n=len(nodes); ids={v['id']:i for i,v in enumerate(nodes)}
if len(ids)!=n: raise ValueError('Duplicate protein IDs')
group=next(x for x in ET.parse(a.svg).getroot().iter() if x.get('id')=='PathCollection_1')
uses=group.findall('.//{http://www.w3.org/2000/svg}use')
if len(uses)!=n: raise ValueError('SVG protein count mismatch')
coords=[[float(x.get('x')),-float(x.get('y'))] for x in uses]
source=np.memmap(a.significance, dtype='<f4', mode='r')
if len(source)!=n*(n-1)//2: raise ValueError('Significance size mismatch')
scores=np.zeros((n,n),dtype='<u2'); sig=np.full(len(source),-np.inf,dtype='<f4'); parent=list(range(n))
def root(i):
    while parent[i]!=i:
        parent[i]=parent[parent[i]]; i=parent[i]
    return i
count=0
for row in csv.DictReader(a.edges.open(),delimiter='\t'):
    i,j=ids[row['protein_a']],ids[row['protein_b']]; x,y=root(i),root(j)
    if x==y: raise ValueError('Repeated or cyclic edge')
    parent[x]=y
    scores[i,j]=int(row['a_to_b_bits']); scores[j,i]=int(row['b_to_a_bits'])
    if (int(scores[i,j])+int(scores[j,i]))/2<a.score_min: raise ValueError('Tree edge below path threshold')
    u,v=sorted((i,j)); k=n*u-u*(u+1)//2+v-u-1
    if source[k]==-np.inf or np.isnan(source[k]): raise ValueError('Tree edge has no significance')
    sig[k]=source[k]; count+=1
if count!=n-1 or len({root(i) for i in range(n)})!=1: raise ValueError('Edges do not form one tree')
def packed(b): return base64.b64encode(gzip.compress(b,compresslevel=6,mtime=0)).decode('ascii')
def replace_once(s,old,new):
    if s.count(old)!=1: raise ValueError('Expected exactly one occurrence: '+old[:100])
    return s.replace(old,new)
t=a.template.read_text(); h=a.heatmap_template.read_text(); begin=h.index('function edgeDistance('); end=h.index('function queuePath(',begin)
markers={'__DISTANCE_META__':json.dumps({'score_min':a.score_min,'score_max':a.score_max}),'__LAYOUT_META__':json.dumps({'method':'maximum-score tree'}),'__NODE_DATA__':json.dumps(nodes,ensure_ascii=True,separators=(',',':')).replace('</','<\\/'),'__COORDINATE_DATA__':json.dumps(coords,separators=(',',':')),'__SCORE_DATA__':packed(scores.tobytes()),'__SIGNIFICANCE_DATA__':packed(sig.tobytes()),'__PATH_FUNCTIONS__':h[begin:end]}
for key,value in markers.items(): t=replace_once(t,key,value)
t=t.replace('COG1061 observed-similarity network','COG1061 maximum-score tree').replace('COG1061 direct similarity network','COG1061 maximum-score tree').replace('observed MMseqs2 links · taxonomy colors','2,939 tree links · taxonomy colors')
t=replace_once(t,'<option value="domain">Domain</option>','<option value="domain" selected>Domain</option>')
t=replace_once(t,'<option value="phylum" selected>Phylum</option>','<option value="phylum">Phylum</option>')
t=replace_once(t,'color:`hsl(${Math.round(i*137.508)%360},70%,${i%2?40:50}%)`','color:colorRank===\'domain\'&&t.name===\'Archaea\'?\'#914bb4\':colorRank===\'domain\'&&t.name===\'Bacteria\'?\'#16867e\':`hsl(${Math.round(i*137.508)%360},70%,${i%2?40:50}%)`')
t=replace_once(t,'value="0.01" style="width:85px"','value="10" style="width:85px"')
t=replace_once(t,'step="1" value="2" style="width:250px"','step="1" value="-1" style="width:250px"')
t=replace_once(t,'thresholdExponent=2,graphEdges=0','thresholdExponent=-1,graphEdges=0')
t=replace_once(t,'<option value="fade" selected>Show faded</option><option value="hide">Hide</option>','<option value="fade" selected>Light gray</option><option value="hide">Hide</option>')
t=replace_once(t,"ctx.globalAlpha=hasSubset&&!selectedTaxon?0.06:(taxon&&!hasSubset?(inside(i,taxon)?1:0.1):0.75);ctx.fillStyle=groupByNode[i].color;", "ctx.globalAlpha=hasSubset&&!selectedTaxon?0.85:(taxon&&!hasSubset?(inside(i,taxon)?1:0.85):0.75);ctx.fillStyle=(hasSubset&&!selectedTaxon)||(taxon&&!hasSubset&&!inside(i,taxon))?'#c6cbd0':groupByNode[i].color;")
t=replace_once(t,'highlighted?3.2:2.4','highlighted?2.5:2.4')
t=replace_once(t,'ctx.arc(x,y,highlighted?2.5:2.4,0,Math.PI*2)', 'ctx.arc(x,y,(highlighted?2.5:2.4)*zoom,0,Math.PI*2)')
t=replace_once(t,'let best=-1,d=100;for(let i=0;i<n;i++)', 'let best=-1,d=Math.max(10,2.5*zoom)**2;for(let i=0;i<n;i++)')
t=replace_once(t,"function updateTaxFilter(){visibleTaxa=", "function updateTaxFilter(){taxon=null;for(const b of document.querySelectorAll('#phylumLegend button'))b.classList.remove('active');visibleTaxa=")
t=replace_once(t,"document.getElementById('taxFilter').addEventListener('change',updateTaxFilter);", "document.getElementById('taxFilter').addEventListener('mousedown',e=>{if(e.target.tagName!=='OPTION'||e.shiftKey||e.metaKey||e.ctrlKey)return;e.preventDefault();e.target.selected=!e.target.selected;updateTaxFilter()});document.getElementById('taxFilter').addEventListener('change',updateTaxFilter);")
t=replace_once(t,'Command-click on Mac to select multiple taxa.','Click taxa to select or deselect them; use Deselect all to start a new selection.')
# Family colors are assigned to individual IDs, including previously grouped families.
t=replace_once(t, "const MAX_TAXON_COLORS=20;let colorRank='phylum',groupByNode=[],rankByNode=[],visibleTaxa=null;", "const MAX_TAXON_COLORS=20;let colorRank='phylum',groupByNode=[],rankByNode=[],visibleTaxa=null;const familyColors=new Map();")
t=replace_once(t, '<div id="taxFilterStatus" class="muted"></div>', '<div id="taxFilterStatus" class="muted"></div><div id="familyColorLegend" aria-label="Selected family colors" style="max-height:180px;overflow:auto"></div>')
t=replace_once(t, 'for(const o of filter.options)o.selected=true;sortTaxa();', 'for(const o of filter.options)o.selected=true;sortTaxa();initializeFamilyColors();updateFamilyColors();')
t=replace_once(t, "for(const b of lineage.querySelectorAll('button'))b.classList.remove('active');draw()}", "if(colorRank==='family')document.getElementById('taxStats').textContent=ordered.length.toLocaleString()+' distinct families; '+missing.toLocaleString()+' proteins unassigned. Each family has its own color.';for(const b of lineage.querySelectorAll('button'))b.classList.remove('active');draw()}")
t=t.replace('shown faded.', 'shown light gray.')
t=replace_once(t, "function updateTaxFilter(){taxon=null;", "function updateTaxFilter(){taxon=null;")
t=replace_once(t, "+' of '+n.toLocaleString()+' proteins.';draw()}", "+' of '+n.toLocaleString()+' proteins.';updateFamilyColors();draw()}")
t=replace_once(t, "?'#c6cbd0':groupByNode[i].color;", "?'#c6cbd0':(colorRank==='family'&&familyColors.has(rankByNode[i]?.id)?familyColors.get(rankByNode[i].id):groupByNode[i].color);")
position=t.index('function updateTaxFilter()')
t=t[:position]+"""function initializeFamilyColors(){familyColors.clear();if(colorRank!=='family')return;const ids=[...document.getElementById('taxFilter').options].map(o=>o.value).filter(x=>x!=='__unassigned__').sort();ids.forEach((id,i)=>familyColors.set(id,`hsl(${(i*137.50776405)%360},75%,40%)`))}
function updateFamilyColors(){const list=document.getElementById('taxFilter'),legend=document.getElementById('familyColorLegend');legend.replaceChildren();document.getElementById('phylumLegend').style.display=colorRank==='family'?'none':'';for(const o of list.options){const color=colorRank==='family'&&o.selected?familyColors.get(o.value):null;o.style.backgroundColor=color||'';o.style.color=color?'white':'';if(color){const item=document.createElement('div'),sw=document.createElement('span'),name=document.createElement('span');item.className='phy';sw.className='swatch';sw.style.background=color;name.textContent=o.textContent;item.append(sw,name);legend.append(item)}}}
"""+t[position:]
t=replace_once(t,'<input id="showAllEdges" type="checkbox" style="width:auto">','<input id="showAllEdges" type="checkbox" checked style="width:auto">')
t=replace_once(t,'edgeCtx.globalAlpha=all?.06:.22;edgeCtx.lineWidth=all?.45:.8;', 'edgeCtx.globalAlpha=.55;edgeCtx.lineWidth=.6;')
t=replace_once(t,'if(significance[k]<thresholdExponent)continue;','if(significance[k]===-Infinity||significance[k]<thresholdExponent)continue;')
t=replace_once(t,'if(!eligible||!visibleNodes[a]||!visibleNodes[b])continue;','if(!eligible||value===-Infinity||!visibleNodes[a]||!visibleNodes[b])continue;')
t=replace_once(t,'The layout uses score-based direct distances for pairs at or above 37 bits and shortest-path distances for pairs below 37 bits. The E-value cutoff changes displayed links but does not recalculate positions. These are observed MMseqs2 matches, not original COG construction links; a link does not establish orthology.','The graph contains only the 2,939 maximum-score tree links. The E-value cutoff changes displayed links, not their positions. A selected path follows the unique tree route, regardless of the cutoff; it is not necessarily the best path in the full similarity network. These are not original COG-construction links.')
t=replace_once(t,'The orange path uses the same 37-bit score-distance rule as the layout and is independent of the E-value cutoff.','A selected orange path follows the tree and is independent of the E-value cutoff.')
t=replace_once(t,'Weighted all-pair stress layout, with weight 1/(1+d)^4 for target distance d: retained pairs use their direct score-based distances; pairs below 37 bits use shortest-path distances through retained links. The weighting prioritizes close pairs. Two-dimensional positions cannot satisfy every pair distance exactly. The E-value cutoff controls which links are displayed; it does not recompute positions.','Node positions reproduce the maximum-score tree figure; they are a graph layout, not sequence distances. The E-value cutoff controls which tree links are displayed and does not recompute positions.')
t=replace_once(t,'A retained direct link is used as-is; otherwise the shortest sum of retained-link distances is used.','Only tree links are used; the unique tree path is displayed. Its distance is the sum of its link distances.')
t=t.replace('Best path</h2>','Tree path</h2>').replace('Direct retained links are used as-is; otherwise the shortest sum of retained links is shown.','This is the unique route in the tree, not necessarily the shortest route in the full network.')
t=replace_once(t,'Orange best-path lines excluded.','Orange selected-path lines excluded.')
# The tree always displays all its links; remove network-only filtering controls.
start=t.index('<div class="bar"><label>E-value ≤'); end=t.index('<div id="graphStatus"',start); t=t[:start]+t[end:]
start=t.index('<div id="histOverlay">'); end=t.index('</div></div><div id="hover"',start); t=t[:start]+t[end+6:]
start=t.index('<h3>Direct links of selected protein</h3>'); end=t.index('<h3>Selected protein</h3>',start); t=t[:start]+t[end:]
t=replace_once(t,"const plot=canvas.getBoundingClientRect(),overlay=document.getElementById('histOverlay').getBoundingClientRect(),obstacle={x:overlay.left-plot.left-4,y:overlay.top-plot.top-4,w:overlay.width+8,h:overlay.height+8},placed=[];", "const obstacle={x:-10000,y:-10000,w:0,h:0},placed=[];")
t=replace_once(t,"if(selected!==i){linkSources.clear();document.getElementById('neighbors').replaceChildren();document.getElementById('multiStatus').textContent=''}",'')
t=t.replace('updateNeighbors();draw()}','draw()}',1)
start=t.index('let significance=null,thresholdExponent='); end=t.index('async function init()',start)
t=t[:start]+"""let significance=null,treeEdges=[];
function drawEdges(){edgeCtx.clearRect(0,0,canvas.clientWidth,canvas.clientHeight);if(!significance)return;edgeCtx.strokeStyle='#42566a';edgeCtx.globalAlpha=.55;edgeCtx.lineWidth=.6;edgeCtx.beginPath();for(const [a,b] of treeEdges){if(!visible(a)||!visible(b))continue;edgeCtx.moveTo(points[a][0],points[a][1]);edgeCtx.lineTo(points[b][0],points[b][1])}edgeCtx.stroke();edgeCtx.globalAlpha=1}
"""+t[end:]
t=replace_once(t,'configureTaxa();sizeCanvas();updateGraph();',"for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(significance[k]!==-Infinity)treeEdges.push([i,j]);if(treeEdges.length!==n-1)throw Error('Tree edge count mismatch');document.getElementById('graphStatus').textContent=treeEdges.length.toLocaleString()+' tree links';configureTaxa();sizeCanvas();")
t=t.replace('The E-value cutoff changes displayed links, not their positions. ','').replace(', regardless of the cutoff','').replace('A selected orange path follows the tree and is independent of the E-value cutoff.', 'A selected orange path follows the tree.').replace('Select a protein to display its passing direct links, or enable all links. ', '').replace('The E-value cutoff controls which tree links are displayed and does not recompute positions.', 'All tree links are displayed.')
t=replace_once(t, '<h3>Network layout</h3>', '<h3>How this tree was built</h3><div class="info"><p>The tree contains 2,940 COG1061 proteins. For each pair, its undirected link score is the mean of the two directional MMseqs2 bit scores. Self-scores are excluded.</p><p>Pairs are considered from highest to lowest mean score. A link is added only when it joins two previously disconnected components; ties are resolved in accession order. Selection stops when every protein is connected. This maximum spanning tree has 2,939 links and maximizes their total score. Its weakest selected link has a mean score of 38 bits.</p><p>A tree contains exactly one route between each pair of proteins. The selected route is not necessarily the best route through all pairwise similarities. The tree uses similarities within this protein set; it does not reconstruct the original COG-construction links or establish orthology.</p></div><h3>Network layout</h3>')
if a.node_kind=='domain entries':
    t=t.replace('2,940 proteins', f'{n:,} domain entries').replace('2,939 tree links', f'{n-1:,} tree links').replace('2,939 maximum-score tree links', f'{n-1:,} maximum-score tree links').replace('2,939 links', f'{n-1:,} links')
    source_count=len({v['source_protein_id'] for v in nodes})
    t=t.replace('The tree contains 2,940 COG1061 proteins.', f'The tree contains {n:,} COG1061 domain entries from {source_count:,} proteins. Separate assignments are separate entries; discontinuous COG footprints are concatenated.')
    t=t.replace('Its weakest selected link has a mean score of 38 bits.', f'Its weakest selected link has a mean score of {a.score_min:g} bits.')
    t=t.replace('For scores at or above 37 bits, distance is <code>1 − log(1 + score − 37) / log(1 + 2310 − 37)</code>. The maximum 2,310 is the largest average score between different proteins in this set.', f'For tree links, distance is <code>1 − log(1 + score − {a.score_min:g}) / log(1 + {a.score_max:g} − {a.score_min:g})</code>. The minimum and maximum are the weakest and strongest tree-link scores.')
    t=t.replace('COG1061 maximum-score tree', 'COG1061 domain maximum-score tree')
    domain_sequences={};current=None
    for line in a.domain_fasta.read_text().splitlines():
        if line.startswith('>'):
            current=line[1:].split()[0]
            if current in domain_sequences: raise ValueError('Duplicate domain FASTA entry')
            domain_sequences[current]=''
        elif current is None: raise ValueError('Sequence before FASTA header')
        else: domain_sequences[current]+=line.strip()
    if list(domain_sequences)!=[v['id'] for v in nodes] or not all(domain_sequences.values()): raise ValueError('Domain FASTA does not match node order')
    encoded=json.dumps(domain_sequences,separators=(',',':')).replace('</','<\\/')
    t=replace_once(t, "function openCobalt(){if(pathNodes.length<2)return;const params=new URLSearchParams({seqsToAlignFastA:pathNodes.map(i=>nodes[i].id).join('\\n')});", "const domainSequences="+encoded+";function openCobalt(){if(pathNodes.length<2)return;const params=new URLSearchParams({seqsToAlignFastA:pathNodes.map(i=>'>'+nodes[i].id+'\\n'+domainSequences[nodes[i].id]).join('\\n')});")
    t=t.replace('open the accession list in COBALT', 'open the extracted domain sequences in COBALT')
if a.link_stability is not None:
    tree_rows=list(csv.DictReader(a.edges.open(),delimiter='\t'))
    tree_by_key={tuple(sorted((r['protein_a'],r['protein_b']))):float(r['mean_bits']) for r in tree_rows}
    link_stats=[]; seen=set()
    with a.link_stability.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            x,y=row['domain_a'],row['domain_b']; key=tuple(sorted((x,y)))
            if key in seen or key not in tree_by_key or float(row['mean_bit_score'])!=tree_by_key[key]: raise ValueError('Stability table differs from tree edges: '+str(key))
            levels=('0_5','1','5','10');total=int(row['replicates_total']);recurrences=[int(row['replicates_'+level]) for level in levels]
            if total<1 or any(not 0<=value<=total for value in recurrences): raise ValueError('Invalid stability count: '+str(key))
            seen.add(key);link_stats.append([ids[x],ids[y],tree_by_key[key],total,*recurrences])
    if len(seen)!=n-1: raise ValueError('Stability table is incomplete')
    t=t.replace('Move over a path protein for its accession, name, and lineage.','Move over a tree link to see its mean bit score and recurrence; move over a path protein for its details.')
    script="""const treeLinkStats="""+json.dumps(link_stats,separators=(',',':'))+""";
canvas.addEventListener('pointermove',e=>{if(drag||points.length!==n||nearest(e)>=0||nearestPath(e)>=0)return;const bounds=canvas.getBoundingClientRect(),x=e.clientX-bounds.left,y=e.clientY-bounds.top;let best=null,bestD=36;for(const edge of treeLinkStats){const [a,b]=edge;if(!visible(a)||!visible(b))continue;const p=points[a],q=points[b],dx=q[0]-p[0],dy=q[1]-p[1],den=dx*dx+dy*dy,t=den?Math.max(0,Math.min(1,((x-p[0])*dx+(y-p[1])*dy)/den)):0,ex=x-(p[0]+t*dx),ey=y-(p[1]+t*dy),d=ex*ex+ey*ey;if(d<bestD){bestD=d;best=edge}}if(!best)return;const [a,b,bits,total,r05,r1,r5,r10]=best,tip=document.getElementById('pointTooltip');tip.textContent=nodes[a].id+' ↔ '+nodes[b].id+'\\nMean bit score: '+bits+'\\nRecurrence (100 perturbed trees):\\n±0.5: '+(100*r05/total).toFixed(0)+'%   ±1: '+(100*r1/total).toFixed(0)+'%\\n±5: '+(100*r5/total).toFixed(0)+'%   ±10: '+(100*r10/total).toFixed(0)+'%';tip.style.display='block';tip.style.left=Math.max(0,Math.min(window.innerWidth-tip.offsetWidth-8,e.clientX+15))+'px';tip.style.top=Math.max(0,Math.min(window.innerHeight-tip.offsetHeight-8,e.clientY+15))+'px'});
"""
    t=replace_once(t,'async function init(){',script+'async function init(){')
    t=replace_once(t,'<h3>How this tree was built</h3>', '<h3>Link recurrence</h3><div class="info">Hover over a link for its mean bit score and recurrence. Recurrence is the fraction of 100 maximum-score trees containing that link when each pair score is independently perturbed by uniform noise of ±0.5, ±1, ±5 or ±10 bits (100 trees per level; seed 42). It measures score sensitivity, not phylogenetic bootstrap support.</div><h3>How this tree was built</h3>')
if a.pair_list is not None:
    if a.node_kind != 'domain entries': raise ValueError('Pair navigation requires domain entries')
    source_ids={}
    for v in nodes: source_ids.setdefault(v['source_protein_id'],[]).append(v['id'])
    tree_keys={tuple(sorted((r['protein_a'],r['protein_b']))) for r in csv.DictReader(a.edges.open(),delimiter='\t')}
    pairs=[];seen_pairs=set()
    with a.pair_list.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            archaeal,bacterial=row['archaea'],row['bacteria']
            aa,bb=source_ids.get(archaeal,[]),source_ids.get(bacterial,[])
            if len(aa)!=1 or len(bb)!=1: raise ValueError('Pair protein missing or ambiguous: '+archaeal+' '+bacterial)
            key=tuple(sorted((aa[0],bb[0])))
            if key not in tree_keys or key in seen_pairs: raise ValueError('Pair missing from tree or duplicated: '+str(key))
            seen_pairs.add(key)
            pairs.append({'archaea':archaeal,'bacteria':bacterial,'a':aa[0],'b':bb[0],
                          'score':float(row['mean_bits']),'neighbors':row['bacteria_recombinase_neighbors']})
    if not pairs: raise ValueError('Pair navigation list is empty')
    panel='<div class="bar"><label>Recombinase-neighbor pair <select id="neighborPair"><option value="">Choose a pair</option></select></label><button id="neighborPrevious">Previous</button><button id="neighborNext">Next</button></div><div id="neighborPairInfo" class="muted">Bacterial annotated recombinase only; archaeal neighborhood has no annotated match.</div>'
    t=replace_once(t,'<div id="layoutWarning"',panel+'<div id="layoutWarning"')
    js="""const neighborPairs="""+json.dumps(pairs,separators=(',',':')).replace('</','<\\/')+""";
const neighborPair=document.getElementById('neighborPair'),neighborInfo=document.getElementById('neighborPairInfo');
neighborPairs.forEach((pair,i)=>{const opt=document.createElement('option');opt.value=String(i);opt.textContent=(i+1)+'. '+pair.archaea+' ↔ '+pair.bacteria;neighborPair.append(opt)});
function showNeighborPair(){if(neighborPair.value==='')return;if(!scores){neighborInfo.textContent='Tree is still loading; select the pair again when it finishes.';return}const pair=neighborPairs[Number(neighborPair.value)],a=byId.get(pair.a),b=byId.get(pair.b);if(a===undefined||b===undefined){neighborInfo.textContent='Pair not found in tree.';return}const mode=document.getElementById('taxDisplayMode');if(mode.value==='hide'){mode.value='fade';mode.dispatchEvent(new Event('change'))}zoom=1;panX=0;panY=0;draw();const pa=points[a],pb=points[b],w=canvas.clientWidth,h=canvas.clientHeight;zoom=Math.max(1,Math.min(8,(w-100)/Math.max(Math.abs(pa[0]-pb[0]),1),(h-100)/Math.max(Math.abs(pa[1]-pb[1]),1)));panX=w/2-zoom*(pa[0]+pb[0])/2;panY=h/2-zoom*(pa[1]+pb[1])/2;document.getElementById('protein1').value=pair.a;document.getElementById('protein2').value=pair.b;document.getElementById('findPair').click();neighborInfo.textContent='Mean score: '+pair.score+' bits. Bacterial neighbor(s): '+pair.neighbors;draw()}
neighborPair.addEventListener('change',showNeighborPair);
document.getElementById('neighborPrevious').addEventListener('click',()=>{const i=neighborPair.value===''?0:Math.max(0,Number(neighborPair.value)-1);neighborPair.value=String(i);showNeighborPair()});
document.getElementById('neighborNext').addEventListener('click',()=>{const i=neighborPair.value===''?0:Math.min(neighborPairs.length-1,Number(neighborPair.value)+1);neighborPair.value=String(i);showNeighborPair()});
"""
    t=replace_once(t,'async function init(){',js+'async function init(){')
a.output.write_text(t)
print(f'{n} proteins, {count} tree links; wrote {a.output} ({a.output.stat().st_size:,} bytes)')
