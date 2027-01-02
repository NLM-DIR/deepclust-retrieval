import { parseGFA, resolveNode, reverseResolved, fastaRecord, joinSelection, featureSequence } from './fasta-lib.mjs?v=10'
import { findCoveragePath } from './coverage-path.mjs?v=9'
import { geneticCodes, longestStopFree, longestORF } from './translate.mjs?v=9'

// The upstream node-details renderer exposes its selected node and source.
// Sequence extraction uses the GFA that was actually opened in the viewer.
let sourceData
let graph
let selected = []
let route = []
let selectedGraph
let searchController
let currentNodeKey = ''
let reverse = false

const css = document.createElement('style')
css.textContent = `
  .fasta-actions { padding: 10px 0; border-bottom: 1px solid #d8e0e9; }
  .fasta-actions h3 { margin: 0 0 8px; font-size: 14px; }
  .fasta-buttons { display:flex; flex-wrap:wrap; gap:6px; margin:8px 0; }
  .fasta-actions button { padding:5px 8px; cursor:pointer; }
  .fasta-actions label { font-size:13px; }
  .fasta-message { margin:6px 0; font-size:12px; color:#354355; overflow-wrap:anywhere; }
  .fasta-message.error { color:#a11b1b; }
  .fasta-list { padding-left:20px; margin:8px 0; max-height:150px; overflow:auto; }
  .fasta-list li { margin:4px 0; overflow-wrap:anywhere; }
  .fasta-list button { margin-left:6px; padding:2px 5px; }
  .annotation-hover { max-width:360px; margin-top:6px; white-space:pre-wrap; }
  .fasta-annotation { font-size:13px; line-height:1.4; white-space:pre-wrap; }
  .graph-selection { position:fixed; z-index:90; top:48px; left:8px; width:min(345px,calc(100vw - 24px)); background:#fffffff2; border:1px solid #a7b5c0; border-radius:5px; padding:7px; box-shadow:0 2px 8px #0002; font:13px/1.4 system-ui,sans-serif; }
  .graph-selection summary { cursor:pointer; font-weight:600; }
  .graph-selection button { cursor:pointer; margin:3px 3px 3px 0; padding:3px 6px; }
  .graph-selection-list { max-height:135px; overflow:auto; margin:4px 0; padding-left:24px; }
  .graph-selection-route { max-height:80px; overflow:auto; overflow-wrap:anywhere; margin:3px 0; }
  .graph-selection-message { margin:4px 0; overflow-wrap:anywhere; }
  .graph-selection-message.error { color:#a11b1b; }
  .graph-translation select, .graph-translation textarea { width:100%; box-sizing:border-box; }
  .graph-translation textarea { min-height:95px; font:12px/1.3 monospace; resize:vertical; }
`
document.head.append(css)

function sourceGraph(raw) {
  if (raw !== sourceData) {
    sourceData = raw
    graph = undefined
    clearSelection()
  }
  if (!graph) {
    let text
    if (typeof raw === 'string') text = raw
    else if (raw instanceof Uint8Array) text = new TextDecoder().decode(raw)
    else if (raw instanceof ArrayBuffer) text = new TextDecoder().decode(new Uint8Array(raw))
    else throw new Error('This source does not provide GFA sequences. Open a GFA file with sequences.')
    graph = parseGFA(text)
  }
  return graph
}

function current() {
  const current = window.__bandageFastaState
  if (!current?.node || !current.source) throw new Error('Select a node first')
  const item = resolveNode(sourceGraph(current.source.gfa), current.node)
  return reverse ? reverseResolved(item) : item
}

function annotationsFor(node, source) {
  if (!node || !source?.gfa) return []
  const g=sourceGraph(source.gfa), names=node.members?.length ? node.members : [node.name]
  const found=new Map()
  for (const name of names) {
    const id=g.nodes.has(name) ? name : String(name).replace(/[+-]$/, '')
    for (const item of g.annotations.get(id) || []) found.set(item.path+'|'+item.id, item)
  }
  return [...found.values()]
}

function annotationText(a) {
  const path = a.path === 'branch' ? 'branch after junction' : a.path === 'trna_branch' ? 'A path' : a.path
  return `${a.id} · ${a.name}\n${path} ${a.start}–${a.end} (${a.strand})${a.aa_length ? ` · ${a.aa_length} aa` : ''}${a.evidence ? `\n${a.evidence}` : ''}`
}

function notify(message, isError=false) {
  const el = document.querySelector('#fasta-message')
  if (el) { el.textContent = message; el.classList.toggle('error', isError) }
}

function download(name, text) {
  const url=URL.createObjectURL(new Blob([text],{type:'text/plain;charset=utf-8'}))
  const a=document.createElement('a');a.href=url;a.download=name;document.body.append(a);a.click();a.remove()
  setTimeout(() => URL.revokeObjectURL(url), 10000)
}

// A persistent control keeps the selection available while the node-details
// panel changes. Node clicks use the same hit-testing as the upstream viewer.
const selectionPanel=document.createElement('details')
selectionPanel.className='graph-selection';selectionPanel.open=new URLSearchParams(location.search).get('graph')!=='A'
selectionPanel.innerHTML=`<summary>Selected nodes (<span id="graph-selection-count">0</span>)</summary>
  <label><input type="checkbox" id="graph-select-mode" checked> Click nodes to select or deselect</label>
  <ol id="graph-selection-list" class="graph-selection-list"></ol>
  <div><button type="button" id="graph-copy-selected">Copy selected FASTA</button><button type="button" id="graph-find-path">Find best-coverage path</button></div>
  <div><button type="button" id="graph-copy-path" disabled>Copy path FASTA</button><button type="button" id="graph-clear-path" disabled>Clear path</button><button type="button" id="graph-clear-all">Clear selection</button></div>
  <p class="graph-selection-message">Selection order determines the path order. Select directly linked nodes to copy them, or find a path first. Reverse applies to selected-node copying; path orientation is inferred.</p>
  <details><summary>How path selection works</summary><p>At each fork, prefer the next node with higher coverage; compare later nodes when tied. Unknown or indistinguishable competing coverage is reported.</p></details>
  <details class="graph-translation"><summary>Translate sequence</summary>
    <label>Sequence <select id="translation-source"><option value="selected">Selected nodes, in order</option><option value="path">Marked coverage path</option></select></label>
    <label>NCBI genetic code <select id="translation-code"></select></label>
    <div><button type="button" id="translation-cds">Longest without stops</button><button type="button" id="translation-orf">Find longest complete ORF</button></div>
    <p>Both buttons search all six frames. The stop-free stretch can be partial; the complete ORF requires a start and stop codon. Coordinates refer to the chosen nucleotide sequence.</p>
    <textarea id="translation-result" aria-label="Protein FASTA" readonly></textarea>
    <div><button type="button" id="translation-copy">Copy protein FASTA</button><button type="button" id="translation-download">Download protein FASTA</button></div>
    <p id="translation-status" aria-live="polite"></p>
  </details>
  <p id="graph-route" class="graph-selection-route"></p><p id="graph-selection-message" class="graph-selection-message" aria-live="polite"></p>`
document.body.append(selectionPanel)
const codeSelect=selectionPanel.querySelector('#translation-code')
for (const [id,code] of Object.entries(geneticCodes)) {
  const option=document.createElement('option');option.value=id
  option.textContent=`${id}: ${code.name}${code.contextStop.length ? ' (context-dependent stops)' : ''}`
  codeSelect.append(option)
}
codeSelect.value='11'
const selectMode=selectionPanel.querySelector('#graph-select-mode')
window.__bandageMultiSelectMode=selectMode.checked
selectMode.addEventListener('change',() => {window.__bandageMultiSelectMode=selectMode.checked;refreshMarks()})

function selectionMessage(message, isError=false) {
  const el=selectionPanel.querySelector('#graph-selection-message')
  el.textContent=message;el.classList.toggle('error',isError)
}

function invalidatePath() {
  searchController?.abort();searchController=undefined;route=[]
  clearTranslation()
}

function clearTranslation() {
  selectionPanel.querySelector('#translation-result').value=''
  selectionPanel.querySelector('#translation-status').textContent=''
}
codeSelect.addEventListener('change',clearTranslation)
selectionPanel.querySelector('#translation-source').addEventListener('change',clearTranslation)

function refreshMarks() {
  const marks=new Map()
  for (const step of route) marks.set(step.id,'path')
  for (const item of selected) marks.set(item.id,'selected')
  window.__bandageMarks=marks
  window.__bandageMarksVersion=(window.__bandageMarksVersion ?? 0)+1
  window.__bandageRefreshMarks?.()
}

function renderSelection() {
  const state=window.__bandageViewState
  const names=new Map((state?.graph?.nodes ?? []).map(node => [node.id,node.name]))
  const list=selectionPanel.querySelector('#graph-selection-list');list.replaceChildren()
  selectionPanel.querySelector('#graph-selection-count').textContent=String(selected.length)
  selected.forEach((item,index) => {
    const name=names.get(item.id) ?? item.id
    const li=document.createElement('li')
    li.append(document.createTextNode(`${name}${item.reversed ? ' (reverse complement for copy)' : ''}`))
    const rev=document.createElement('button');rev.type='button';rev.textContent='Reverse'
    rev.setAttribute('aria-label',`Reverse ${name} for selected-node copying`)
    rev.addEventListener('click',() => {item.reversed=!item.reversed;invalidatePath();renderSelection();selectionMessage('Node orientation changed')})
    const remove=document.createElement('button');remove.type='button';remove.textContent='Remove'
    remove.setAttribute('aria-label',`Remove ${name}`)
    remove.addEventListener('click',() => {selected.splice(index,1);invalidatePath();renderSelection();selectionMessage('Node removed')})
    li.append(rev,remove);list.append(li)
  })
  selectionPanel.querySelector('#graph-copy-path').disabled=!route.length
  selectionPanel.querySelector('#graph-clear-path').disabled=!route.length
  selectionPanel.querySelector('#graph-route').textContent=route.length
    ? `Path (${route.length} nodes): ${route.map(s => `${names.get(s.id) ?? s.id}${s.direction==='-' ? '−' : '+'}`).join(' → ')}` : ''
  refreshMarks()
}

function clearSelection() {
  invalidatePath();selected=[];selectedGraph=undefined
  renderSelection()
}

window.__bandageGraphChanged=(newGraph) => {
  if (selectedGraph && selectedGraph!==newGraph) {
    clearSelection();selectionMessage('Selection cleared because the graph changed')
  }
}

window.__bandageNodeClicked=id => {
  if (!selectMode.checked || !id) return
  const state=window.__bandageViewState
  if (!state?.graph?.nodes?.some(n => n.id===id)) return
  if (state.source?.gfa !== sourceData) {
    sourceData=state.source?.gfa;graph=undefined;clearSelection()
  }
  if (selectedGraph && selectedGraph!==state.graph) clearSelection()
  selectedGraph=state.graph
  const index=selected.findIndex(x => x.id===id)
  if (index<0) selected.push({id,reversed:false});else selected.splice(index,1)
  invalidatePath();renderSelection();selectionMessage(index<0 ? 'Node selected' : 'Node deselected')
}

function resolvedItems(steps) {
  const state=window.__bandageViewState
  if (!state?.graph || !state.source?.gfa) throw new Error('Open a GFA with sequences first')
  const source=sourceGraph(state.source.gfa)
  const nodes=new Map(state.graph.nodes.map(node => [node.id,node]))
  return steps.map(step => {
    const node=nodes.get(step.id)
    if (!node) throw new Error(`Node ${step.id} is no longer in the graph`)
    const item=resolveNode(source,node)
    return step.direction==='-' || step.reversed ? reverseResolved(item) : item
  })
}

async function copyCombined(steps,name) {
  if (!steps.length) throw new Error('Select at least one node')
  const items=resolvedItems(steps)
  const sequence=joinSelection(sourceGraph(window.__bandageViewState.source.gfa),items)
  await navigator.clipboard.writeText(fastaRecord(name,sequence))
  selectionMessage(`Copied ${sequence.length} bases as one FASTA record`)
}

function selectionAction(id,fn) {
  selectionPanel.querySelector(id).addEventListener('click',async event => {
    event.stopPropagation()
    try { await fn() } catch (error) { selectionMessage(error instanceof Error ? error.message : String(error),true) }
  })
}
function translationResult(findORF) {
  clearTranslation()
  const steps=selectionPanel.querySelector('#translation-source').value==='path' ? route : selected
  if (!steps.length) throw new Error('Select linked nodes or mark a path first')
  const sequence=joinSelection(sourceGraph(window.__bandageViewState.source.gfa),resolvedItems(steps))
  const code=codeSelect.value, result=findORF ? longestORF(sequence,code) : longestStopFree(sequence,code)
  const name=`${findORF ? 'longest_ORF' : 'longest_stop_free'} code=${code} strand=${result.strand} frame=${result.frame} positions=${result.begin}-${result.end}`
  selectionPanel.querySelector('#translation-result').value=fastaRecord(name,result.protein)
  const info=`${findORF ? 'Longest complete ORF' : 'Longest stop-free stretch'}: ${result.begin}–${result.end} (${result.strand}), frame ${result.frame}, ${result.protein.length} aa.`
  const tie=result.ties>1 ? ` ${result.ties} stretches tie for longest; showing the first.` : ''
  selectionPanel.querySelector('#translation-status').textContent=info+tie+(result.contextStop ? ' Context-dependent stop codons are treated as stops.' : '')
}
selectionAction('#translation-cds',() => translationResult(false))
selectionAction('#translation-orf',() => translationResult(true))
selectionAction('#translation-copy',async () => {
  const value=selectionPanel.querySelector('#translation-result').value
  if (!value) throw new Error('Translate a sequence first')
  await navigator.clipboard.writeText(value);selectionMessage('Copied protein FASTA')
})
selectionAction('#translation-download',() => {
  const value=selectionPanel.querySelector('#translation-result').value
  if (!value) throw new Error('Translate a sequence first')
  download('translated_protein.faa',value)
})
selectionAction('#graph-copy-selected',() => copyCombined(selected,'selected_nodes'))
selectionAction('#graph-copy-path',() => copyCombined(route,'coverage_path'))
selectionAction('#graph-clear-path',() => {invalidatePath();renderSelection();selectionMessage('Path cleared')})
selectionAction('#graph-clear-all',() => {clearSelection();selectionMessage('Selection cleared')})
selectionAction('#graph-find-path',async () => {
  const state=window.__bandageViewState
  if (!state?.graph || state.graph!==selectedGraph) throw new Error('Select nodes on the current graph first')
  invalidatePath();renderSelection()
  const controller=new AbortController();searchController=controller
  selectionMessage('Finding a coverage-prioritized path…')
  try {
    const found=await findCoveragePath(state.graph,selected.map(x => x.id),{signal:controller.signal})
    if (searchController!==controller || state.graph!==selectedGraph) return
    route=found;renderSelection();selectionMessage(`Marked a path through ${found.length} nodes`)
  } catch (error) {
    if (!controller.signal.aborted) throw error
  } finally {if (searchController===controller) searchController=undefined}
})

function install() {
  const panel=document.querySelector('#details')
  const state=window.__bandageFastaState
  if (!panel || panel.hidden || !state?.node) return
  if (sourceData !== undefined && state.source?.gfa !== sourceData) {
    sourceData=undefined
    graph=undefined
    clearSelection()
  }
  const key=String(state.node.id)
  if (key!==currentNodeKey) { currentNodeKey=key; reverse=false }
  if (panel.querySelector('.fasta-actions')) return
  const box=document.createElement('section');box.className='fasta-actions'
  box.innerHTML=`<h3>FASTA</h3>
    <label><input type="checkbox" id="fasta-reverse"> Reverse complement</label>
    <div class="fasta-buttons"><button type="button" id="fasta-copy">Copy node FASTA</button><button type="button" id="fasta-download">Download node FASTA</button></div>
    <p id="fasta-message" class="fasta-message" aria-live="polite"></p>`
  try {
    const annotations=annotationsFor(state.node,state.source)
    if (annotations.length) {
      const info=document.createElement('div');info.className='fasta-annotation'
      for (const feature of annotations) {
        const text=document.createElement('p');text.textContent=annotationText(feature);info.append(text)
        const button=document.createElement('button');button.type='button';button.textContent=`Download ${feature.id} nucleotide FASTA`
        button.addEventListener('click',event => {
          event.stopPropagation()
          try {
            const seq=featureSequence(sourceGraph(state.source.gfa),feature)
            download(`${String(feature.id).replace(/[^A-Za-z0-9_.-]/g,'_')}.fna`,fastaRecord(feature.id,seq))
            notify(`Downloaded ${feature.id}: ${seq.length} bases`)
          } catch (error) { notify(error instanceof Error ? error.message : String(error),true) }
        })
        info.append(button)
      }
      box.prepend(info)
    }
  } catch { /* Files without compatible annotation tags remain usable. */ }
  if (state.node.lengthCorrectionError) {
    const warning=document.createElement('p')
    warning.className='fasta-message error'
    warning.textContent='Merged length could not be verified from GFA links; the displayed length may include overlaps.'
    box.prepend(warning)
  }
  const position=panel.querySelector('.details-actions')
  if (position) position.after(box);else panel.append(box)
  box.querySelector('#fasta-reverse').checked=reverse
  box.querySelector('#fasta-reverse').addEventListener('change',event => {reverse=event.target.checked;notify('')})
  const action=(id,fn) => box.querySelector(id).addEventListener('click',async event => {
    event.stopPropagation()
    try { await fn() } catch (e) { notify(e instanceof Error ? e.message : String(e),true) }
  })
  action('#fasta-copy',async () => {const v=current();await navigator.clipboard.writeText(fastaRecord(v.name,v.sequence));notify(`Copied ${v.sequence.length} bases`)})
  action('#fasta-download',() => {const v=current();download(`${v.name.replace(/[^A-Za-z0-9_.-]/g,'_')}.fasta`,fastaRecord(v.name,v.sequence));notify(`Downloaded ${v.sequence.length} bases`)})
}

const panel=document.querySelector('#details')
if (panel) {
  new MutationObserver(install).observe(panel,{childList:true,subtree:false,attributes:true,attributeFilter:['hidden']})
  install()
}

// Append annotations to BandageJS's own hover card. Reusing it avoids two
// independent tooltips with different pointer and dismissal behavior.
window.__bandageAnnotationHtml=(node,source) => {
  try {
    const items=annotationsFor(node,source)
    if (!items.length) return ''
    const content=document.createElement('div');content.className='annotation-hover'
    content.textContent=items.map(annotationText).join('\n\n')
    return content.outerHTML
  } catch { return '' }
}
