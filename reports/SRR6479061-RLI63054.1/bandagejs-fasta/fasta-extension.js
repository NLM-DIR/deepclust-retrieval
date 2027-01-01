import { parseGFA, resolveNode, reverseResolved, fastaRecord, joinSelection } from './fasta-lib.mjs?v=2'

// The upstream node-details renderer exposes its selected node and source.
// Sequence extraction uses the GFA that was actually opened in the viewer.
let sourceData
let graph
let selected = []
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
`
document.head.append(css)

function current() {
  const current = window.__bandageFastaState
  if (!current?.node || !current.source) throw new Error('Select a node first')
  const raw = current.source.gfa
  if (raw !== sourceData) {
    sourceData = raw
    graph = undefined
    selected = []
  }
  if (!graph) {
    let text
    if (typeof raw === 'string') text = raw
    else if (raw instanceof Uint8Array) text = new TextDecoder().decode(raw)
    else if (raw instanceof ArrayBuffer) text = new TextDecoder().decode(new Uint8Array(raw))
    else throw new Error('This source does not provide GFA sequences. Open a GFA file with sequences.')
    graph = parseGFA(text)
  }
  const item = resolveNode(graph, current.node)
  return reverse ? reverseResolved(item) : item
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

function renderList() {
  const list=document.querySelector('#fasta-list')
  const count=document.querySelector('#fasta-count')
  if (!list || !count) return
  list.replaceChildren()
  count.textContent=String(selected.length)
  selected.forEach((item,index) => {
    const li=document.createElement('li')
    li.append(document.createTextNode(`${item.name} (${item.sequence.length} bp)`))
    const remove=document.createElement('button')
    remove.type='button';remove.textContent='Remove';remove.setAttribute('aria-label',`Remove ${item.name}`)
    remove.addEventListener('click',() => {selected.splice(index,1);renderList()})
    li.append(remove);list.append(li)
  })
}

function install() {
  const panel=document.querySelector('#details')
  const state=window.__bandageFastaState
  if (!panel || panel.hidden || !state?.node) return
  if (sourceData !== undefined && state.source?.gfa !== sourceData) {
    sourceData=undefined
    graph=undefined
    selected=[]
  }
  const key=String(state.node.id)
  if (key!==currentNodeKey) { currentNodeKey=key; reverse=false }
  if (panel.querySelector('.fasta-actions')) return
  const box=document.createElement('section');box.className='fasta-actions'
  box.innerHTML=`<h3>FASTA</h3>
    <label><input type="checkbox" id="fasta-reverse"> Reverse complement</label>
    <div class="fasta-buttons"><button type="button" id="fasta-copy">Copy node FASTA</button><button type="button" id="fasta-download">Download node FASTA</button><button type="button" id="fasta-add">Add node</button></div>
    <details><summary>Selected nodes (<span id="fasta-count">0</span>)</summary>
    <p class="fasta-message">Nodes are kept in selection order. Joined FASTA requires matching, oriented GFA links.</p>
    <ol class="fasta-list" id="fasta-list"></ol>
    <div class="fasta-buttons"><button type="button" id="fasta-records">Download separate FASTA</button><button type="button" id="fasta-join">Download joined path</button><button type="button" id="fasta-clear">Clear</button></div></details>
    <p id="fasta-message" class="fasta-message" aria-live="polite"></p>`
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
  action('#fasta-add',() => {const v=current();selected.push(v);renderList();notify(`Added ${v.name}`)})
  action('#fasta-records',() => {current();if (!selected.length) throw new Error('Add at least one node');download('selected_nodes.fasta',selected.map(v=>fastaRecord(v.name,v.sequence)).join(''));notify(`Downloaded ${selected.length} FASTA records`)})
  action('#fasta-join',() => {current();const s=joinSelection(graph,selected);download('selected_path.fasta',fastaRecord('selected_path',s));notify(`Downloaded joined path of ${s.length} bases`)})
  action('#fasta-clear',() => {selected=[];renderList();notify('Selection cleared')})
  renderList()
}

const panel=document.querySelector('#details')
if (panel) {
  new MutationObserver(install).observe(panel,{childList:true,subtree:false,attributes:true,attributeFilter:['hidden']})
  install()
}
