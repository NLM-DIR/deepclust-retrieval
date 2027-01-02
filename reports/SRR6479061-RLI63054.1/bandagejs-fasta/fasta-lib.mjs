// FASTA extraction from GFA 1 segments and oriented links.
const flip = s => s === '+' ? '-' : '+'
const key = (a, ao, b, bo) => JSON.stringify([a, ao, b, bo])
const complement = {
  A:'T', C:'G', G:'C', T:'A', U:'A', R:'Y', Y:'R', S:'S', W:'W',
  K:'M', M:'K', B:'V', V:'B', D:'H', H:'D', N:'N', '-':'-'
}

export function reverseComplement(s) {
  return [...s.toUpperCase()].reverse().map(c => {
    if (!(c in complement)) throw new Error(`Unsupported nucleotide ${c}`)
    return complement[c]
  }).join('')
}

export function parseGFA(text) {
  const nodes = new Map(), links = new Map(), paths = new Map(), annotations = new Map(), unavailableDepth = new Set()
  const add = (a, ao, b, bo, overlap) => {
    const k = key(a, ao, b, bo)
    if (!links.has(k)) links.set(k, new Set())
    links.get(k).add(overlap)
  }
  for (const line of text.split(/\r?\n/)) {
    const f = line.split('\t')
    if (f[0] === 'S' && f.length >= 3) {
      if (nodes.has(f[1])) throw new Error(`Duplicate GFA segment ${f[1]}`)
      nodes.set(f[1], f[2])
      // Match BandageJS's depth inputs: dp/DP or RC/FC/KC counts.
      // Its display can fall back to 1 when none is supplied; that fallback
      // must not be used as measured coverage for ranking paths.
      const tags=f.slice(3), coverage=tags.some(tag => {
        const [name,type,value]=tag.split(':',3)
        return ['dp','DP','RC','FC','KC'].includes(name) && ['i','f'].includes(type) && Number(value)>0
      })
      if (tags.includes('ND:Z:unavailable') || !coverage) unavailableDepth.add(f[1])
      const tag = f.slice(3).find(value => value.startsWith('AN:Z:'))
      if (tag) {
        try { const data=JSON.parse(tag.slice(5)); if (Array.isArray(data)) annotations.set(f[1], data) } catch { /* AN can have another meaning in other GFAs */ }
      }
    } else if (f[0] === 'L' && f.length >= 6) {
      const match = /^(\d+)M$/.exec(f[5])
      const overlap = match ? Number(match[1]) : null
      add(f[1], f[2], f[3], f[4], overlap)
      add(f[3], flip(f[4]), f[1], flip(f[2]), overlap)
    } else if (f[0] === 'P' && f.length >= 3 && f[2] !== '*') {
      const steps=f[2].split(',').map(s => ({id:s.slice(0,-1),sign:s.slice(-1)}))
      if (steps.every(s => s.id && (s.sign === '+' || s.sign === '-'))) paths.set(f[1],steps)
    }
  }
  if (!nodes.size) throw new Error('No GFA 1 segment sequences found')
  return { nodes, links, paths, annotations, unavailableDepth }
}

const orient = (sequence, sign) => sign === '-' ? reverseComplement(sequence) : sequence.toUpperCase()

export function linked(graph, a, b) {
  const raw = graph.links.get(key(a.id, a.sign, b.id, b.sign))
  if (!raw) return []
  const as = orient(graph.nodes.get(a.id), a.sign)
  const bs = orient(graph.nodes.get(b.id), b.sign)
  return [...raw].filter(n => n !== null && n <= as.length && n <= bs.length && (n === 0 || as.slice(-n) === bs.slice(0, n)))
}

function sourceId(graph, name) {
  if (graph.nodes.has(name)) return name
  if (/[+-]$/.test(name) && graph.nodes.has(name.slice(0, -1))) return name.slice(0, -1)
  throw new Error(`Segment ${name} is not present in the source GFA`)
}

export function resolveNode(graph, node) {
  if (!node || node.placeholder || node.siteGroups || node.lengthSpan) throw new Error('This is a folded or sequence-free node. Open the bubble or turn off folding.')
  const members = Array.isArray(node.members) && node.members.length ? node.members : [node.name]
  const names = members.map(name => sourceId(graph, name))
  for (const id of names) if (graph.nodes.get(id) === '*') throw new Error(`Segment ${id} has no sequence in this GFA`)
  const preferred = String(node.id || '').endsWith('-') ? '-' : '+'
  const attempt = sign => {
    let candidates = [[{id:names[0], sign}]]
    for (let i=1; i<names.length; i++) {
      const next = []
      for (const path of candidates) for (const s of ['+', '-']) {
        const step = {id:names[i], sign:s}
        const overlaps = linked(graph, path[path.length-1], step)
        for (const overlap of overlaps) next.push([...path, {...step, overlap}])
      }
      candidates = next
      if (!candidates.length) return []
      if (candidates.length > 32) throw new Error('The merged node has ambiguous links. Turn off merge to export individual segments.')
    }
    return candidates
  }
  let candidates = attempt(preferred)
  if (!candidates.length) candidates = attempt(flip(preferred))
  if (candidates.length !== 1) throw new Error('Cannot determine one sequence for this merged node. Turn off merge and select its segments.')
  const steps = candidates[0]
  let sequence = orient(graph.nodes.get(steps[0].id), steps[0].sign)
  for (const step of steps.slice(1)) sequence += orient(graph.nodes.get(step.id), step.sign).slice(step.overlap)
  return { name:String(node.name), sequence, steps }
}

export function reverseResolved(item) {
  const steps = item.steps.slice().reverse().map(s => ({id:s.id, sign:flip(s.sign)}))
  return {...item, name:item.name+' reverse-complement', sequence:reverseComplement(item.sequence), steps}
}

export function fastaRecord(name, sequence) {
  const safe = name.replace(/[\r\n]/g, ' ')
  return `>${safe} length=${sequence.length}\n${sequence.match(/.{1,80}/g)?.join('\n') || ''}\n`
}

export function joinSelection(graph, selected) {
  if (!selected.length) throw new Error('Select at least one node')
  let sequence = selected[0].sequence
  for (let i=1;i<selected.length;i++) {
    const a=selected[i-1].steps.at(-1), b=selected[i].steps[0]
    const overlaps=linked(graph,a,b)
    if (overlaps.length !== 1) throw new Error(`Nodes ${selected[i-1].name} and ${selected[i].name} do not have one supported GFA link in this orientation`)
    const n=overlaps[0]
    if (n && sequence.slice(-n)!==selected[i].sequence.slice(0,n)) throw new Error('The selected sequences do not match across the GFA overlap')
    sequence += selected[i].sequence.slice(n)
  }
  return sequence
}

export function featureSequence(graph, feature) {
  const name = feature.path === 'branch' ? 'trna_branch' : graph.paths.has(feature.path) ? feature.path : feature.id
  const steps = graph.paths.get(name)
  if (!steps?.length) throw new Error(`Path ${name} is not available in this GFA`)
  const items=steps.map(step => {
    const s=graph.nodes.get(step.id)
    if (!s || s === '*') throw new Error(`Sequence is unavailable for segment ${step.id}`)
    return {name:step.id, sequence:orient(s,step.sign), steps:[step]}
  })
  let sequence=joinSelection(graph,items)
  // The branch path starts with the shared main segment; its feature
  // coordinates instead begin immediately after that junction.
  if (feature.path === 'branch') sequence=sequence.slice(items[0].sequence.length)
  if (!Number.isInteger(feature.start) || !Number.isInteger(feature.end) || feature.start<1 || feature.end>sequence.length || feature.end<feature.start)
    throw new Error('Feature coordinates fall outside its path')
  sequence=sequence.slice(feature.start-1,feature.end)
  return feature.strand === '-' ? reverseComplement(sequence) : sequence
}

// Correct lengths of merged GFA nodes before graph layout and rendering.
// Keep upstream values for nodes that cannot be resolved, and flag those nodes
// so the interface can distinguish them from verified lengths.
export function correctDrawnLengths(drawn, source) {
  const raw = source?.gfa
  if (!drawn?.graph?.nodes || raw == null) return drawn
  let text
  if (typeof raw === 'string') text = raw
  else if (raw instanceof Uint8Array) text = new TextDecoder().decode(raw)
  else if (raw instanceof ArrayBuffer) text = new TextDecoder().decode(new Uint8Array(raw))
  else return drawn
  let graph
  try { graph = parseGFA(text) } catch { return drawn }
  const nodes = drawn.graph.nodes.map(node => {
    const ids = node.members?.length ? node.members : [node.name]
    const noDepth = ids.some(id => graph.unavailableDepth.has(id) || graph.unavailableDepth.has(String(id).replace(/[+-]$/, '')))
    if (!Array.isArray(node.members) || node.members.length < 2) return noDepth ? { ...node, depthUnavailable: true } : node
    try {
      return { ...node, length: resolveNode(graph, node).sequence.length, ...(noDepth ? {depthUnavailable:true} : {}) }
    } catch (error) {
      return { ...node, lengthCorrectionError: error instanceof Error ? error.message : String(error), ...(noDepth ? {depthUnavailable:true} : {}) }
    }
  })
  return { ...drawn, graph: { ...drawn.graph, nodes } }
}
