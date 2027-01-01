// Find an oriented, non-repeating route through selected display nodes.
// At a fork, prefer the next node of highest known coverage; compare farther
// along viable continuations when the next-node coverage is equal.
const key = state => `${state.id}\0${state.direction}`
const flipped = sign => sign === '+' ? '-' : '+'
const ownSign = id => id.endsWith('-') ? '-' : '+'

export function orientedAdjacency(graph) {
  const nodes=new Map(graph.nodes.map(node => [node.id,node]))
  const adjacency=new Map()
  const add=(a,b) => {
    const k=key(a)
    if (!adjacency.has(k)) adjacency.set(k,new Map())
    adjacency.get(k).set(key(b),b)
  }
  for (const edge of graph.edges) {
    if (!nodes.has(edge.from) || !nodes.has(edge.to)) continue
    const fromSign=edge.fromStrand ?? ownSign(edge.from)
    const toSign=edge.toStrand ?? ownSign(edge.to)
    const a={id:edge.from,direction:fromSign===ownSign(edge.from)?'+':'-'}
    const b={id:edge.to,direction:toSign===ownSign(edge.to)?'+':'-'}
    add(a,b)
    add({id:b.id,direction:flipped(b.direction)},{id:a.id,direction:flipped(a.direction)})
  }
  return {nodes,adjacency}
}

export async function findCoveragePath(graph, selectedIds, {signal}={}) {
  if (selectedIds.length < 2) throw new Error('Select at least two nodes')
  if (new Set(selectedIds).size !== selectedIds.length) throw new Error('Select each node only once')
  const {nodes,adjacency}=orientedAdjacency(graph)
  for (const id of selectedIds) if (!nodes.has(id)) throw new Error(`Selected node ${id} is no longer in the graph`)
  const neighbors=state => [...(adjacency.get(key(state))?.values() ?? [])]
  const depth=state => {
    const node=nodes.get(state.id)
    return node.depthUnavailable || !Number.isFinite(node.depth) ? null : node.depth
  }
  // Compare tied choices by their subsequent node coverages. A missing depth
  // cannot be ordered against a measured depth.
  function compare(a,b) {
    for (let i=0;i<Math.min(a.length,b.length);i++) {
      const x=depth(a[i]), y=depth(b[i])
      if (x===y) continue
      if (x===null || y===null) throw new Error('Coverage is unavailable on a competing route; cannot rank it')
      return x>y ? 1 : -1
    }
    if (a.length!==b.length) throw new Error('Routes have tied coverage but different lengths; no tie rule was specified')
    return 0
  }
  function reachable(start,target,used) {
    const todo=[start], seen=new Set()
    while (todo.length) {
      const state=todo.pop(), k=key(state)
      if (state.id===target) return true
      if (seen.has(k) || used.has(state.id)) continue
      seen.add(k)
      for (const next of neighbors(state)) if (!used.has(next.id) || next.id===target) todo.push(next)
    }
    return false
  }
  let work=0
  async function search(state,index,used) {
    if (signal?.aborted) throw new Error('Path search cancelled')
    // Yield without changing the search rule so the viewer stays responsive.
    if (++work%512===0) await new Promise(resolve => setTimeout(resolve,0))
    if (state.id===selectedIds[index]) index++
    if (index===selectedIds.length) return [state]
    used.add(state.id)
    try {
      let choices=neighbors(state).filter(n => !used.has(n.id))
      if (choices.length>1) choices=choices.filter(n => reachable(n,selectedIds[index],used))
      if (!choices.length) return null
      // If there is no fork, an unavailable depth is not used for ranking.
      if (choices.length===1) {
        const tail=await search(choices[0],index,used)
        return tail ? [state,...tail] : null
      }
      // Try measured coverage groups from high to low. Unknown-depth
      // candidates must also be checked: they cannot be ranked silently.
      const groups=new Map()
      for (const n of choices) {
        const d=depth(n)
        if (!groups.has(d)) groups.set(d,[])
        groups.get(d).push(n)
      }
      async function bestIn(group) {
        let best=null
        for (const n of group) {
          const path=await search(n,index,used)
          if (!path) continue
          if (!best) best=path
          else {
            const c=compare(path,best)
            if (!c) throw new Error('Multiple routes have identical coverage; no tie rule was specified')
            if (c>0) best=path
          }
        }
        return best
      }
      const unknown=groups.has(null) ? await bestIn(groups.get(null)) : null
      const scores=[...groups.keys()].filter(x => x!==null).sort((a,b) => b-a)
      for (const score of scores) {
        const best=await bestIn(groups.get(score))
        if (!best) continue
        if (unknown) throw new Error('Coverage is unavailable on a competing route; cannot rank it')
        return [state,...best]
      }
      return unknown ? [state,...unknown] : null
    } finally { used.delete(state.id) }
  }
  const starts=['+','-'].map(direction => ({id:selectedIds[0],direction}))
  const routes=[]
  for (const state of starts) {
    const path=await search(state,0,new Set())
    if (path) routes.push(path)
  }
  if (!routes.length) throw new Error('No oriented, non-repeating path connects the selected nodes in selection order')
  if (routes.length===1) return routes[0]
  const c=compare(routes[0].slice(1),routes[1].slice(1))
  if (!c) throw new Error('Both orientations have identical coverage; choose a direction')
  return c>0 ? routes[0] : routes[1]
}
