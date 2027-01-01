import { geneticCodes } from './genetic-codes.mjs?v=9'
import { reverseComplement } from './fasta-lib.mjs?v=9'

export { geneticCodes }

function clean(sequence) {
  const s=sequence.toUpperCase().replace(/U/g,'T')
  if (!s || /[^ACGTRYSWKMBDHVN]/.test(s)) throw new Error('Selected sequence contains unsupported nucleotide characters')
  return s
}
function codeFor(id) {
  const code=geneticCodes[id]
  if (!code) throw new Error('Unknown genetic code')
  return code
}
export function translateCDS(sequence, id) {
  const s=clean(sequence), code=codeFor(id), limit=s.length-s.length%3
  let protein=''
  for (let i=0;i<limit;i+=3) {
    const codon=s.slice(i,i+3), terminal=i+3===limit && s.length===limit
    const aa=code.stop.includes(codon) && (terminal || !code.aa[codon]) ? '*' : (code.aa[codon] ?? 'X')
    protein+=i===0 && code.start.includes(codon) ? 'M' : aa
  }
  return { protein:protein.replace(/\*$/, ''), trailingBases:s.length%3,
    internalStops:(protein.match(/\*/g) || []).length-(protein.endsWith('*') ? 1 : 0),
    start:code.start.includes(s.slice(0,3)), stop:protein.endsWith('*'),
    contextStop:code.contextStop.length>0 }
}
export function longestStopFree(sequence, id) {
  const s=clean(sequence), code=codeFor(id)
  let best=null, ties=0
  for (const [strand,seq] of [['+',s],['-',reverseComplement(s)]]) {
    for (let frame=0;frame<3;frame++) {
      let start=frame, protein=''
      const consider = end => {
        if (!protein.length) return
        const beginCoord=strand==='+' ? start+1 : s.length-end+1
        const endCoord=strand==='+' ? end : s.length-start
        const candidate={protein,begin:beginCoord,end:endCoord,strand,frame:frame+1,contextStop:code.contextStop.length>0}
        if (!best || protein.length>best.protein.length) {best=candidate;ties=1}
        else if (protein.length===best.protein.length) ties++
      }
      for (let i=frame;i+3<=seq.length;i+=3) {
        const codon=seq.slice(i,i+3)
        if (code.stop.includes(codon)) {consider(i);start=i+3;protein=''}
        else protein+=code.aa[codon] ?? 'X'
      }
      consider(start+protein.length*3)
    }
  }
  if (!best) throw new Error('No stop-free codon found in the selected sequence')
  return {...best,ties}
}
export function longestORF(sequence, id) {
  const s=clean(sequence), code=codeFor(id)
  let best=null
  for (const [strand,seq] of [['+',s],['-',reverseComplement(s)]]) {
    for (let frame=0;frame<3;frame++) {
      let first=null
      for (let i=frame;i+3<=seq.length;i+=3) {
        const codon=seq.slice(i,i+3)
        if (first===null && code.start.includes(codon)) first=i
        if (code.stop.includes(codon)) {
          if (first!==null) {
            const length=i+3-first
            const begin=strand==='+' ? first+1 : s.length-(i+3)+1
            const end=strand==='+' ? i+3 : s.length-first
            if (!best || length>best.ntLength) {
              const result=translateCDS(seq.slice(first,i+3),id)
              best={...result,begin,end,strand,frame:frame+1,ntLength:length}
            }
          }
          first=null
        }
      }
    }
  }
  if (!best) throw new Error('No complete ORF with a start and stop codon was found on either strand')
  return best
}
