"""Publish the eight inspected UniParc records; inputs are saved provider responses."""
import csv, json, hashlib, shutil, sys, collections
import xml.etree.ElementTree as ET
from pathlib import Path
repo, work, output, cache_path, metadata_path, mapping_config = map(Path, sys.argv[1:])
sys.path.insert(0, str(repo))
from retrieve_nucleotides import Cache
from scripts.deepclust.common.nucleotide_common import fasta_records, validate_nucleotide, now
from scripts.deepclust.retrieval.metadata_mapping import Store, scope_for, outcome, record
from scripts.deepclust.common.script_config import _load

if (work/'completion.json').exists():
    raise SystemExit('Completed publication already exists; do not append twice')
load=lambda name: json.loads((work/name).read_text())
upi={r['upi']:r['entry']['data']['sequence']['value'] for r in load('uniparc_records.json')}
scaffolds={r['scaffold']:r for r in load('wormbase_sequences.json')}
records=[]
def add(u, identifier, sequence, kind, evidence, fasta_id=None):
    validate_nucleotide(sequence)
    records.append(dict(upi=u,protein='metaclust_all_'+u,nucleotide_id=identifier,
        fasta_id=fasta_id or identifier,length=len(sequence),sequence_kind=kind,
        sha256=hashlib.sha256(sequence.upper().encode()).hexdigest(),sequence=sequence.upper(),
        evidence=evidence))

for r in load('wormbase_old_mapping.json'):
    assert r['aa_exact']
    line=next(l for l in r['gff_lines'] if l.split('\t')[2]=='CDS')
    scaffold=line.split('\t')[0]; source=scaffolds[scaffold]
    _,seq=next(fasta_records(Path(source['path']).open()))
    add(r['upi'],scaffold,seq,'full_original_source_scaffold',dict(
        method='UniParc_WBParaSite_exact_identifier_WBPS8_GFF',protein_id=r['protein'],
        release='WBPS8',project='PRJEB126',gff=line,source_url=source['url'],
        annotation_protein_exact=True,translation_performed=False),
        fasta_id='WBPS8|PRJEB126|'+scaffold)

current=[('UPI0006017176','TMUE_2000010280.1','protein_10280',29856810,29858093),
         ('UPI000602A2EA','TMUE_2000008533.1','protein_08533',3585813,3586247),
         ('UPI00060A698A','TMUE_2000008495.1','protein_08495',3079493,3080746)]
source=scaffolds['TMUE_LG2'];_,seq=next(fasta_records(Path(source['path']).open()))
for u,p,key,start,end in current:
    assert json.loads(load('sequence_and_archive_probes.json')[key]['text'])['seq']==upi[u]
    add(u,'TMUE_LG2',seq,'full_original_source_scaffold',dict(
        method='UniParc_Ensembl_exact_identifier',protein_id=p,release='WBPS19',assembly='TMUE3.0',
        project='PRJEB126',start=start,end=end,strand=-1,source_url=source['url'],
        lookup_url='https://rest.ensembl.org/lookup/id/'+p+'?expand=1;content-type=application/json',
        annotation_protein_exact=True,translation_performed=False),fasta_id='WBPS19|PRJEB126|TMUE_LG2')

gb={}
for name,key in [('fourth_probe.json','prf_linked_nucleotides'),('patent_cited_nucleotides.json',None)]:
    x=load(name); x=x[key] if key else x
    for b in ET.fromstring(x['text']).findall('GBSeq'):
        gb[b.findtext('GBSeq_accession-version')]=(b,x['url'])
def annotation(b,p):
    for f in b.findall('.//GBFeature'):
        q={x.findtext('GBQualifier_name'):x.findtext('GBQualifier_value') for x in f.findall('.//GBQualifier')}
        if q.get('protein_id')==p:return q['translation']
    raise ValueError(p)
viral=[('UPI000187FCCD','NC_001796.2','NP_067153.2',653,876,'exact_fragment',
        'https://patents.google.com/patent/US8715922B2/en'),
       ('UPI000014D586','Z12132.1','CAA78120.1',450,938,'exact_fragment',
        'https://patents.google.com/patent/US6113905A/en'),
       ('UPI000004E7E2','NC_001796.2','NP_067153.2',653,876,'accepted_source_variant',
        'https://patents.google.com/patent/WO2002057302A2/en'),
       ('UPI0000601522','M92834.1','AAA46562.1',1,2330,'accepted_source_variant',
        'https://pubmed.ncbi.nlm.nih.gov/1546452/')]
for u,n,p,start,end,state,citation in viral:
    b,url=gb[n];aa=annotation(b,p)[start-1:end];assert len(aa)==len(upi[u])
    diffs=[dict(upi_position=i+1,source_position=start+i,upi=a,source=b)
           for i,(a,b) in enumerate(zip(upi[u],aa)) if a!=b]
    assert len(diffs)==({'UPI000004E7E2':1,'UPI0000601522':2}.get(u,0))
    dna=b.findtext('GBSeq_sequence').upper();assert len(dna)==int(b.findtext('GBSeq_length'))
    add(u,n,dna,'full_nucleotide_record',dict(method='UniParc_source_patent_or_PRF_publication_to_INSDC',
        citation=citation,protein_id=p,source_url=url,protein_interval=[start,end],
        mapping_status=state,substitutions=diffs,annotation_protein_exact=not diffs,
        user_accepted_small_disagreement=bool(diffs),translation_performed=False,
        context='original_L_gene_record_not_complete_genome' if n=='M92834.1' else 'full_viral_genomic_record'))

cache=Cache(cache_path);cfg=json.loads(mapping_config.read_text());sources=_load('source_releases.json',cfg.get('sources_file'))
store=Store(metadata_path,60);scope=scope_for('metaclust',cfg,sources)
byprotein=collections.defaultdict(list)
for r in records:
    evidence=dict(r['evidence'],original_scaffold_id=r['nucleotide_id'])
    item={k:v for k,v in r.items() if k not in ('sequence','upi','protein')}
    cache.put('metaclust',r['protein'],item,r['sequence']);byprotein[r['protein']].append(r)
for p,values in byprotein.items():
    accepted=any(v['evidence'].get('mapping_status')=='accepted_source_variant' for v in values)
    reason='user_accepted_source_annotation_disagreement' if accepted else ''
    cache.save_outcome('metaclust',p,dict(status='retrieved',reason=reason))
    store.put(scope,'metaclust',p,outcome([record(v['nucleotide_id'],v['length'],v['sequence_kind'],v['evidence'],
        assembly=v['evidence'].get('assembly',v['evidence'].get('release',''))) for v in values],reason=reason))
cache.close();store.close()

with (output/'protein_to_nucleotide.tsv').open() as f:
    reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames;oldrows=list(reader)
assert set(byprotein)<=set(r['protein_id'] for r in oldrows if r['status']=='unresolved')
rows=[r for r in oldrows if r['protein_id'] not in byprotein]
for r in records:
    state=r['evidence'].get('mapping_status','retrieved')
    rows.append(dict(protein_id=r['protein'],lookup_protein_id=r['protein'],provider='metaclust',
        nucleotide_id=r['nucleotide_id'],fasta_id=r['fasta_id'],taxon='',length=r['length'],
        sequence_kind=r['sequence_kind'],status='accepted_source_variant' if state=='accepted_source_variant' else 'retrieved',
        reason='user_accepted_small_AA_disagreement' if state=='accepted_source_variant' else '',
        sequence_sha256=r['sha256'],mapping_evidence=json.dumps(r['evidence'],sort_keys=True),
        retrieval_evidence=json.dumps(dict(receipt=str(work/'completion.json'),full_record=True))))

seen={};bases=0
for h,s in fasta_records((output/'full_nucleotides.fna').open()):
    seen[h.split()[0]]=hashlib.sha256(s.upper().encode()).hexdigest();bases+=len(s)
new=[]
for r in records:
    if r['fasta_id'] in seen:assert seen[r['fasta_id']]==r['sha256']
    else:seen[r['fasta_id']]=r['sha256'];bases+=r['length'];new.append(r)
with (output/'full_nucleotides.fna.partial').open('w') as f:
    with (output/'full_nucleotides.fna').open() as old:shutil.copyfileobj(old,f)
    for r in new:
        f.write('>'+r['fasta_id']+' original_id='+r['nucleotide_id']+'\n')
        s=r['sequence']
        for i in range(0,len(s),80):f.write(s[i:i+80]+'\n')
(output/'full_nucleotides.fna.partial').replace(output/'full_nucleotides.fna')
for filename,subset in [('protein_to_nucleotide.tsv',rows),('unresolved.tsv',[r for r in rows if r['status']=='unresolved'])]:
    with (output/(filename+'.partial')).open('w') as f:
        w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(subset)
    (output/(filename+'.partial')).replace(output/filename)
grouped=collections.defaultdict(list)
for r in rows:grouped[r['protein_id']].append(r)
missing=sorted(p for p,v in grouped.items() if all(r['status']=='unresolved' for r in v))
(output/'missing_proteins.txt').write_text('\n'.join(missing)+'\n')
with (output/'protein_status.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['protein_id','official_parents_retrieved','LOGAN_candidate_contigs','accepted_source_variants','status'])
    for p,v in sorted(grouped.items()):
        c=collections.Counter(r['status'] for r in v)
        state='official_parents_retrieved' if c['retrieved'] else 'accepted_source_variant' if c['accepted_source_variant'] else 'LOGAN_candidates_only' if c['alignment_candidate'] else 'unresolved'
        w.writerow([p,c['retrieved'],c['alignment_candidate'],c['accepted_source_variant'],state])
summary=load('uniparc_records.json')
receipt=dict(completed=now(),input_upis=8,exact_source_proteins=6,user_accepted_source_variants=2,
    records=[{k:v for k,v in r.items() if k!='sequence'} for r in records],new_fasta_records=len(new),
    full_scaffold_or_viral_genomic_context_proteins=7,original_gene_record_only_proteins=1,
    translation_performed=False,scope='The eight unresolved UPI records from S_fiordicum_EVE; inspected source relationships, not an exhaustive occurrence census')
(work/'completion.json').write_text(json.dumps(receipt,indent=2)+'\n')
final=json.loads((output/'completion.json').read_text())
final['previous_completion']=final['completed'];final['completed']=now();final['upi_followup']=str(work/'completion.json')
final.update(officially_retrieved_proteins=sum(any(r['status']=='retrieved' for r in v) for v in grouped.values()),
    accepted_source_variant_proteins=2,proteins_with_any_nucleotides=len(grouped)-len(missing),unresolved_proteins=len(missing),
    distinct_full_records=len(seen),bases=bases,official_full_records=len({r['fasta_id'] for r in rows if r['status']=='retrieved'}))
final['official']['scope']='Frozen original mapping export before the separately recorded UPI follow-up'
for name in final['outputs']:
    path=output/name;h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
    final['outputs'][name]=dict(bytes=path.stat().st_size,sha256=h.hexdigest())
assert set(r['fasta_id'] for r in rows if r['status']!='unresolved')==set(seen)
(output/'completion.json').write_text(json.dumps(final,indent=2)+'\n')
print(json.dumps({k:v for k,v in final.items() if k not in ('official','logan','public_N_validation','outputs')},indent=2))
