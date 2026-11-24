"""Publish all second-day mapped full nucleotide records and explicit failures."""
import argparse,collections,csv,hashlib,json,sqlite3,sys,zlib
from pathlib import Path


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();c=json.loads(a.config.read_text());sys.path.insert(0,c['repository']);out=Path(c['output'])
    from retrieve_nucleotides import Cache
    from scripts.deepclust.common.nucleotide_common import fasta_records,validate_nucleotide,now
    sha=lambda s:hashlib.sha256(s.upper().encode()).hexdigest()
    check=json.loads((out/'ncbi_public_check.json').read_text());assert check['completed'] and not check['failed']
    assert json.loads((out/'img/completion.json').read_text())['unresolved_proteins']==0
    with Path(c['input_mapping']).open() as h:reader=csv.DictReader(h,delimiter='\t');fields=reader.fieldnames;rows=list(reader)
    with Path(c['protein_membership']).open() as h:members=list(csv.DictReader(h,delimiter='\t'))
    canon=lambda k:k[3:] if k.startswith('NR_') else k[8:] if k.startswith('GenBank_') else k
    display={canon(r['protein_id']):r['protein_id'] for r in members};assert len(display)==len(members)
    cache=Cache(Path(c['sequence_cache']));cache.db.execute('PRAGMA busy_timeout=60000')
    new={h.split()[0]:(s,'internal_ID2_bulk_full_record') for h,s in fasta_records((out/'ncbi_internal.fna').open())}
    for h,s in fasta_records((out/'public_overrides.fna').open()):new[h.split()[0]]=(s,'public_nuccore_EFetch')
    img={h.split()[0]:s for h,s in fasta_records((out/'img/full_contigs.fna').open())}
    wanted=sorted({r['nucleotide_id'] for r in rows if r['nucleotide_id'] and r['provider']!='jgi'});candidates=collections.defaultdict(set)
    for start in range(0,len(wanted),200):
        batch=wanted[start:start+200]
        for n,d,l in cache.db.execute('SELECT DISTINCT m.nucleotide,m.digest,s.length FROM mappings m JOIN sequences s ON m.digest=s.digest WHERE m.nucleotide IN ('+','.join('?'*len(batch))+')',batch):candidates[n].add((d,l))
    sequences={};methods={};provider_names=collections.defaultdict(set);report=[];missing=[];mapped=collections.defaultdict(set);retrieved=collections.defaultdict(set);cached_sequence={};saved_digests={r[0] for r in cache.db.execute('SELECT digest FROM sequences')};followup={r['protein_id']:r for r in json.loads((out/'nr_unmapped_followup.json').read_text())}
    for i,original in enumerate(rows):
        r=dict(original);lookup=r['protein_id'];protein=display[canon(lookup)];r['protein_id']=protein;r['lookup_protein_id']=lookup;accession=r['nucleotide_id'];provider=r['provider'];r.update(fasta_id='',sequence_sha256='',retrieval_method='')
        if not accession:
            r['status']='mapping_unresolved'
            if provider=='nr':r['reason']=followup[lookup].get('reason',original['reason'])
            if provider=='metaclust':r['reason']='legacy_source_assembly_unresolved; original adapter has no map; JGI project-label search returned no matches'
            missing.append(r);report.append(r);continue
        length=int(r['nucleotide_length']);fid=r['taxon']+'|'+accession if provider=='jgi' else accession;mapped[protein].add(fid)
        try:
            if fid in sequences:s=sequences[fid];method=methods[fid]
            elif provider=='jgi':s=img[fid];method='IMG_shared_cache_or_verified_direct_export'
            elif accession in new:s,method=new[accession]
            else:
                options={d for d,l in candidates[accession] if l==length}
                if len(options)!=1:raise ValueError('No unique length-compatible full record in persistent cache')
                digest=next(iter(options))
                if digest not in cached_sequence:
                    rec=cache.db.execute('SELECT length,dna FROM sequences WHERE digest=?',(digest,)).fetchone();s=zlib.decompress(rec[1]).decode();assert len(s)==rec[0] and sha(s)==digest;cached_sequence[digest]=s
                s=cached_sequence[digest];method='validated_common_sequence_cache'
            validate_nucleotide(s);assert len(s)==length,(accession,len(s),length);digest=sha(s)
            if fid in sequences:assert sha(sequences[fid])==digest
            sequences[fid]=s;methods[fid]=method;provider_names[fid].add(provider);retrieved[protein].add(fid)
            kind='full_original_source_scaffold' if provider=='jgi' else 'full_nucleotide_record' if r['sequence_kind']=='nucleotide_record' else r['sequence_kind']
            record=dict(nucleotide_id=accession,length=len(s),sha256=digest,sequence_kind=kind,source_context=r['sequence_kind'],mapping_observation=json.loads(r['evidence_json']),retrieval_method=method,header=fid,occurrence_scope='Every parent returned in this saved mapping export; not a global occurrence census')
            if digest not in saved_digests:cache.db.execute('INSERT OR IGNORE INTO sequences VALUES (?,?,?)',(digest,len(s),zlib.compress(s.upper().encode())));saved_digests.add(digest)
            cache.db.execute('INSERT OR REPLACE INTO mappings VALUES (?,?,?,?,?,?,?)',(provider,lookup,accession,digest,kind,json.dumps(record,sort_keys=True),now()))
            r.update(status='retrieved',reason='',fasta_id=fid,sequence_sha256=digest,retrieval_method=method)
        except Exception as error:
            r.update(status='sequence_unavailable',reason=type(error).__name__+': '+str(error));missing.append(r)
        report.append(r)
        if i%100==0:cache.db.commit()
    cache.db.commit()
    fields=fields+['lookup_protein_id','fasta_id','sequence_sha256','retrieval_method']
    key=lambda r:(-int(r['nucleotide_length']) if r['nucleotide_length'] else float('inf'),r['protein_id'],r['nucleotide_id'])
    for name,values in [('protein_to_nucleotide.tsv',report),('unresolved.tsv',missing),('mapping_unresolved.tsv',[r for r in missing if not r['nucleotide_id']]),('sequence_unretrievable.tsv',[r for r in missing if r['nucleotide_id']])]:
        with (out/(name+'.partial')).open('w') as h:w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(sorted(values,key=key))
        (out/(name+'.partial')).replace(out/name)
    with (out/'full_nucleotides.fna.partial').open('w') as h:
        for fid,s in sorted(sequences.items()):
            h.write('>'+fid+' source='+','.join(sorted(provider_names[fid]))+'\n')
            for start in range(0,len(s),80):h.write(s[start:start+80]+'\n')
    (out/'full_nucleotides.fna.partial').replace(out/'full_nucleotides.fna')
    allproteins=set(display.values())
    with (out/'protein_status.tsv').open('w') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(['protein_id','mapped_records','retrieved_records','status'])
        for protein in sorted(allproteins):w.writerow([protein,len(mapped[protein]),len(retrieved[protein]),'all_known_parents_retrieved' if mapped[protein] and mapped[protein]==retrieved[protein] else 'partial' if retrieved[protein] else 'mapping_unresolved' if not mapped[protein] else 'sequence_unavailable'])
    # Record complete outcomes only when every mapped parent was retrieved.
    for r in rows:
        lookup=r['protein_id'];protein=display[canon(lookup)]
        if mapped[protein] and mapped[protein]==retrieved[protein]:cache.db.execute('INSERT OR REPLACE INTO outcomes VALUES (?,?,?,?)',(r['provider'],lookup,'retrieved',''))
    cache.db.commit();cache.close()
    counts={}
    for provider in sorted({r['provider'] for r in report}):
        group=[r for r in report if r['provider']==provider];ids={r['protein_id'] for r in group};got={r['protein_id'] for r in group if r['status']=='retrieved'};counts[provider]=dict(input_proteins=len(ids),retrieved_proteins=len(got),unresolved_proteins=len(ids-got))
    summary=dict(status='complete_with_unresolved' if missing else 'complete',completed=now(),input_proteins=len(allproteins),mapped_proteins=sum(bool(mapped[p]) for p in allproteins),proteins_with_nucleotides=sum(bool(retrieved[p]) for p in allproteins),mapping_unresolved_proteins=sum(not mapped[p] for p in allproteins),sequence_unretrievable_rows=sum(bool(r['nucleotide_id']) for r in missing),distinct_full_records=len(sequences),bases=sum(map(len,sequences.values())),retrieved_relationships=sum(r['status']=='retrieved' for r in report),all_mapped_parents_retrieved=all(mapped[p]==retrieved[p] for p in allproteins),providers=counts,translation_performed=False,public_N_check=dict(requested=check['requested'],identical=check['identical'],different=check['different'],failed=check['failed']),output_sha256={name:hashlib.sha256((out/name).read_bytes()).hexdigest() for name in ['full_nucleotides.fna','protein_to_nucleotide.tsv','unresolved.tsv','mapping_unresolved.tsv','sequence_unretrievable.tsv','protein_status.tsv']},input_mapping_sha256=hashlib.sha256(Path(c['input_mapping']).read_bytes()).hexdigest(),sequence_cache=c['sequence_cache'],nucleotide_fasta=str(out/'full_nucleotides.fna'),occurrence_scope='All mapped records returned by the saved source relationships, not every possible official occurrence')
    (out/'completion.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
