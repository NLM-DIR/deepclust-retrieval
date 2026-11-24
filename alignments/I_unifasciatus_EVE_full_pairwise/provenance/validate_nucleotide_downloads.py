"""Validate second-day NCBI bulk downloads and revisit the three unmapped NR IDs."""
import argparse,csv,hashlib,io,json,sys,time,urllib.parse
from pathlib import Path


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args();c=json.loads(a.config.read_text());sys.path.insert(0,c['repository']);out=Path(c['output'])
    from scripts.deepclust.common.nucleotide_common import Client,fasta_records,validate_nucleotide,map_nr_public,Unresolved
    client=Client(c['http_cache'],contact_email=c['contact_email']);expected=json.loads((out/'ncbi_expected_lengths.json').read_text());records={h.split()[0]:(h,s) for h,s in fasta_records((out/'ncbi_internal.fna').open())}
    wanted=sorted(k for k,(_,s) in records.items() if 'N' in s.upper());checked={};failed={};overrides={};batchsize=c['public_batch_size']
    for start in range(0,len(wanted),batchsize):
        batch=wanted[start:start+batchsize];url=c['efetch_url']+'?'+urllib.parse.urlencode(dict(db='nuccore',id=','.join(batch),rettype='fasta',retmode='text',tool='deepclust_contigs',email=c['contact_email']))
        try:
            with client.request(url) as response:got=list(fasta_records(io.StringIO(response.text)))
            found=set()
            for h,s in got:
                accession=h.split()[0]
                if accession not in batch:continue
                validate_nucleotide(s);assert len(s)==expected[accession],accession
                digest=hashlib.sha256(s.upper().encode()).hexdigest();same=s.upper()==records[accession][1].upper();found.add(accession)
                checked[accession]=dict(length=len(s),sha256=digest,identical=same,source_url=url)
                if not same:overrides[accession]=(h,s)
            for accession in set(batch)-found:failed[accession]='Exact accession not returned by public EFetch'
        except Exception as error:
            for accession in batch:failed[accession]=type(error).__name__+': '+str(error)
        report=dict(requested=len(wanted),checked=len(checked),identical=sum(r['identical'] for r in checked.values()),different=[k for k,v in checked.items() if not v['identical']],failed=failed,records=checked,completed=start+batchsize>=len(wanted))
        (out/'ncbi_public_check.json').write_text(json.dumps(report,indent=2)+'\n');print('N-containing records checked',len(checked),'/',len(wanted),'failed',len(failed),flush=True)
    with (out/'public_overrides.fna').open('w') as h:
        for accession,(header,s) in overrides.items():h.write('>'+header+'\n'+s+'\n')
    # Mapping only: do not translate or retrieve CDSs for unresolved proteins.
    sequences={h.split()[0]:s for h,s in fasta_records(Path(c['protein_fasta']).open())};mapping=[]
    with Path(c['input_mapping']).open() as h:
        missing=[r for r in csv.DictReader(h,delimiter='\t') if r['provider']=='nr' and not r['nucleotide_id']]
    for r in missing:
        protein=r['protein_id'];display='GenBank_'+protein[3:] if protein.startswith('NR_') else protein
        expected_aa=sequences.get(protein) or sequences.get(display)
        try:
            links=map_nr_public(client,protein,expected_aa)
            item=dict(protein_id=protein,status='mapped' if links else 'unmapped',links=links)
        except Unresolved as error:item=dict(protein_id=protein,status='unmapped',reason=error.reason,detail=error.detail)
        except Exception as error:item=dict(protein_id=protein,status='request_error',reason=type(error).__name__,detail=str(error))
        item['internal_mapping_scope']='Existing NucWPLinks adapter supports versioned WP accessions; this ID is outside that scope'
        mapping.append(item);(out/'nr_unmapped_followup.json').write_text(json.dumps(mapping,indent=2)+'\n');print('Mapping follow-up',protein,item['status'],item.get('reason'),flush=True)
    client.session.close()

if __name__=='__main__':main()
