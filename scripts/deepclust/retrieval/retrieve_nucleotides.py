#!/usr/bin/env python3
"""Protein IDs -> official nucleotide mappings; --mapping-only reports IDs/lengths."""
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
from scripts.deepclust.paths import script_path
import re
import sqlite3
import subprocess
import sys
import time
import zlib

REPO = Path(__file__).resolve().parents[3]
SCRIPTS = REPO / 'scripts' / 'deepclust'
from scripts.deepclust.common.nucleotide_common import SOURCES, fasta_records, now, source_of, validate_nucleotide, write_json


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def identify(identifier, explicit=None):
    if explicit:
        if explicit not in SOURCES:
            raise ValueError('Unknown explicit provider: ' + explicit)
        return explicit
    try:
        return source_of(identifier)
    except ValueError:
        if re.fullmatch(r'MGYP\d+', identifier):
            return 'mgnify'
        if re.fullmatch(r'Ga\d+_\d+', identifier):
            return 'jgi'
        if re.fullmatch(r'(?:[A-Z]{3}\d+|(?:WP|NP|XP|YP|AP|ZP)_\d+)(?:\.\d+)?', identifier):
            return 'nr'
        return 'unknown'


def read_ids(path, provider=None):
    rows = []
    for line in Path(path).read_text().splitlines():
        identifier = line.strip()
        if not identifier or identifier.startswith('#'):
            continue
        if any(c.isspace() for c in identifier):
            raise ValueError('Input requires one protein ID per line, without columns')
        rows.append((identifier, identify(identifier, provider)))
    if not rows:
        raise ValueError('No protein IDs supplied')
    return rows


class Cache:
    """One durable SQLite file for verified sequences and mapping observations."""
    def __init__(self, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(path)
        self.db.executescript('''
          CREATE TABLE IF NOT EXISTS sequences(digest TEXT PRIMARY KEY, length INTEGER, dna BLOB);
          CREATE TABLE IF NOT EXISTS mappings(provider TEXT,protein TEXT,nucleotide TEXT,digest TEXT,
            kind TEXT,evidence TEXT,checked TEXT,PRIMARY KEY(provider,protein,nucleotide,digest,kind));
          CREATE TABLE IF NOT EXISTS outcomes(provider TEXT,protein TEXT,status TEXT,reason TEXT,
            PRIMARY KEY(provider,protein));
        ''')
        self.db.execute('''CREATE TABLE IF NOT EXISTS mapping_observations(
            provider TEXT,protein TEXT,nucleotide TEXT,digest TEXT,kind TEXT,
            observation TEXT,evidence TEXT,checked TEXT,
            PRIMARY KEY(provider,protein,nucleotide,digest,kind,observation))''')
        self.db.execute('CREATE TABLE IF NOT EXISTS cache_metadata(key TEXT PRIMARY KEY,value TEXT)')
        self.db.execute('''CREATE TABLE IF NOT EXISTS scoped_outcomes(
            provider TEXT,protein TEXT,scope TEXT,status TEXT,reason TEXT,
            PRIMARY KEY(provider,protein,scope))''')
        # Preserve legacy observations before any later update can replace them.
        with self.db:
            if not self.db.execute("SELECT 1 FROM cache_metadata WHERE key='observations_backfilled'").fetchone():
                for provider,protein,nucleotide,digest,kind,evidence,checked in self.db.execute(
                        'SELECT provider,protein,nucleotide,digest,kind,evidence,checked FROM mappings').fetchall():
                    observation=self.observation(json.loads(evidence))
                    self.db.execute('INSERT OR IGNORE INTO mapping_observations VALUES (?,?,?,?,?,?,?,?)',
                        (provider,protein,nucleotide,digest,kind,observation,evidence,checked))
                self.db.execute("INSERT OR IGNORE INTO cache_metadata VALUES ('observations_backfilled','1')")

    @staticmethod
    def observation(record):
        # Search-specific local paths are not part of the biological occurrence.
        stable={key:value for key,value in record.items() if key not in ('path','source_table')}
        return hashlib.sha256(json.dumps(stable,sort_keys=True,separators=(',',':')).encode()).hexdigest()

    def put(self, provider, protein, record, sequence):
        sequence = sequence.upper(); validate_nucleotide(sequence)
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        if len(sequence) != int(record['length']) or digest != record['sha256']:
            raise ValueError('Nucleotide length/checksum differs from saved mapping: ' + protein)
        with self.db:
            self.db.execute('INSERT OR IGNORE INTO sequences VALUES (?,?,?)',
                            (digest, len(sequence), zlib.compress(sequence.encode())))
            self.db.execute('INSERT OR REPLACE INTO mappings VALUES (?,?,?,?,?,?,?)',
                            (provider, protein, record['nucleotide_id'], digest,
                             record['sequence_kind'], json.dumps(record, sort_keys=True), now()))
            self.db.execute('INSERT OR REPLACE INTO mapping_observations VALUES (?,?,?,?,?,?,?,?)',
                            (provider,protein,record['nucleotide_id'],digest,record['sequence_kind'],
                             self.observation(record),json.dumps(record,sort_keys=True),now()))

    def get(self, provider, protein):
        result = []
        for identifier, digest, kind, evidence, length, dna in self.db.execute(
                'SELECT m.nucleotide,m.digest,m.kind,m.evidence,s.length,s.dna FROM mapping_observations m '
                'JOIN sequences s ON s.digest=m.digest WHERE provider=? AND protein=? '
                'ORDER BY m.nucleotide,m.digest,m.kind,m.observation', (provider, protein)):
            sequence = zlib.decompress(dna).decode(); validate_nucleotide(sequence)
            if len(sequence) != length or hashlib.sha256(sequence.encode()).hexdigest() != digest:
                raise ValueError('Persistent sequence cache checksum failed')
            result.append(dict(nucleotide_id=identifier,sha256=digest,sequence_kind=kind,
                               length=length,sequence=sequence,evidence=json.loads(evidence)))
        return result

    def close(self):
        self.db.close()

    def outcome(self, provider, protein, scope=None):
        if scope is None:
            row=self.db.execute('SELECT status,reason FROM outcomes WHERE provider=? AND protein=?',(provider,protein)).fetchone()
        else:
            row=self.db.execute('SELECT status,reason FROM scoped_outcomes WHERE provider=? AND protein=? AND scope=?',(provider,protein,scope)).fetchone()
        return dict(status=row[0],reason=row[1]) if row else None

    def save_outcome(self, provider, protein, outcome, scope=None):
        with self.db:
            if scope is None:
                self.db.execute('INSERT OR REPLACE INTO outcomes VALUES (?,?,?,?)',
                    (provider,protein,outcome['status'],outcome['reason']))
            else:
                self.db.execute('INSERT OR REPLACE INTO scoped_outcomes VALUES (?,?,?,?,?)',
                    (provider,protein,scope,outcome['status'],outcome['reason']))


def prepare(root, grouped, identity):
    receipt = root / 'request.json'
    if receipt.exists():
        if json.loads(receipt.read_text()) != identity:
            raise ValueError('Output belongs to different input/configuration; use a different output directory')
        return
    for provider, proteins in grouped.items():
        directory = root / provider; directory.mkdir(parents=True, exist_ok=True)
        with (directory/'proteins.tsv').open('w') as out:
            writer=csv.writer(out,delimiter='\t');writer.writerow(['protein_id','sequence','priority','best_cluster_bitscore','original_subject'])
            for index, protein in enumerate(proteins):
                writer.writerow([protein,'',index,0,1])
        with (directory/'hits.tsv').open('w') as out:
            writer=csv.writer(out,delimiter='\t');writer.writerow(['sseqid','bitscore','member_id','member_sequence'])
            for protein in proteins:writer.writerow([protein,0,protein,''])
    write_json(receipt,identity)


def mgnify_release_compatible(records, release, full_kinds):
    return any(r['evidence'].get('metadata_release') == release and
               r['sequence_kind'] in full_kinds for r in records)


def make_plan(provider, cfg, root, cache, sources, defaults):
    """Current provider entry points with explicit NR mapping capabilities."""
    settings=cfg['providers'].get(provider)
    result=dict(provider=provider,commands=[],blocked_reason='',img_output=None)
    if provider=='unknown':
        result['blocked_reason']='unrecognized_protein_namespace';return result
    if settings is None:
        result['blocked_reason']='provider_not_configured';return result
    if not settings.get('enabled',True):
        result['blocked_reason']='provider_disabled';return result
    directory=Path(settings.get('cache') or cache/provider).resolve()
    result['http_cache']=str(directory)
    def command(script,*args):
        return [sys.executable,'-u',str(script_path(script)),*map(str,args),
                '--sources-file',str(sources),'--defaults-file',str(defaults)]
    generic = None if provider == 'jgi' else command('retrieve_'+provider+'_contigs.py','--root',root,'--accessions-only','--retry-unresolved','--http-cache',directory)
    for key in ['mapping','fasta','gff']:
        if generic is not None and settings.get(key):generic.extend(['--'+key,str(Path(settings[key]).resolve())])
    if provider=='nr':
        mode=settings.get('mapping_mode')
        if mode=='public_only':
            result['commands']=[generic]
        elif mode=='public_then_internal':
            if not settings.get('internal_config'):
                result['blocked_reason']='NR_internal_configuration_required';return result
            nr=json.loads(Path(settings['internal_config']).read_text())
            required=('cache','public_cache','connection_script','sql_client','fetcher','fetcher_config','site_config')
            missing=set(required)-set(nr)
            if missing:raise ValueError('NR internal configuration missing: '+','.join(sorted(missing)))
            accessions=root/'nr/requested_accessions.txt'
            args=['--root',root,'--accessions',accessions,'--output',root/'nr/mapping',
                  '--accessions-only','--update-run']
            for key in required:args.extend(['--'+key.replace('_','-'),nr[key]])
            for key in ('server','database','links_database','user','batch_size','query_timeout','fetch_timeout','workers'):
                if key in nr:args.extend(['--'+key.replace('_','-'),nr[key]])
            result.update(commands=[command('nr_internal_id.py',*args)],nr_accessions_path=str(accessions))
        else:
            result['blocked_reason']='NR_mapping_mode_required: public_then_internal or explicit public_only'
    elif provider=='jgi':
        vr=settings.get('imgvr')
        if vr:
            vr_output=root/'jgi/imgvr'
            args=['--blast',root/'jgi/hits.tsv','--protein-column','member_id',
                  '--output',vr_output,'--resume']
            for key in ['protein_index','nucleotide_index','samtools','release','memory_limit','threads','id_format']:
                args.extend(['--'+key.replace('_','-'),vr[key]])
            result['commands'].append(command('imgvr_cached_contigs.py',*args))
            result['imgvr_output']=str(vr_output)
        if not settings.get('config') and not vr:
            result['blocked_reason']='IMG_configuration_required';return result
        if settings.get('config'):
            img=json.loads(Path(settings['config']).read_text())
            img.update(input=str(root/'jgi/hits.tsv'),output=str(root/'jgi/img'),protein_column='member_id')
            if vr:
                img.setdefault('prior_exports',[]).append(dict(provider='IMGVR',
                    table=str(vr_output/'protein_to_nucleotide.tsv'),fasta=str(vr_output/'viral_records.fna'),
                    receipt_directory=str(cache/'jgi/imgvr_imports')))
            generated=root/'jgi/img-config.json'
            result.update(img_config=img,img_config_path=str(generated),img_output=img['output'])
            result['commands'].append([sys.executable,'-u',str(script_path('retrieve_img_batch.py')),'--config',str(generated)])
    elif provider=='mgnify':
        generic.extend(['--mgnify-cache',str(directory)])
        if settings.get('prepare_metadata'):
            args=['--cache',directory,'--root',root]
            if settings.get('metadata_parquet'):args.extend(['--local-metadata',Path(settings['metadata_parquet']).resolve()])
            result['commands'].append(command('mgnify_bulk_mapping.py',*args))
        result['commands'].append(generic)
    elif provider=='agnostos' and settings.get('prepare_metadata'):
        args=['--cache',directory,'--root',root]
        if settings.get('smags_index'):args.extend(['--smags-index',settings['smags_index']])
        if settings.get('metadata'):args.extend(['--local-archive',Path(settings['metadata']).resolve()])
        source_args=['--cache',directory,'--root',root]
        if settings.get('source_manifest'):source_args.extend(['--source-manifest',Path(settings['source_manifest']).resolve()])
        result['commands']=[command('agnostos_metadata.py',*args),generic,
                            command('agnostos_source_contigs.py',*source_args)]
    elif provider=='metaeuk' and settings.get('published_catalogue'):
        result['commands']=[command('metaeuk_source_contigs.py','--root',root,'--cache',directory)]
    elif provider=='metaclust':
        result['commands']=[generic]
        if settings.get('img_mapping_config'):
            result['commands'].append(command('metaclust_img_mapping.py','--root',root,'--config',settings['img_mapping_config'],'--http-cache',directory))
        if settings.get('genbank_bridge'):
            result['commands'].append(command('metaclust_genbank.py','--root',root,'--cache',directory))
    else:
        result['commands']=[generic]
    return result


def run_provider(plan, root, cache, interval):
    provider=plan['provider'];directory=root/provider
    if plan['blocked_reason']:
        return dict(status='blocked',reason=plan['blocked_reason'],steps=[])
    if plan.get('img_config'):
        write_json(plan['img_config_path'],plan['img_config'])
    if plan.get('nr_accessions_path'):
        with (directory/'proteins.tsv').open() as inp:
            accessions=list(dict.fromkeys(row['protein_id'].removeprefix('NR_') for row in csv.DictReader(inp,delimiter='\t')))
        Path(plan['nr_accessions_path']).write_text(''.join(a+'\n' for a in accessions))
    steps=[]
    # Providers can run concurrently, but two runs must not overwrite one
    # provider's cache-local requested-ID manifests at the same time.
    with (cache/(provider+'.lock')).open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return dict(status='blocked',reason='provider_cache_in_use',steps=[])
        for index, command in enumerate(plan['commands']):
            started=now();log=directory/('step-'+str(index+1)+'.log')
            with log.open('a') as out:
                environment=dict(os.environ,DEEPCLUST_HTTP_RATE_CACHE=str(cache/'rate_limits'))
                process=subprocess.Popen(command,stdin=subprocess.DEVNULL,stdout=out,stderr=subprocess.STDOUT,env=environment)
                write_json(directory/'running.json',dict(pid=process.pid,step=index+1,started=started))
                while process.poll() is None:
                    try:process.wait(timeout=interval)
                    except subprocess.TimeoutExpired:
                        print(json.dumps(dict(provider=provider,step=index+1,status='running',updated=now())),flush=True)
            steps.append(dict(command=command,started=started,finished=now(),returncode=process.returncode,log=str(log)))
            if process.returncode:
                return dict(status='failed',reason='provider_step_failed',steps=steps)
    return dict(status='finished',reason='',steps=steps)


def collect(provider, proteins, plan, root, cache):
    """Validate successful provider outputs; preserve partial results and errors."""
    outcomes={}
    if provider=='jgi':
        if plan.get('imgvr_output'):
            output=Path(plan['imgvr_output']);table=output/'protein_to_nucleotide.tsv'
            if table.exists():
                with table.open() as stream:vr_rows=list(csv.DictReader(stream,delimiter='\t'))
                wanted=defaultdict(list)
                for row in vr_rows:
                    protein=row['member_id']
                    if protein not in proteins:raise ValueError('IMG/VR contains an unrequested protein')
                    outcomes[protein]=dict(status=row['imgvr_status'],reason=row['imgvr_reason'])
                    if row['imgvr_exported']=='1':
                        if row['imgvr_taxon_ambiguous']=='1' or row['imgvr_contig_ambiguous']=='1' or row['imgvr_identifier_class']=='legacy':
                            raise ValueError('Ambiguous IMG/VR candidate must not be exported as a verified mapping')
                        wanted[row['imgvr_record_id']].append(row)
                with (output/'viral_records.fna').open() as stream:
                    for header,sequence in fasta_records(stream):
                        for row in wanted.pop(header.split()[0],[]):
                            record=dict(row,nucleotide_id=row['imgvr_record_id'],length=int(row['imgvr_length']),
                                sha256=row['imgvr_sequence_sha256'],sequence_kind=row['imgvr_sequence_kind'])
                            cache.put(provider,row['member_id'],record,sequence)
                            outcomes[row['member_id']]=dict(status='recovered',reason='')
                if wanted:raise ValueError('IMG/VR export lacks declared nucleotide records')
        if not plan.get('img_output'):return outcomes
        output=Path(plan['img_output']);table=output/'protein_to_contig.tsv'
        if not table.exists():return outcomes
        wanted=defaultdict(list);failures=defaultdict(list)
        with table.open() as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                protein=row['member_id']
                if protein not in proteins:raise ValueError('IMG export contains an unrequested protein')
                if row['retrieval_status']=='recovered':
                    record=dict(nucleotide_id=row['retrieval_taxon']+'|'+row['retrieval_scaffold'],
                        length=int(row['retrieval_length']),sha256=row['retrieval_sha256'],
                        sequence_kind='full_original_source_scaffold',source_table=str(table))
                    wanted[row['retrieval_fasta_id']].append((protein,record))
                else:failures[protein].append(row['retrieval_reason'] or row['retrieval_status'])
        with (output/'full_contigs.fna').open() as stream:
            for header,sequence in fasta_records(stream):
                for protein,record in wanted.pop(header.split()[0],[]):
                    cache.put(provider,protein,record,sequence)
                    outcomes[protein]=dict(status='recovered',reason='')
        if wanted:raise ValueError('IMG export lacks declared nucleotide records')
        for protein,reasons in failures.items():
            outcomes[protein]=dict(status='partially_downloaded' if cache.get(provider,protein) else 'unresolved',reason='; '.join(sorted(set(reasons))))
        return outcomes
    database=root/provider/'state.sqlite'
    if not database.exists():return outcomes
    db=sqlite3.connect(database.resolve().as_uri()+'?mode=ro',uri=True)
    try:
        for protein,status,detail,payload in db.execute('SELECT protein,status,detail,records FROM tasks'):
            if protein not in proteins:raise ValueError('Provider state contains an unrequested protein')
            outcomes[protein]=dict(status=status,reason=detail or status)
            for record in json.loads(payload):
                if provider=='mgnify':
                    record=dict(record,metadata_release=plan['mgnify_release'])
                if db.execute('SELECT sha256,length FROM contigs WHERE id=?',(record['nucleotide_id'],)).fetchone()!=(record['sha256'],record['length']):
                    raise ValueError('Provider task/contig receipt mismatch: '+protein)
                with Path(record['path']).open() as stream:records=list(fasta_records(stream))
                if len(records)!=1:raise ValueError('Expected one complete cached nucleotide record')
                cache.put(provider,protein,record,records[0][1])
    finally:db.close()
    return outcomes


def export(rows, cache, outcomes, runs, output, full_kinds, mgnify_release):
    fields=['input_row','protein_id','provider','status','reason','nucleotide_id',
            'fasta_id','length','sequence_kind','sha256','evidence']
    outputs=['protein_to_nucleotide.tsv','nucleotides.fna','unresolved.tsv']
    emitted=set();counts=defaultdict(Counter);seen=set();input_rows=0;links=0
    with (output/(outputs[0]+'.partial')).open('w') as table,(output/(outputs[1]+'.partial')).open('w') as fasta,(output/(outputs[2]+'.partial')).open('w') as missing:
        writer=csv.DictWriter(table,fields,delimiter='\t');writer.writeheader()
        failures=csv.DictWriter(missing,fields,delimiter='\t');failures.writeheader()
        for index,(protein,provider) in enumerate(rows,1):
            input_rows+=1;records=cache.get(provider,protein)
            state=outcomes.get((provider,protein),dict(status='unresolved',reason=runs.get(provider,{}).get('reason') or 'no_provider_result'))
            full=any(r['sequence_kind'] in full_kinds for r in records)
            if provider=='mgnify':full=mgnify_release_compatible(records,mgnify_release,full_kinds)
            incomplete=bool(records) and (not full or state['status'] not in ('downloaded','recovered','retrieved'))
            if (provider,protein) not in seen:
                for key in ['requested','recovered','unresolved','full_record','without_full_record','incomplete']:counts[provider][key]+=0
                counts[provider]['requested']+=1
                counts[provider]['recovered' if records else 'unresolved']+=1
                counts[provider]['full_record' if full else 'without_full_record']+=1
                counts[provider]['incomplete']+=int(incomplete)
                seen.add((provider,protein))
            if not records:
                row=dict(input_row=index,protein_id=protein,provider=provider,**state)
                writer.writerow(row);failures.writerow(row);continue
            for r in records:
                # Include the provider/identifier/hash in identity: do not merge
                # unrelated provenance merely because their sequences coincide.
                identity=(provider,r['nucleotide_id'],r['sha256'])
                fasta_id=provider+'_'+hashlib.sha256(json.dumps(identity).encode()).hexdigest()
                row=dict(input_row=index,protein_id=protein,provider=provider,status='recovered',reason=state.get('reason',''),
                    nucleotide_id=r['nucleotide_id'],fasta_id=fasta_id,length=r['length'],
                    sequence_kind=r['sequence_kind'],sha256=r['sha256'],evidence=json.dumps(r['evidence'],sort_keys=True))
                writer.writerow(row);links+=1
                if identity not in emitted:
                    fasta.write('>'+fasta_id+' nucleotide_id='+r['nucleotide_id']+' kind='+r['sequence_kind']+'\n')
                    sequence=r['sequence']
                    for start in range(0,len(sequence),80):fasta.write(sequence[start:start+80]+'\n')
                    emitted.add(identity)
            if incomplete:
                reason=('No full record for configured MGnify metadata release; cached records may include other releases; '
                        if provider=='mgnify' else 'Only '+', '.join(sorted({r['sequence_kind'] for r in records}))+' recovered; ')
                missing_state=state if full else dict(status='full_record_unavailable',reason=reason+state['reason'])
                failures.writerow(dict(input_row=index,protein_id=protein,provider=provider,**missing_state))
    for name in outputs:(output/(name+'.partial')).replace(output/name)
    return dict(input_rows=input_rows,unique_proteins=len(seen),mapping_rows=links,
                unique_nucleotide_records=len(emitted),providers={k:dict(v) for k,v in counts.items()},
                output_sha256={name:sha(output/name) for name in outputs},
                translation_performed=False,occurrence_scope='All records returned by configured adapters; not a guarantee of every official occurrence')


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['input','output','cache','config']:parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--provider',choices=SOURCES,help='Explicit provider for otherwise ambiguous native IDs')
    parser.add_argument('--plan',action='store_true',help='Inspect provider commands and blocked configurations without downloads or output creation')
    parser.add_argument('--mapping-only',action='store_true',help='Resolve nucleotide identifiers and full lengths using metadata only; do not retrieve sequences')
    args=parser.parse_args(argv);cfg=json.loads(args.config.read_text())
    if cfg['max_parallel_providers']<1 or cfg['progress_seconds']<=0:parser.error('Invalid concurrency/progress settings')
    if not re.fullmatch(r'[^\s@]+@[^\s@]+\.[^\s@]+',cfg['contact_email']):parser.error('Configure your contact_email')
    rows=read_ids(args.input,args.provider);grouped=defaultdict(list);seen=set()
    for protein,provider in rows:
        if (protein,provider) not in seen:grouped[provider].append(protein);seen.add((protein,provider))
    if args.mapping_only:
        from scripts.deepclust.retrieval.metadata_mapping import run as metadata_run
        return metadata_run(args,cfg,rows)
    output=args.output.resolve();root=output/'work';cache_root=args.cache.resolve()
    defaults=Path(cfg['defaults_file']).resolve() if cfg.get('defaults_file') else SCRIPTS/'runtime_defaults.json'
    sources=root/'source_settings.json'
    plans={}
    for p in grouped:
        try:plans[p]=make_plan(p,cfg,root,cache_root,sources,defaults)
        except (OSError,ValueError,KeyError,TypeError) as error:
            plans[p]=dict(provider=p,commands=[],blocked_reason='provider_configuration_error: '+type(error).__name__,img_output=None)
    if args.plan:
        print(json.dumps(dict(input_rows=len(rows),proteins=sum(map(len,grouped.values())),
            max_parallel_providers=cfg['max_parallel_providers'],providers=plans,
            note='First use may download large provider catalogues. --plan does not download or create files.'),indent=2));return 0
    output.mkdir(parents=True,exist_ok=True);root.mkdir(exist_ok=True);cache_root.mkdir(parents=True,exist_ok=True)
    with (output/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        source_data=json.loads(Path(cfg['sources_file']).read_text()) if cfg.get('sources_file') else {}
        source_data.setdefault('nucleotide_common.py',{})['CONTACT_EMAIL']=cfg['contact_email']
        bundled_sources=json.loads((SCRIPTS/'source_releases.json').read_text())
        mgnify_release=source_data.get('mgnify_bulk_mapping.py',{}).get('RELEASE',
            bundled_sources['mgnify_bulk_mapping.py']['RELEASE'])
        if 'mgnify' in plans:plans['mgnify']['mgnify_release']=mgnify_release
        identity=dict(input_sha256=sha(args.input),config=cfg,provider=args.provider,
                      defaults_sha256=sha(defaults),source_overrides=source_data)
        for provider in grouped:
            settings=cfg['providers'].get(provider,{})
            Path(settings.get('cache') or cache_root/provider).mkdir(parents=True,exist_ok=True)
        cache=Cache(cache_root/'protein_nucleotide.sqlite');outcomes={};runs={};started=now()
        try:
            pending={};needed={}
            for provider,proteins in grouped.items():
                for p in proteins:
                    saved=cache.outcome(provider,p,mgnify_release if provider=='mgnify' else None)
                    if saved:outcomes[(provider,p)]=saved
                needed[provider]=[]
                for protein in proteins:
                    records=cache.get(provider,protein)
                    complete=(any(r['sequence_kind'] in cfg['full_record_kinds'] for r in records)
                              and outcomes.get((provider,protein),{}).get('status') in ('downloaded','recovered','retrieved'))
                    if provider=='mgnify':complete=complete and mgnify_release_compatible(records,mgnify_release,cfg['full_record_kinds'])
                    if provider=='nr' and cfg['providers']['nr'].get('mapping_mode')=='public_then_internal':
                        complete=complete and any(r['evidence'].get('mapping_policy')=='public_IPG_then_internal_ID_union_v1'
                                                  and r['evidence'].get('mapping_complete') for r in records)
                    if not complete:needed[provider].append(protein)
                if not needed[provider]:
                    runs[provider]=dict(status='cached',reason='',steps=[])
                else:pending[provider]=plans[provider]
            # Freeze this job's missing-ID subset once. Resume keeps its existing
            # provider task tables; a different job reuses records independently.
            prepare(root,needed,identity);write_json(sources,source_data)
            with ThreadPoolExecutor(max_workers=cfg['max_parallel_providers']) as pool:
                tasks={pool.submit(run_provider,plan,root,cache_root,cfg['progress_seconds']):p for p,plan in pending.items()}
                for future in as_completed(tasks):
                    provider=tasks[future]
                    try:runs[provider]=future.result()
                    except Exception as error:runs[provider]=dict(status='failed',reason=type(error).__name__,steps=[])
                    try:
                        found=collect(provider,set(grouped[provider]),plans[provider],root,cache)
                        for p,value in found.items():cache.save_outcome(provider,p,value,mgnify_release if provider=='mgnify' else None)
                        outcomes.update({(provider,p):v for p,v in found.items()})
                    except Exception as error:
                        runs[provider].update(status='validation_failed',reason=type(error).__name__+': '+str(error))
                    write_json(output/'status.json',dict(updated=now(),providers=runs))
                    print(json.dumps(dict(provider=provider,status=runs[provider]['status'])),flush=True)
            result=export(rows,cache,outcomes,runs,output,set(cfg['full_record_kinds']),mgnify_release)
            result.update(started=started,finished=now(),input_sha256=identity['input_sha256'],
                          configuration=cfg,provider_runs=runs,script_sha256=sha(__file__),
                          config_sha256=sha(args.config),runtime_defaults_sha256=sha(defaults),
                          source_overrides_sha256=sha(sources),
                          bundled_source_releases_sha256=sha(SCRIPTS/'source_releases.json'),
                          bundled_runtime_defaults_sha256=sha(SCRIPTS/'runtime_defaults.json'),
                          provider_script_sha256={c[2]:sha(c[2]) for p in plans.values() for c in p['commands']})
            failed=any(r['status'] in ['failed','validation_failed'] for r in runs.values())
            result['status']='provider_failures' if failed else 'finished_with_unresolved' if any(x['unresolved'] or x['incomplete'] for x in result['providers'].values()) else 'complete'
            write_json(output/'report.json',result)
            print(json.dumps(result['providers'],indent=2));return 1 if failed else 0
        finally:cache.close()


if __name__=='__main__':
    raise SystemExit(main())
