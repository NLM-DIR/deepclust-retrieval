#!/usr/bin/env python3
"""Search SRC/MERC proteins against same-run LOGAN contigs in parallel."""
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from contextlib import redirect_stdout, redirect_stderr
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import sys
import time
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[4]
from scripts.deepclust.providers.logan.merc_logan_tblastn import FIELDS, prepare_database, fasta_records, sha256, save, stamp


def connect(path, timeout):
    db = sqlite3.connect(path, timeout=timeout)
    db.executescript('''
      CREATE TABLE IF NOT EXISTS jobs(job TEXT PRIMARY KEY,manifest TEXT);
      CREATE TABLE IF NOT EXISTS runs(job TEXT,run TEXT,status TEXT,receipt TEXT,
        PRIMARY KEY(job,run));
      CREATE TABLE IF NOT EXISTS proteins(job TEXT,protein TEXT,run TEXT,sequence_sha256 TEXT,
        status TEXT,reason TEXT,hsps INTEGER,contigs INTEGER,best TEXT,
        PRIMARY KEY(job,protein));
      CREATE TABLE IF NOT EXISTS hits(job TEXT,run TEXT,protein TEXT,ordinal INTEGER,
        contig TEXT,payload TEXT,PRIMARY KEY(job,run,ordinal));
      CREATE TABLE IF NOT EXISTS contigs(job TEXT,run TEXT,contig TEXT,length INTEGER,
        sha256 TEXT,PRIMARY KEY(job,run,contig));
    ''')
    return db


def inputs(cfg):
    result = {}; duplicates = 0
    with Path(cfg['proteins_tsv']).open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            protein = row[cfg['protein_column']].strip()
            sequence = row[cfg['sequence_column']].upper()
            match = re.fullmatch(r'(SRC|MERC)_([SED]RR\d+)_\d+', protein)
            reason = ''
            if not match or match[1] not in cfg['catalogues']:
                reason = 'unsupported_protein_namespace'
            elif not sequence or not re.fullmatch(r'[ABCDEFGHIKLMNPQRSTVWXYZUO*]+', sequence):
                reason = 'empty_or_invalid_amino_acid_sequence'
            item = dict(protein=protein, sequence=sequence, run=match[2] if match else '',
                        sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(), reason=reason)
            if protein in result:
                if result[protein] != item:raise ValueError('Conflicting duplicate protein: '+protein)
                duplicates += 1
            result[protein] = item
    if not result:raise ValueError('No input proteins')
    return list(result.values()), duplicates


def selection(cfg, entries):
    """Require an explicit scope; cluster membership alone is not a query hit."""
    settings=cfg['selection']
    if settings['mode']=='explicit_input':
        return entries,dict(mode='explicit_input',source_proteins=len(entries),selected_proteins=len(entries),excluded_proteins=0),[]
    if settings['mode'] not in ('search_intersection','search_union'):raise ValueError('Unknown protein-selection mode')
    cutoff=float(settings['evalue'])
    if cutoff<=0:raise ValueError('Selection E-value must be positive')
    sources={};fingerprints={}
    for key in ['representative_member_hits','full_hits']:
        path=Path(settings[key]);fingerprints[key]=dict(path=str(path),sha256=sha256(path))
        best={}
        with path.open() as stream:
            reader=csv.DictReader(stream,delimiter='\t')
            if not {'qseqid','sseqid','evalue'}<=set(reader.fieldnames or []):raise ValueError('Selection requires labeled per-protein search hits')
            for row in reader:
                value=float(row['evalue'])
                if value<0:raise ValueError('Negative E-value in selection input')
                if value<cutoff:
                    pair=(row['qseqid'],row['sseqid'])
                    best[pair]=min(value,best.get(pair,float('inf')))
        sources[key]=best
    rep=sources['representative_member_hits'];full=sources['full_hits']
    pairs=rep.keys()|full.keys() if settings['mode']=='search_union' else rep.keys()&full.keys()
    qualified=defaultdict(list)
    for query,protein in pairs:qualified[protein].append((query,rep.get((query,protein)),full.get((query,protein))))
    prefix=tuple(c+'_' for c in cfg['catalogues']);source_ids={q['protein'] for q in entries}
    absent={p for p in qualified if p.startswith(prefix)}-source_ids
    if absent:raise ValueError('Selected proteins lack supplied AA sequences: '+','.join(sorted(absent)))
    selected=[];audit=[]
    for item in entries:
        p=item['protein'];links=sorted(qualified.get(p,[]))
        if links:selected.append(item)
        audit.append(dict(protein_id=p,sra_accession=item['run'],status='selected' if links else 'excluded_by_'+settings['mode'],
                          representative_evalue=min((v[1] for v in links if v[1] is not None),default=''),full_evalue=min((v[2] for v in links if v[2] is not None),default=''),
                          qualifying_query_evalues=json.dumps(links)))
    report=dict(mode=settings['mode'],evalue=cutoff,comparison='strict_less_than',source_proteins=len(entries),selected_proteins=len(selected),
                excluded_proteins=len(entries)-len(selected),source_fingerprints=fingerprints,
                max_selected_representative_evalue=max((v[1] for p in selected for v in qualified[p['protein']] if v[1] is not None),default=None),
                max_selected_full_evalue=max((v[2] for p in selected for v in qualified[p['protein']] if v[2] is not None),default=None))
    return selected,report,audit


def planning(cfg, entries):
    with Path(cfg['presence_tsv']).open() as stream:
        available = {r['sra_accession']: r for r in csv.DictReader(stream, delimiter='\t')}
    selected = {}; blocked = {}; cached = 0; download_bytes = 0
    for run in sorted({r['run'] for r in entries if not r['reason']}):
        receipt = Path(cfg['cache']) / run / 'database.json'
        if receipt.exists():
            selected[run] = 'cached'; cached += 1
        elif available.get(run, {}).get('contigs_status') == 'available':
            selected[run] = 'download'; download_bytes += int(available[run]['contigs_bytes'])
        else:
            state = available.get(run, {}).get('contigs_status', 'not_checked')
            blocked[run] = 'LOGAN_contigs_'+state
    return dict(selected_runs=selected, blocked_runs=blocked, cached_runs=cached,
                new_compressed_download_bytes=download_bytes,
                proteins=len(entries), proteins_with_available_run=sum(r['run'] in selected and not r['reason'] for r in entries),
                invalid_proteins=sum(bool(r['reason']) for r in entries),
                workers=cfg['workers'], threads_per_worker=cfg['threads_per_worker'])


def worker(cfg, job, run, queries, attempt=1):
    """One process handles all proteins from one run, then reuses its scratch files."""
    os.environ['OMP_NUM_THREADS'] = str(cfg['threads_per_worker'])
    if attempt > 1:time.sleep(cfg['run_retry_delay_seconds'])
    # Source configuration is consumed by the established database-cache helper.
    sys.argv += ['--sources-file', cfg['sources_file'], '--defaults-file', cfg['defaults_file']]
    scratch = Path(cfg['output']) / 'workers' / str(os.getpid())
    scratch.mkdir(parents=True, exist_ok=True)
    log_path = scratch / 'worker.log'; started = time.perf_counter(); timings = {}
    db = connect(cfg['mapping_cache'], cfg['sqlite_timeout_seconds'])
    try:
        with log_path.open('w') as log, redirect_stdout(log), redirect_stderr(log):
            args = SimpleNamespace(cache=Path(cfg['cache']), verify_cache=cfg['verify_cache'],
                                   existing_contigs=Path(cfg['existing_contigs'][run]) if run in cfg['existing_contigs'] else None)
            prefix, source, reused = prepare_database(args, run, timings)
            query_path = scratch / 'query.faa'
            with query_path.open('w') as stream:
                for q in queries:stream.write('>'+q['protein']+'\n'+q['sequence']+'\n')
            raw = scratch / 'hits.tsv'
            command = [cfg['tblastn'], '-query', str(query_path), '-db', str(prefix),
                       '-evalue', str(cfg['evalue']), '-num_threads', str(cfg['threads_per_worker']),
                       '-seg', cfg['seg'], '-max_target_seqs', str(cfg['max_target_seqs']),
                       '-outfmt', '6 '+' '.join(FIELDS), '-out', str(raw)]
            before = time.perf_counter()
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
            timings['tblastn_seconds'] = time.perf_counter()-before
            query_map = {q['protein']: q for q in queries}; counts = Counter(); subjects = {}; by_query = defaultdict(set); best = {}
            with raw.open() as stream:
                for h in csv.DictReader(stream, fieldnames=FIELDS, delimiter='\t'):
                    p, s = h['qseqid'], h['sseqid']
                    if p not in query_map or not s.removeprefix('lcl|').startswith(run+'_'):
                        raise ValueError('Hit contains an unexpected query or source-run identifier')
                    if int(h['qlen']) != len(query_map[p]['sequence']):raise ValueError('Query length changed in BLAST')
                    length = int(h['slen'])
                    if s in subjects and subjects[s] != length:raise ValueError('Conflicting subject length')
                    subjects[s] = length; by_query[p].add(s); counts[p] += 1
                    rank = lambda row: (-float(row['bitscore']), float(row['evalue']), -float(row['qcovhsp']))
                    if p not in best or rank(h) < rank(best[p]):best[p] = h
            before = time.perf_counter(); checks = {}
            ids = scratch / 'contig_ids.txt'; ids.write_text(''.join(s+'\n' for s in sorted(subjects)))
            fasta = scratch / 'contigs.fna'
            if subjects:
                subprocess.run([cfg['blastdbcmd'], '-db', str(prefix), '-entry_batch', str(ids), '-outfmt', '%f', '-out', str(fasta)], check=True, stdout=log, stderr=subprocess.STDOUT)
                native = {s.removeprefix('lcl|'): s for s in subjects}
                for header, sequence in fasta_records(fasta):
                    name = header.split()[0].removeprefix('lcl|'); s = native.get(name)
                    if s is None or s in checks or len(sequence) != subjects[s] or set(sequence.upper())-set('ACGTURYSWKMBDHVN'):
                        raise ValueError('Full-contig extraction failed identity/length/alphabet validation')
                    checks[s] = hashlib.sha256(sequence.upper().encode()).hexdigest()
                if set(checks) != set(subjects):raise ValueError('Full-contig extraction is incomplete')
            else:fasta.write_text('')
            timings['extraction_seconds'] = time.perf_counter()-before
            receipt = dict(run=run, attempt=attempt, completed=stamp(), database=str(prefix), database_reused=reused,
                source_url=source['source_url'], source_compressed_sha256=source['compressed_sha256'],
                query_count=len(queries), proteins_with_hits=len(counts), contigs=len(subjects), hsps=sum(counts.values()),
                command=command, query_sha256=sha256(query_path), hits_sha256=sha256(raw), timings_seconds=timings,
                sequence_policy='Uppercase; preserve every stop symbol; no trimming or backtranslation',
                interpretation='Same-run alignment candidates; not authoritative original catalogue parents')
            with db:
                db.execute('DELETE FROM hits WHERE job=? AND run=?', (job, run))
                db.execute('DELETE FROM contigs WHERE job=? AND run=?', (job, run))
                with raw.open() as stream:
                    for i, h in enumerate(csv.DictReader(stream, fieldnames=FIELDS, delimiter='\t')):
                        db.execute('INSERT INTO hits VALUES (?,?,?,?,?,?)', (job, run, h['qseqid'], i, h['sseqid'], json.dumps(h)))
                db.executemany('INSERT INTO contigs VALUES (?,?,?,?,?)', [(job, run, s, subjects[s], checks[s]) for s in sorted(subjects)])
                for q in queries:
                    p = q['protein']; hit = best.get(p)
                    if hit:
                        hit = dict(hit, full_length_exact_protein_match=hit['qseq']==q['sequence'] and hit['sseq']==q['sequence'])
                    db.execute('INSERT OR REPLACE INTO proteins VALUES (?,?,?,?,?,?,?,?,?)',
                        (job, p, run, q['sequence_sha256'], 'candidate_found' if hit else 'no_hit', '', counts[p], len(by_query[p]), json.dumps(hit)))
                timings['total_seconds'] = time.perf_counter()-started
                db.execute('INSERT OR REPLACE INTO runs VALUES (?,?,?,?)', (job, run, 'complete', json.dumps(receipt)))
        if cfg['delete_success_logs']:
            for path in [Path(cfg['cache'])/run/'makeblastdb.log', Path(cfg['cache'])/run/'blastdbcheck.log']:
                path.unlink(missing_ok=True)
        # Scratch paths stay fixed while workers run; truncate, rather than
        # creating a new directory or FASTA for each protein/run.
        for path in scratch.iterdir():
            if path.is_file():path.write_bytes(b'')
        return dict(run=run, status='complete', **{k:receipt[k] for k in ['query_count','proteins_with_hits','contigs','hsps']})
    except Exception as error:
        db.rollback()
        detail = str(error)
        if log_path.exists():
            with log_path.open('rb') as stream:
                stream.seek(0, 2); stream.seek(max(0, stream.tell()-cfg['error_log_tail_bytes']))
                detail += '\n'+stream.read().decode(errors='replace')
        with db:
            db.execute('INSERT OR REPLACE INTO runs VALUES (?,?,?,?)', (job, run, 'failed', json.dumps(dict(error=detail, updated=stamp()))))
            for q in queries:
                db.execute('INSERT OR REPLACE INTO proteins VALUES (?,?,?,?,?,?,?,?,?)',
                    (job, q['protein'], run, q['sequence_sha256'], 'run_failed', detail, 0, 0, 'null'))
        return dict(run=run, status='failed', error=detail)
    finally:db.close()


def status(db, job):
    return dict(updated=stamp(), runs=dict(db.execute('SELECT status,count(*) FROM runs WHERE job=? GROUP BY status', (job,))),
                proteins=dict(db.execute('SELECT status,count(*) FROM proteins WHERE job=? GROUP BY status', (job,))))


def export(cfg, db, job):
    out = Path(cfg['output']); fields = ['protein_id','sra_accession','protein_sha256','status','reason','hsps','matching_contigs','best_hit']
    with (out/'proteins.tsv').open('w') as stream, (out/'unresolved.tsv').open('w') as missing:
        writer = csv.writer(stream, delimiter='\t'); writer.writerow(fields)
        failed = csv.writer(missing, delimiter='\t'); failed.writerow(fields)
        for row in db.execute('SELECT protein,run,sequence_sha256,status,reason,hsps,contigs,best FROM proteins WHERE job=? ORDER BY protein', (job,)):
            writer.writerow(row)
            if row[3] != 'candidate_found':failed.writerow(row)
    with (out/'hits.tsv').open('w') as stream:
        writer = csv.DictWriter(stream, ['sra_accession',*FIELDS], delimiter='\t'); writer.writeheader()
        for run, payload in db.execute('SELECT run,payload FROM hits WHERE job=? ORDER BY run,ordinal', (job,)):
            writer.writerow(dict(sra_accession=run, **json.loads(payload)))
    ids = out/'export_ids.txt'; temporary = out/'export_contigs.fna'; published = out/'matching_full_contigs.fna'
    with Path(str(published)+'.partial').open('w') as destination:
        for (run,) in db.execute('SELECT DISTINCT run FROM contigs WHERE job=? ORDER BY run', (job,)).fetchall():
            expected = {r[0].removeprefix('lcl|'):(r[1],r[2]) for r in db.execute('SELECT contig,length,sha256 FROM contigs WHERE job=? AND run=?', (job,run))}
            ids.write_text(''.join(s+'\n' for s in expected))
            subprocess.run([cfg['blastdbcmd'], '-db', str(Path(cfg['cache'])/run/'db/contigs'), '-entry_batch', str(ids), '-outfmt', '%f', '-out', str(temporary)], check=True)
            seen = set()
            for header, dna in fasta_records(temporary):
                name = header.split()[0].removeprefix('lcl|'); dna = dna.upper()
                if name in seen or expected.get(name) != (len(dna), hashlib.sha256(dna.encode()).hexdigest()):raise ValueError('Export differs from validated full contig')
                seen.add(name); destination.write('>'+name+' source=LOGAN run='+run+' evidence=alignment_candidate\n')
                for start in range(0,len(dna),80):destination.write(dna[start:start+80]+'\n')
            if seen != set(expected):raise ValueError('Incomplete combined export')
    Path(str(published)+'.partial').replace(published)
    ids.unlink(missing_ok=True); temporary.unlink(missing_ok=True)
    return {name:sha256(out/name) for name in ['proteins.tsv','unresolved.tsv','hits.tsv','matching_full_contigs.fna']}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['plan','run'])
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args(argv); cfg = json.loads(args.config.read_text())
    for key in ['workers','threads_per_worker','progress_seconds','sqlite_timeout_seconds','max_target_seqs','error_log_tail_bytes','run_attempts','run_retry_delay_seconds']:
        if cfg[key] <= 0:raise ValueError(key+' must be positive')
    entries, duplicates = inputs(cfg)
    entries,scope,selection_rows=selection(cfg,entries)
    plan = dict(planning(cfg, entries),selection=scope)
    if args.action == 'plan':print(json.dumps(dict(plan, duplicate_input_rows=duplicates), indent=2));return 0
    for tool in ['curl','zstd','makeblastdb','blastdbcheck','blastdbcmd',cfg['tblastn'],cfg['blastdbcmd']]:
        if not shutil.which(tool):raise ValueError('Required executable unavailable: '+tool)
    out = Path(cfg['output']); out.mkdir(parents=True, exist_ok=True)
    Path(cfg['cache']).mkdir(parents=True, exist_ok=True); Path(cfg['mapping_cache']).parent.mkdir(parents=True, exist_ok=True)
    identity = dict(configuration=cfg,input_sha256=sha256(cfg['proteins_tsv']),sources_sha256=sha256(cfg['sources_file']),
                    defaults_sha256=sha256(cfg['defaults_file']),script_sha256=sha256(__file__),
                    cache_helper_sha256=sha256(REPO/'scripts/deepclust/providers/logan/merc_logan_tblastn.py'),
                    tblastn_version=subprocess.check_output([cfg['tblastn'],'-version'],text=True).strip(),
                    blastdbcmd_version=subprocess.check_output([cfg['blastdbcmd'],'-version'],text=True).strip(),selection=scope)
    job = hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
    with (out/'batch.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        request = out/'request.json'
        if request.exists() and json.loads(request.read_text()) != identity:raise ValueError('Resume requires identical inputs, configuration and code')
        save(request, identity); save(out/'plan.json', plan)
        if selection_rows:
            with (out/'selection_audit.tsv').open('w') as stream:
                writer=csv.DictWriter(stream,list(selection_rows[0]),delimiter='\t');writer.writeheader();writer.writerows(selection_rows)
        with (out/'selected_proteins.tsv').open('w') as stream:
            writer=csv.writer(stream,delimiter='\t');writer.writerow(['protein_id','sequence','sra_accession'])
            writer.writerows((q['protein'],q['sequence'],q['run']) for q in entries)
        db = connect(cfg['mapping_cache'], cfg['sqlite_timeout_seconds'])
        try:
            with db:
                db.execute('INSERT OR REPLACE INTO jobs VALUES (?,?)', (job,json.dumps(identity)))
                for q in entries:
                    reason = q['reason'] or plan['blocked_runs'].get(q['run'], '')
                    db.execute('INSERT OR IGNORE INTO proteins VALUES (?,?,?,?,?,?,?,?,?)',
                        (job,q['protein'],q['run'],q['sequence_sha256'],'unavailable' if reason else 'pending',reason,0,0,'null'))
            grouped = defaultdict(list)
            for q in entries:
                if not q['reason'] and q['run'] in plan['selected_runs']:grouped[q['run']].append(q)
            complete = {row[0] for row in db.execute('SELECT run FROM runs WHERE job=? AND status="complete"', (job,))}
            for run in complete:
                receipt=json.loads((Path(cfg['cache'])/run/'database.json').read_text())
                if any(not (Path(cfg['cache'])/run/'db'/f['name']).exists() or (Path(cfg['cache'])/run/'db'/f['name']).stat().st_size != f['bytes'] for f in receipt['database_files']):
                    raise ValueError('Completed run cache changed: '+run)
            save(out/'status.json',status(db,job))
            with ProcessPoolExecutor(max_workers=cfg['workers']) as pool:
                futures={pool.submit(worker,cfg,job,run,qs):(run,1) for run,qs in grouped.items() if run not in complete}
                while futures:
                    done,_ = wait(futures,timeout=cfg['progress_seconds'],return_when=FIRST_COMPLETED)
                    for future in done:
                        run,attempt=futures.pop(future)
                        try:finished=future.result()
                        except Exception as error:
                            finished=dict(run=run,status='failed',error=repr(error))
                            with db:
                                db.execute('INSERT OR REPLACE INTO runs VALUES (?,?,?,?)',(job,run,'failed',json.dumps(dict(error=repr(error)))))
                                db.execute('UPDATE proteins SET status="run_failed",reason=? WHERE job=? AND run=?',(repr(error),job,run))
                        print(json.dumps(dict(finished,attempt=attempt)),flush=True)
                        if finished['status']=='failed' and attempt<cfg['run_attempts']:
                            try:
                                retry=pool.submit(worker,cfg,job,run,grouped[run],attempt+1)
                                futures[retry]=(run,attempt+1)
                                with db:
                                    db.execute('UPDATE runs SET status="retrying" WHERE job=? AND run=?',(job,run))
                                    db.execute('UPDATE proteins SET status="retrying" WHERE job=? AND run=?',(job,run))
                            except RuntimeError:pass  # A broken process pool cannot retry; preserve failure.
                    state=status(db,job);save(out/'status.json',state)
                    if not done:print(json.dumps(state),flush=True)
            output_hashes=export(cfg,db,job)
            result=dict(status(db,job),job=job,output_sha256=output_hashes,duplicate_input_rows=duplicates,
                        candidate_not_authoritative=True,matching_full_contigs=db.execute('SELECT count(*) FROM contigs WHERE job=?',(job,)).fetchone()[0])
            result['status']='finished_with_failures' if result['runs'].get('failed') else 'complete_with_per_protein_outcomes'
            save(out/'summary.json',result);print(json.dumps(result,indent=2),flush=True)
            save(out/'status.json',result)
            if cfg['delete_success_logs']:
                shutil.rmtree(out/'workers',ignore_errors=True)
                if not result['runs'].get('failed'):(out/'batch.log').unlink(missing_ok=True)
            return int(bool(result['runs'].get('failed')))
        finally:db.close()


if __name__=='__main__':raise SystemExit(main())
