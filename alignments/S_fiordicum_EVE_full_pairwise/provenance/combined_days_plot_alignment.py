"""Render the full query-position alignment in the displayed tree's row order."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
from Bio import Phylo, SeqIO
from PIL import Image, ImageDraw, ImageFont


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    directory = Path(config['output'])
    prefix = config['prefix']
    path = directory / (prefix+'.a3m')
    records = list(SeqIO.parse(path, 'fasta'))
    by_id = {r.id: r for r in records}
    assert len(by_id) == len(records), 'Duplicate alignment IDs'
    queries = [r.id for r in records if 'role=query' in r.description]
    assert len(queries) == 1
    query = queries[0]
    secondary = [r.id for r in records if 'role=second_query' in r.description]
    assert len(secondary)==1
    second_query=secondary[0];excluded_queries={query,second_query}
    new_ids={r.id for r in records if 'NEW=1' in r.description}
    tree = Phylo.read(config.get('alignment_tree_path', str(directory / (prefix+'.tree.nwk'))), 'newick')
    tree.ladderize()  # Exactly the operation used by the tree PNG renderer.
    order = [t.name for t in tree.get_terminals()]
    if config.get('alignment_allow_tree_subset', False):
        assert set(by_id) <= set(order), 'Alignment contains IDs absent from the ordering tree'
        order = [name for name in order if name in by_id]
    assert len(order) == len(set(order)) == len(records) and set(order) == set(by_id)
    original = {r.id: (r.description, str(r.seq)) for r in records}
    with path.open('w') as handle:
        for name in order:
            handle.write('>' + by_id[name].description + '\n' + str(by_id[name].seq) + '\n')
    reread = list(SeqIO.parse(path, 'fasta'))
    assert [r.id for r in reread] == order
    assert {r.id: (r.description, str(r.seq)) for r in reread} == original
    projected = {name: ''.join(c for c in str(by_id[name].seq) if not c.islower()) for name in order}
    width = len(projected[query]); n = len(order)-2
    assert all(len(row) == width for row in projected.values())
    standard = set('ACDEFGHIKLMNPQRSTVWY')
    statistics = []
    for j in range(width):
        column = [projected[name][j] for name in order if name not in excluded_queries]
        counts = collections.Counter(c for c in column if c in standard)
        residue, count = min(counts.items(), key=lambda x: (-x[1], x[0])) if counts else ('-', 0)
        covered = sum(c != '-' for c in column); known = sum(counts.values())
        statistics.append({'query_position': j+1, 'query_residue': projected[query][j],
            'consensus_residue': residue, 'consensus_count': count, 'proteins_total': n,
            'covered_proteins': covered, 'known_residue_count': known,
            'gap_count': n-covered, 'unknown_count': covered-known,
            'consensus_percent_all': 100*count/n,
            'consensus_percent_known': 100*count/known if known else 0,
            'coverage_percent': 100*covered/n})
    top = {r['query_position'] for r in sorted(statistics, key=lambda r: (-r['consensus_count'], r['query_position']))[:10]}
    for r in statistics:r['highlighted_top10'] = int(r['query_position'] in top)
    with (directory/(prefix+'.conservation.tsv')).open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(statistics[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(statistics)
    font_root = Path(config['report_font_dir'])
    row_height=min(25,(60000-460)//len(order));font_size=round(18*row_height/25)
    regular = ImageFont.truetype(str(font_root/'DejaVuSansMono.ttf'), font_size)
    bold = ImageFont.truetype(str(font_root/'DejaVuSansMono-Bold.ttf'), font_size)
    title = ImageFont.truetype(str(font_root/'DejaVuSansMono-Bold.ttf'), 28)
    cell = regular.getlength('M'); left = 40; first_row = 420
    labels = {name: ('QUERY 1: ' if name == query else 'QUERY 2 [motif exempt]: ' if name==second_query else '[NEW] ' if name in new_ids else '') + name for name in order}
    label_x = left + math.ceil(width*cell) + 32
    pixels_w = label_x + math.ceil(max(regular.getlength(s) for s in labels.values())) + 40
    pixels_h = first_row + len(order)*row_height + 40
    image = Image.new('RGB', (pixels_w, pixels_h), 'white'); draw = ImageDraw.Draw(image)
    dark = '#243440'; teal = '#007F78'; gold = '#FFF0B5'
    draw.text((left, 22), f'{n:,} proteins + both queries — first-query alignment', font=title, fill='#17334A')
    order_caption = 'Rows retain their relative order in the gap-free GDNQ tree.' if config.get('alignment_allow_tree_subset', False) else 'Rows match the displayed tree exactly.'
    captions = [f'{order_caption} Query 1: row {order.index(query)+1:,} (yellow); query 2: row {order.index(second_query)+1:,} (lavender).',
        'Teal: consensus matches, shaded by frequency among all proteins. Gold: ten strongest columns.',
        f'Both queries excluded from counts. Gaps and unknown symbols reduce conservation. Lowercase insertions hidden only in PNG.']
    for j, text in enumerate(captions):draw.text((left, 68+j*27), text, font=regular, fill=dark)
    if config.get('alignment_filter_caption'):
        draw.text((left, 150), config['alignment_filter_caption'], font=regular, fill='#8E001A')
    chart_top, chart_bottom = 174, 278
    for fraction in [0, .5, 1]:
        yy = chart_bottom-(chart_bottom-chart_top)*fraction
        draw.line((left, yy, left+width*cell, yy), fill='#CED9DF', width=1)
        draw.text((label_x, yy-9), f'{int(100*fraction)}%', font=regular, fill='#637580')
    for j, item in enumerate(statistics):
        x0 = left+int(j*cell); x1 = left+int((j+1)*cell)-1
        if j+1 in top:draw.rectangle((x0, chart_top, x1, pixels_h-30), fill=gold)
        cov = item['covered_proteins']/n; freq = item['consensus_count']/n
        draw.rectangle((x0, chart_bottom-int(104*cov), x1, chart_bottom), fill='#D5DEE3')
        if freq:draw.rectangle((x0+2, chart_bottom-int(104*freq), max(x0+2,x1-2), chart_bottom), fill='#299A92')
    draw.text((label_x+70, 192), 'Grey: coverage', font=regular, fill='#637580')
    draw.text((label_x+70, 222), 'Teal: consensus / all proteins', font=regular, fill=teal)
    for level in range(3):
        digits = ''.join(str(j).rjust(3)[level] for j in range(1, width+1))
        draw.text((left, 294+level*21), digits, font=regular, fill='#536574')
    marks = ''.join('^' if j in top else ' ' for j in range(1, width+1))
    draw.text((left, 357), marks, font=bold, fill='#956500')
    consensus = ''.join(r['consensus_residue'] for r in statistics)
    draw.text((left, 386), consensus, font=bold, fill=teal)
    draw.text((label_x, 386), 'CONSENSUS / PROTEIN ACCESSION', font=bold, fill=teal)
    # Every row has a monospaced sequence first and its exact accession second.
    for i, name in enumerate(order):
        yy = first_row+i*row_height; row = projected[name]
        if name in excluded_queries:
            draw.rectangle((left-5, yy-2, pixels_w-25, yy+row_height-1), fill='#FFE680' if name==query else '#EADCF8', outline='#B48700' if name==query else '#7B1FA2', width=2)
        else:
            for j, residue in enumerate(row):
                info = statistics[j]
                if residue in standard and residue == info['consensus_residue']:
                    strength = .12+.65*info['consensus_count']/n
                    rgb = tuple(round(255*(1-strength)+base*strength) for base in (30, 157, 147))
                    draw.rectangle((left+int(j*cell), yy, left+int((j+1)*cell)-1, yy+row_height-1), fill=rgb)
            if i % 10 == 9:draw.line((left, yy+row_height-1, pixels_w-25, yy+row_height-1), fill='#E2E8EC')
        face = bold if name in excluded_queries else regular
        draw.text((left, yy), ''.join('-' if c == '-' else ' ' for c in row), font=face, fill='#ABB8C2')
        draw.text((left, yy), ''.join(' ' if c == '-' else c for c in row), font=face, fill='#8E001A' if name == query else '#7B1FA2' if name==second_query else dark)
        draw.text((label_x, yy), labels[name], font=face, fill='#8E001A' if name == query else '#7B1FA2' if name==second_query else dark)
    image.save(directory/(prefix+'.alignment.png'), optimize=False)
    print(json.dumps({'proteins': n, 'rows': len(order), 'query_row': order.index(query)+1, 'second_query_row':order.index(second_query)+1,
        'columns': width, 'tree_order_verified': True, 'headers_and_sequences_unchanged': True,
        'top10_query_positions': sorted(top), 'png_pixels': [pixels_w, pixels_h],
        'row_order_sha256': hashlib.sha256(('\n'.join(order)+'\n').encode()).hexdigest()}, indent=2), flush=True)

if __name__ == '__main__':
    main()
