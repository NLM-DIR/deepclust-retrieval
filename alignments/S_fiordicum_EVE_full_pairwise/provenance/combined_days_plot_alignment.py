"""Append the query-column alignment to this experiment's tree PNG, row for row."""
import argparse
import collections
import csv
import json
import math
from pathlib import Path
from Bio import Phylo, SeqIO
from PIL import Image, ImageDraw, ImageFont, PngImagePlugin


def append_alignment(config, directory):
    directory = Path(directory)
    prefix = config['prefix']
    records = list(SeqIO.parse(directory / (prefix+'.a3m'), 'fasta'))
    by_id = {r.id: r for r in records}
    tree = Phylo.read(directory / (prefix+'.tree.nwk'), 'newick')
    tree.ladderize()
    order = [t.name for t in tree.get_terminals()]
    assert len(order) == len(by_id) == len(records) and set(order) == set(by_id)
    query = next(r.id for r in records if 'role=query' in r.description.split())
    second = next((r.id for r in records if 'role=second_query' in r.description.split()), None)
    projected = {name: ''.join(c for c in str(by_id[name].seq) if not c.islower()) for name in order}
    columns = len(projected[query])
    assert all(len(s) == columns for s in projected.values())
    statistics = []
    standard = set('ACDEFGHIKLMNPQRSTVWY')
    consensus_rows = [projected[name] for name in order if name not in (query, second)]
    if config.get('unique_alignment_consensus', False):
        consensus_rows = list(dict.fromkeys(consensus_rows))
    n = len(consensus_rows)
    if not n:
        raise ValueError('No protein rows for consensus')
    for j in range(columns):
        column = [sequence[j] for sequence in consensus_rows]
        counts = collections.Counter(c for c in column if c in standard)
        residue,count = min(counts.items(),key=lambda x:(-x[1],x[0])) if counts else ('-',0)
        covered = sum(c!='-' for c in column);known=sum(counts.values())
        statistics.append(dict(query_position=j+1,query_residue=projected[query][j],
            consensus_residue=residue,consensus_count=count,proteins_total=n,
            covered_proteins=covered,known_residue_count=known,gap_count=n-covered,
            unknown_count=covered-known,consensus_percent_all=100*count/n,
            consensus_percent_known=100*count/known if known else 0,coverage_percent=100*covered/n))
    strongest={r['query_position'] for r in sorted(statistics,key=lambda r:(-r['consensus_count'],r['query_position']))[:10]}
    for r in statistics:r['highlighted_top10']=int(r['query_position'] in strongest)
    stats_path=directory/(prefix+'.conservation.tsv')
    if stats_path.exists():
        with stats_path.open() as h: existing=list(csv.DictReader(h,delimiter='\t'))
        assert existing == [{k:str(v) for k,v in r.items()} for r in statistics], 'Conservation changed'
    else:
        with stats_path.open('w') as h:
            writer=csv.DictWriter(h,fieldnames=list(statistics[0]),delimiter='\t',lineterminator='\n')
            writer.writeheader();writer.writerows(statistics)
    # Match the tree renderer's actual row geometry, including multiline labels.
    metadata_path = directory / (prefix+'.plot_data.json')
    if not metadata_path.exists():
        metadata_path = directory / 'plot_data.json'
    members = {r['protein_id']: r for r in json.loads(metadata_path.read_text())['members']}
    positions = {}; extent = 0
    for name in order:
        row = members.get(name, {})
        lines = 1 + sum(str(row.get(k, '')).count('\n') for k in ('protein_id', 'display_taxonomy', 'protein_name'))
        positions[name] = extent + (lines-1)/2
        extent += lines + .3
    height = max(12, extent*.17+4.6)
    dpi = config.get('render_dpi', min(150, 60000/height))
    pixel_height = int(height*dpi)
    centers = {name: pixel_height-dpi*(1+(height-5.6)*(extent-pos)/(extent+1)) for name,pos in positions.items()}
    row_height = dpi*(height-5.6)*1.3/(extent+1)
    font_dir = Path(config['report_font_dir'])
    font_size = round(18*row_height/25)
    regular = ImageFont.truetype(str(font_dir/'DejaVuSansMono.ttf'), font_size)
    bold = ImageFont.truetype(str(font_dir/'DejaVuSansMono-Bold.ttf'), font_size)
    title = ImageFont.truetype(str(font_dir/'DejaVuSansMono-Bold.ttf'), 21)
    cell = regular.getlength('M')
    target = directory / (prefix+'.tree.png')
    Image.MAX_IMAGE_PIXELS = None
    with Image.open(target) as source:
        base_width = int(source.info.get('tree_panel_width', source.width))
        assert source.height == pixel_height, (source.height, pixel_height)
        assert base_width == int(29*dpi), (base_width, dpi)
        left = base_width+28
        width = left+math.ceil(columns*cell)+30
        image = Image.new('RGB', (width, pixel_height), 'white')
        image.paste(source.crop((0,0,base_width,pixel_height)), (0,0))
    draw = ImageDraw.Draw(image)
    # When reusing a completed tree panel, keep the configured count label
    # consistent with the A3M's ID/accession counting unit.
    if config.get('subject_summary'):
        summary_font = ImageFont.truetype(str(font_dir/'DejaVuSans.ttf'), round(12*dpi/72))
        summary_x = round(.035*base_width)
        draw.rectangle((summary_x-2,round(.63*dpi),base_width-15,round(.98*dpi)),fill='white')
        draw.text((summary_x,round(.68*dpi)),config['subject_summary'],font=summary_font,fill='#425463')
    first = centers[order[0]]-row_height/2
    last = centers[order[-1]]+row_height/2
    # The tree panel scales its DPI to keep very tall images below 60,000 px.
    # Scale the fixed-pixel alignment header to the space above its first row.
    header_scale = min(1.0, (first-20)/390)
    if header_scale < .7:
        raise ValueError('Insufficient space for the alignment header')
    header_y = lambda value: round(value*header_scale)
    top = {int(r['query_position']) for r in statistics if int(r['highlighted_top10'])}
    for j in range(columns):
        if j+1 in top:
            draw.rectangle((left+int(j*cell),first,left+int((j+1)*cell)-1,last),fill='#FFF0B5')
    draw.line((base_width+10,20,base_width+10,last),fill='#CED9DF',width=1)
    draw.text((left,header_y(22)),'ALIGNMENT — FIRST-QUERY POSITIONS',font=title,fill='#17334A')
    captions=[
        'Each row aligns with its tree label; all 186 reference positions are shown.',
        'Teal: consensus matches; gold: ten strongest conserved columns.',
        ('Unique protein lines; queries excluded. Lowercase insertions remain in A3M.' if config.get('unique_alignment_consensus', False) else ('Both queries excluded from consensus. Lowercase insertions remain in A3M.' if second is not None else 'Query excluded from consensus. Lowercase insertions remain in A3M.')),
        'Consensus dash: no standard amino acid observed in that column.',
        ('Grey bars: coverage; teal bars: consensus frequency among unique lines.' if config.get('unique_alignment_consensus', False) else 'Grey bars: coverage; teal bars: consensus frequency among all proteins.')
    ]
    for i,text in enumerate(captions):
        draw.text((left,header_y(60+i*23)),text,font=regular,fill='#243440')
    chart_top,chart_bottom=header_y(190),header_y(270)
    for fraction in (0,.5,1):
        yy=chart_bottom-(chart_bottom-chart_top)*fraction
        draw.line((left,yy,left+columns*cell,yy),fill='#CED9DF')
    for j,r in enumerate(statistics):
        n=int(r['proteins_total']); x0=left+int(j*cell);x1=left+int((j+1)*cell)-1
        draw.rectangle((x0,chart_bottom-(chart_bottom-chart_top)*int(r['covered_proteins'])/n,x1,chart_bottom),fill='#D5DEE3')
        freq=int(r['consensus_count'])/n
        if freq:draw.rectangle((x0+2,chart_bottom-(chart_bottom-chart_top)*freq,max(x0+2,x1-2),chart_bottom),fill='#299A92')
    for level in range(3):
        digits=''.join(str(j).rjust(3)[level] for j in range(1,columns+1))
        draw.text((left,header_y(284+level*20)),digits,font=regular,fill='#536574')
    draw.text((left,header_y(345)),''.join('^' if j in top else ' ' for j in range(1,columns+1)),font=bold,fill='#956500')
    draw.text((left,header_y(370)),''.join(r['consensus_residue'] for r in statistics),font=bold,fill='#007F78')
    assert first > header_y(390), first
    standard=set('ACDEFGHIKLMNPQRSTVWY')
    glyph_bbox=regular.getbbox('M')
    text_offset=(glyph_bbox[1]+glyph_bbox[3])/2
    for i,name in enumerate(order):
        center=centers[name];y0=round(center-row_height/2);y1=round(center+row_height/2)-1
        sequence=projected[name]
        if name in (query,second):
            draw.rectangle((base_width,y0,width-20,y1),fill='#FFE680' if name==query else '#EADCF8')
        for j,residue in enumerate(sequence):
            r=statistics[j]
            if residue in standard and residue==r['consensus_residue']:
                strength=.12+.65*int(r['consensus_count'])/int(r['proteins_total'])
                color=tuple(round(255*(1-strength)+base*strength) for base in (30,157,147))
                draw.rectangle((left+int(j*cell),y0,left+int((j+1)*cell)-1,y1),fill=color)
        face=bold if name in (query,second) else regular
        draw.text((left,center-text_offset),''.join('-' if c=='-' else ' ' for c in sequence),font=face,fill='#ABB8C2')
        draw.text((left,center-text_offset),''.join(' ' if c=='-' else c for c in sequence),font=face,fill='#8E001A' if name==query else '#7B1FA2' if name==second else '#243440')
    info=PngImagePlugin.PngInfo()
    info.add_text('tree_panel_width',str(base_width))
    info.add_text('alignment_rows',str(len(order)))
    info.add_text('alignment_columns',str(columns))
    info.add_text('alignment_geometry','Same y coordinates as tree tips; no image stretching')
    temporary=target.with_suffix('.pending.png')
    image.save(temporary,pnginfo=info,optimize=False)
    temporary.replace(target)
    print(json.dumps({'output':str(target),'dimensions':[width,pixel_height],'rows':len(order),'columns':columns,'query_centers':{q:centers[q] for q in (query,second) if q is not None},'tree_panel_width':base_width,'row_height':row_height},indent=2),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--directory',type=Path,required=True)
    args=parser.parse_args()
    append_alignment(json.loads(args.config.read_text()),args.directory)

if __name__=='__main__':main()
