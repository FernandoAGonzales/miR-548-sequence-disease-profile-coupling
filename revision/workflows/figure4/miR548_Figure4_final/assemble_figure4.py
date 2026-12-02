#!/usr/bin/env python3
"""Combine verified lower-bracket Jalview SVGs without changing alignment cells."""
from pathlib import Path
from collections import Counter
from copy import deepcopy
from lxml import etree as E
import argparse, json, hashlib, zipfile, math
import cairosvg
from PIL import Image
NS='http://www.w3.org/2000/svg'
Q=lambda t:f'{{{NS}}}{t}'

def read_fasta(p):
    rows=[]
    for line in p.read_text().splitlines():
        if line.startswith('>'): rows.append([line[1:].strip(),''])
        elif line.strip(): rows[-1][1]+=line.strip().upper().replace('T','U')
    return rows

def check(svg, rows):
    labels=[]; cells={}
    for g in svg.findall(Q('g')):
        tr=g.get('transform','')
        if tr=='matrix(1,0,0,1,0,21)': labels.extend(t.text for t in g.findall(Q('text')) if t.text and 'MIMAT' in t.text)
        if tr=='matrix(1,0,0,1,274,21)':
            for t in g.findall(Q('text')):
                if t.text and len(t.text)==1 and t.text in 'AUCG-':
                    x,y=int(t.get('x')),int(t.get('y')); assert x%7==0 and (y-14)%17==0
                    k=((y-14)//17,x//7); assert k not in cells; cells[k]=t.text
    assert labels==[a for a,_ in rows]
    assert cells=={(i,j):c for i,(_,s) in enumerate(rows) for j,c in enumerate(s)}
    expected={a.rsplit('_',1)[1]:[j+1 for j,c in enumerate(s) if c!='-'][1:8] for a,s in rows}
    marks={a:[] for a in expected}
    layer=svg.find(f"{Q('g')}[@id='canonical-seed-brackets']")
    for p in layer:
        a=p.get('data-accession'); cols=list(map(int,p.get('data-columns').split(',')))
        assert cols==list(range(cols[0],cols[-1]+1)); marks[a].extend(cols)
        i=next(i for i,(n,_) in enumerate(rows) if n.rsplit('_',1)[1]==a)
        x0=274+7*(cols[0]-1)+.35; x1=274+7*cols[-1]-.35; y0=21+17*i
        assert p.get('d')==f'M{x0:.2f},{y0+13.9:.2f} V{y0+16.2:.2f} H{x1:.2f} V{y0+13.9:.2f}'
    assert {a:sorted(c) for a,c in marks.items()}==expected and all(len(c)==7 for c in marks.values())
    return dict(records=len(rows),columns=len(rows[0][1]),cells=len(cells),seed_residues=sum(map(len,marks.values())),segments=len(layer),gaps_marked=0)

def text(root,x,y,s,size=12,bold=False):
    el=E.SubElement(root,Q('text'),x=str(x),y=str(y),fill='#111111',attrib={'font-family':'sans-serif','font-size':str(size),'font-weight':'bold' if bold else 'normal'});el.text=s

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=Path('/mnt/data'));ap.add_argument('--output',type=Path,default=Path('/mnt/data/miR548_Figure4_final'));a=ap.parse_args(); base=a.input;out=a.output;out.mkdir(exist_ok=True,parents=True)
    panels=[];qc={}
    for letter,arm,num in [('A','3p',53),('B','5p',59)]:
        name=f'Fig4{letter}_{arm}_{num}_E2_lower_brackets.svg'; p=base/'miR548_seed_bracket_alternatives'/name
        source=E.parse(str(p)).getroot(); panel=deepcopy(source.find(Q('svg'))); rows=read_fasta(base/f'release23.1_{arm}_accessions_MEGA.fas');qc[letter]=check(panel,rows);panels.append((letter,arm,panel,rows))
    # Same scale for both panels. Keep annotation tracks directly below respective rows.
    margin=18; gap=28; top=39; w=2*margin+gap+sum(int(p.get('width')) for _,_,p,_ in panels); panel_h=max(int(p.get('height')) for _,_,p,_ in panels);h=top+panel_h+71
    physical_width=180;physical_height=h/w*physical_width
    root=E.Element(Q('svg'),nsmap={None:NS},width=f'{physical_width}mm',height=f'{physical_height:.6f}mm',viewBox=f'0 0 {w} {h}')
    E.SubElement(root,Q('rect'),x='0',y='0',width=str(w),height=str(h),fill='white')
    x=margin
    for letter,arm,panel,rows in panels:
        text(root,x,25,f'{letter}  miR-548-{arm}  |  {len(rows)} records, {len(rows[0][1])} alignment positions',16,True)
        panel.set('x',str(x));panel.set('y',str(top)); panel.set('id',f'panel-{letter}')
        # Avoid duplicate group identifiers in the combined XML; source panels are otherwise identical.
        panel.find(f"{Q('g')}[@id='canonical-seed-brackets']").set('id',f'canonical-seed-brackets-{letter}')
        root.append(panel); x+=int(panel.get('width'))+gap
    y=top+panel_h+20
    E.SubElement(root,Q('path'),d=f'M{margin},{y-7} V{y} H{margin+23} V{y-7}',fill='none',stroke='#141414',attrib={'stroke-width':'1.4'})
    text(root,margin+32,y,'Canonical seed (mature nucleotides 2–8); alignment gaps excluded.',13)
    x=margin;yy=y+18
    for nt,color in [('A','#64f73f'),('U','#3c88ee'),('G','#eb413c'),('C','#ffb340')]:
        E.SubElement(root,Q('rect'),x=str(x),y=str(yy),width='15',height='15',fill=color)
        text(root,x+3,yy+12,nt,11);x+=25
    text(root,x+3,yy+12,'-  Alignment gap',12)
    text(root,x+138,yy+12,'Consensus: gaps ignored  |  Occupancy: non-gap observations per column',12)
    target=out/'Figure_4_miR548_lower_brackets.svg';E.ElementTree(root).write(str(target),encoding='UTF-8',xml_declaration=True)
    # Verify serialized data and marker layer preserved exactly after layout.
    final=E.parse(str(target)).getroot()
    for letter,arm,panel,rows in panels:
        p=deepcopy(final.find(f"{Q('svg')}[@id='panel-{letter}']"));p.find(f"{Q('g')}[@id='canonical-seed-brackets-{letter}']").set('id','canonical-seed-brackets');assert check(p,rows)==qc[letter]
    cairosvg.svg2pdf(url=str(target),write_to=str(target.with_suffix('.pdf')))
    png=target.with_suffix('.png');cairosvg.svg2png(url=str(target),write_to=str(png),output_width=round(physical_width/25.4*600),output_height=round(physical_height/25.4*600))
    with Image.open(png) as im: im.save(png,dpi=(600,600))
    cairosvg.svg2png(url=str(target),write_to=str(out/'Figure_4_preview.png'),output_width=1400)
    qc.update({'layout':'side-by-side, equal scale; source tracks retained below each alignment','width_mm':physical_width,'height_mm':physical_height,'PNG_dpi':600})
    (out/'QC.json').write_text(json.dumps(qc,indent=2)+'\n')
    print(json.dumps(qc,indent=2))
if __name__=='__main__':main()
