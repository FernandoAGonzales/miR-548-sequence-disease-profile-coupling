#!/usr/bin/env python3
"""Render independent deduplicated MUSCLE alignments; no realignment or row deletion."""
from pathlib import Path
from collections import Counter, defaultdict
import argparse, csv, json, hashlib, zipfile
from lxml import etree as E
import cairosvg
from PIL import Image
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

NS='http://www.w3.org/2000/svg'; Q=lambda t:f'{{{NS}}}{t}'
COL={'A':'#64f73f','U':'#3c88ee','G':'#eb413c','C':'#ffb340'}
LOGO={'A':'#278b20','U':'#2264bf','G':'#bb2525','C':'#9e5800'}

def fasta(p):
    rows=[]
    for l in p.read_text().splitlines():
        if l.startswith('>'): rows.append([l[1:].strip(),''])
        elif l.strip(): rows[-1][1]+=l.strip().upper().replace('T','U')
    return rows

def node(parent,tag,**attr): return E.SubElement(parent,Q(tag),{k.replace('_','-'):str(v) for k,v in attr.items()})
def txt(parent,x,y,s,size=12,anchor='start',font='DejaVu Sans',bold=False,**attrs):
    t=node(parent,'text',x=x,y=y,font_family=font,font_size=size,text_anchor=anchor,fill='#141414',font_weight='bold' if bold else 'normal',**attrs);t.text=str(s);return t

def runs(cols):
    r=[]
    for c in cols:
        if not r or c!=r[-1][-1]+1:r.append([c])
        else:r[-1].append(c)
    return r

def rect(parent,x,y,w,h,c,**attrs):return node(parent,'rect',x=x,y=y,width=w,height=h,fill=c,**attrs)

def glyph(parent,n,x,y,w,h):
    if h<0.02:return
    p=TextPath((0,0),n,size=1,prop=FontProperties(family='DejaVu Sans',weight='bold'))
    b=p.get_extents(); d=' '.join('M'+' L'.join(f'{a:.5f},{z:.5f}' for a,z in poly)+' Z' for poly in p.to_polygons())
    sx=w/b.width;sy=h/b.height
    node(parent,'path',d=d,fill=LOGO[n],fill_rule='evenodd',transform=f'translate({x:.5f},{y:.5f}) scale({sx:.5f},{-sy:.5f}) translate({-b.xmin:.5f},{-b.ymin:.5f})')

def save_svg(root,p):E.ElementTree(root).write(str(p),encoding='UTF-8',xml_declaration=True)
def csvout(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    a=argparse.ArgumentParser();a.add_argument('--input',type=Path,default=Path('/mnt/data'));a.add_argument('--output',type=Path,default=Path('/mnt/data/miR548_Fig4_unique_supplement'));a=a.parse_args();base=a.input;out=a.output;out.mkdir(exist_ok=True,parents=True)
    ref={tuple(h.split()[:2]):s for h,s in fasta(base/'mature.fa') if h.startswith('hsa-miR-548')}
    assert len(ref)==112
    cross={r['Sequence ID']:r for r in csv.DictReader((base/'miR548_optionB/unique_sequence_crosswalk.csv').open()) if r['Reference']=='release23.1' and r['Arm subset'] in ('3p','5p')}
    data={}; mappings=[]; coldata=[]; qc={}
    cell=9.5; step=17; label=260; margin=14; top=50; gap=28
    for arm,n_expected,L_expected in [('3p',51,35),('5p',54,41)]:
        rows=fasta(base/f'release23.1_{arm}_unique_MEGA.fas'); acc=fasta(base/f'release23.1_{arm}_accessions_MEGA.fas'); byseq=defaultdict(list)
        for h,s in acc:
            name,mid=h.rsplit('_',1); assert ref[(name,mid)]==s.replace('-',''); byseq[s.replace('-','')].append((name,mid))
        assert len(rows)==n_expected and len(byseq)==n_expected and {len(s) for _,s in rows}=={L_expected}
        assert len(set(h for h,_ in rows))==n_expected and len(set(s.replace('-','') for _,s in rows))==n_expected
        assert set(s.replace('-','') for _,s in rows)==set(byseq)
        records=[]
        for h,s in rows:
            u=s.replace('-',''); members=byseq[u]; c=cross[h]; assert c['RNA']==u and int(c['Number of records'])==len(members) and set(c['Original FASTA headers'].split('; '))=={' '.join(x) for x in members}
            cols=[j for j,nt in enumerate(s) if nt!='-'][1:8]; assert len(cols)==7 and ''.join(s[j] for j in cols)==u[1:8]
            records.append((h,s,members,cols));
            for name,mid in members: mappings.append(dict(arm=arm,sequence_id=h,miRNA_name=name,accession=mid,sequence_RNA=u,seed_RNA=u[1:8],seed_alignment_columns_1based=';'.join(str(j+1) for j in cols),group_size=len(members)))
        n=len(rows); L=L_expected; stats=[]
        for j in range(L):
            cnt=Counter(s[j] for _,s in rows); obs=n-cnt['-']; m=max(cnt[b] for b in COL); leaders=[b for b in COL if cnt[b]==m] if obs else []
            stats.append((cnt,obs,leaders));coldata.append(dict(arm=arm,column=j+1,n_unique=n,non_gap=obs,gaps=n-obs,occupancy_fraction=obs/n,A=cnt['A'],U=cnt['U'],G=cnt['G'],C=cnt['C'],consensus=';'.join(leaders) if leaders else '-',majority_fraction_among_non_gap=m/obs if obs else ''))
        data[arm]=(records,stats,L)
        qc[arm]=dict(unique_sequences=n,accession_records=len(acc),alignment_columns=L,alignment_cells=n*L,seed_residues=n*7,bracket_segments=sum(len(runs(c)) for _,_,_,c in records),gaps_marked=0,duplicate_groups=sum(len(m)>1 for _,_,m,_ in records),reference_accessions_verified=len(acc),nongap=sum(x[1] for x in stats),columns_at_least_80pct=sum(x[1]/n>=.8 for x in stats))
    assert len(mappings)==112 and len({r['accession'] for r in mappings})==112
    widths={arm:label+cell*L for arm,(_,_,L) in data.items()}; bottom=top+max(len(r) for r,_,_ in data.values())*step+126; H=bottom+66; W=2*margin+sum(widths.values())+gap; mm=180; hm=H/W*mm
    root=E.Element(Q('svg'),nsmap={None:NS},width=f'{mm}mm',height=f'{hm:.6f}mm',viewBox=f'0 0 {W} {H}');rect(root,0,0,W,H,'white')
    x=margin
    for letter,arm in [('A','3p'),('B','5p')]:
        records,stats,L=data[arm]; n=len(records); g=node(root,'g',id=f'panel-{arm}',transform=f'translate({x},0)');txt(g,0,19,f'{letter}  miR-548-{arm} | {n} distinct sequences, {L} columns',15,bold=True);txt(g,0,38,'Sequence ID / representative miRNA',11,bold=True)
        for j in range(L):
            if ((j+1)%5==0 and L-(j+1)>=3) or j==0 or j==L-1:txt(g,label+(j+.5)*cell,39,j+1,10,'middle','DejaVu Sans Mono')
        for i,(h,s,members,cols) in enumerate(records):
            y=top+i*step; rr=node(g,'g',data_sequence_id=h); name=members[0][0].replace('hsa-',''); suffix=f' +{len(members)-1}' if len(members)>1 else ''
            txt(rr,0,y+11,h.rsplit('_',1)[1],11,font='DejaVu Sans Mono');txt(rr,64,y+11,name+suffix,12,font='DejaVu Sans Mono')
            for j,nt in enumerate(s):
                xx=label+j*cell
                if nt!='-':rect(rr,xx,y,cell,13,COL[nt])
                txt(rr,xx+cell/2,y+10.6,nt,11,'middle','DejaVu Sans Mono',data_column=j+1)
            for run in runs(cols):
                xx=label+run[0]*cell+.55; xx1=label+(run[-1]+1)*cell-.55
                node(rr,'path',d=f'M{xx:.2f},{y+12.7:.2f} V{y+15.2:.2f} H{xx1:.2f} V{y+12.7:.2f}',fill='none',stroke='#141414',stroke_width=1.05,data_seed_columns=','.join(str(j+1) for j in run))
        y=top+n*step+20;txt(g,label-9,y+29,'Frequency logo',12,'end');txt(g,label-9,y+48,'Consensus',12,'end');txt(g,label-9,y+90,'Occupancy',12,'end')
        for j,(cnt,obs,leaders) in enumerate(stats):
            xx=label+j*cell; base_y=y+34
            if obs:
                for nt in sorted(COL,key=lambda z:(cnt[z],z)):
                    h=32*cnt[nt]/obs;glyph(g,nt,xx+.7,base_y,cell-1.4,h);base_y-=h
            txt(g,xx+cell/2,y+48,leaders[0] if len(leaders)==1 else ('+' if leaders else '-'),11,'middle','DejaVu Sans Mono')
            rect(g,xx+.2,y+102-38*obs/n,cell-.4,38*obs/n,'#9a9a9a')
        node(g,'line',x1=label,y1=y+102,x2=label+cell*L,y2=y+102,stroke='#454545',stroke_width=.7)
        txt(g,label+cell*L+4,y+70,'',9)
        x+=widths[arm]+gap
    node(root,'path',d=f'M{margin},{bottom+4} V{bottom+10} H{margin+27} V{bottom+4}',fill='none',stroke='#141414',stroke_width=1.4);txt(root,margin+35,bottom+10,'Canonical seed (mature nt 2–8); alignment gaps excluded.',13)
    x=margin
    for nt,col in COL.items():rect(root,x,bottom+19,15,15,col);txt(root,x+7.5,bottom+31,nt,11,'middle');x+=25
    txt(root,x+3,bottom+31,'-  Alignment gap   |   +  Tied consensus   |   +n after name: additional identical accessions',12)
    txt(root,margin,bottom+51,'Frequency logo: nucleotide proportions among non-gap residues. Occupancy: non-gap fraction (0–100%). Full accession mapping supplied separately.',12)
    p=out/'Supplementary_Figure_unique_alignments.svg';save_svg(root,p)
    # Validate serialized figure text and bracket annotations, not just the source arrays.
    svg=E.parse(str(p)).getroot()
    for arm,(records,_,L) in data.items():
        group=svg.find(f"{Q('g')}[@id='panel-{arm}']"); rr=[r for r in group.findall(Q('g')) if r.get('data-sequence-id')]
        assert len(rr)==len(records)
        for r,(sid,s,_,cols) in zip(rr,records):
            assert r.get('data-sequence-id')==sid
            letters=[t for t in r.findall(Q('text')) if t.get('data-column')];assert ''.join(t.text for t in letters)==s and [int(t.get('data-column')) for t in letters]==list(range(1,L+1))
            actual=[int(c)-1 for path in r.findall(Q('path')) for c in path.get('data-seed-columns').split(',')];assert actual==cols and all(s[j]!='-' for j in actual)
    cairosvg.svg2pdf(url=str(p),write_to=str(p.with_suffix('.pdf')))
    cairosvg.svg2png(url=str(p),write_to=str(p.with_suffix('.png')),output_width=round(mm/25.4*600),output_height=round(hm/25.4*600))
    with Image.open(p.with_suffix('.png')) as im:im.save(p.with_suffix('.png'),dpi=(600,600))
    cairosvg.svg2png(url=str(p),write_to=str(out/'Supplementary_Figure_preview.png'),output_width=1500)
    csvout(out/'unique_sequence_accession_seed_crosswalk.csv',mappings);csvout(out/'unique_alignment_column_metrics.csv',coldata)
    qc['layout']=dict(width_mm=mm,height_mm=hm,style='discontinuous lower brackets; frequency logo and fractional occupancy calculated directly; independently aligned unique datasets');(out/'QC.json').write_text(json.dumps(qc,indent=2)+'\n');print(json.dumps(qc,indent=2))
if __name__=='__main__':main()
