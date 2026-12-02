from pathlib import Path
from collections import Counter
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from Bio import SeqIO
import hashlib
P=Path(__file__).resolve().parent
I=P/'inputs'
ref=pd.read_csv(I/'crosswalk.csv')
rows=[]; qc=[]; summ=[]
for arm in ['3p','5p']:
    sets={}
    for tier in ['unique','accessions']:
        fn=I/f'release23.1_{arm}_{tier}_MEGA.fas'
        records={r.id:str(r.seq).upper().replace('T','U') for r in SeqIO.parse(fn,'fasta')}
        n=len(records); length=len(next(iter(records.values())))
        assert len(set(map(len,records.values())))==1 and all(set(s)<=set('ACGU-') for s in records.values())
        ung={k:s.replace('-','') for k,s in records.items()}
        lookup=ref[ref.arm==arm]
        if tier=='unique':
            expected=lookup.drop_duplicates('sequence_id').set_index('sequence_id').sequence_RNA.to_dict()
        else: expected={r.miRNA_name+'_'+r.accession:r.sequence_RNA for r in lookup.itertuples()}
        assert ung==expected,(arm,tier,set(ung)^set(expected))
        assert len(set(ung.values()))==({'3p':51,'5p':54}[arm])
        sets[tier]=records
        qc.append(dict(arm=arm,tier=tier,n=n,alignment_columns=length,distinct_sequences=len(set(ung.values())),min_length=min(map(len,ung.values())),max_length=max(map(len,ung.values())),gap_fraction=sum(s.count('-') for s in records.values())/(n*length),SHA256=hashlib.sha256(fn.read_bytes()).hexdigest()))
        for coordinate,seqs in [('mature_5prime',list(ung.values())),('alignment',list(records.values()))]:
            for i in range(max(map(len,seqs))):
                c=Counter(s[i] for s in seqs if i<len(s) and s[i]!='-'); k=sum(c.values())
                h=-sum((v/k)*np.log2(v/k) for v in c.values()) if k else np.nan
                rows.append(dict(arm=arm,tier=tier,coordinate=coordinate,position=i+1,n_total=n,n_observed=k,occupancy=k/n,A=c['A'],C=c['C'],G=c['G'],U=c['U'],entropy_bits=h,region=('seed' if 2<=i+1<=8 else 'nonseed') if coordinate=='mature_5prime' else 'not_assigned'))
    assert set(sets['unique'].values())==set(sets['accessions'].values())
d=pd.DataFrame(rows); d.to_csv(P/'entropy_per_position.csv',index=False); pd.DataFrame(qc).to_csv(P/'alignment_QC.csv',index=False)
for (arm,tier,coordinate),g in d.groupby(['arm','tier','coordinate']):
    for threshold in [1.0,.8,0.0]:
        v=g[(g.occupancy>=threshold)&(g.n_observed>0)]
        for region,sub in [('all',v)]+([(z,v[v.region==z]) for z in ['seed','nonseed']] if coordinate=='mature_5prime' else []):
            summ.append(dict(arm=arm,tier=tier,coordinate=coordinate,min_occupancy=threshold,region=region,n_positions=len(sub),mean_entropy_bits=sub.entropy_bits.mean(),median_entropy_bits=sub.entropy_bits.median()))
s=pd.DataFrame(summ);s.to_csv(P/'entropy_summary.csv',index=False)
print(pd.DataFrame(qc).to_string(index=False)); print(s[(s.coordinate=='mature_5prime')&(s.min_occupancy.isin([1,.8]))].to_string(index=False))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
for coordinate,name in [('mature_5prime','Figure_6_mature_entropy'),('alignment','Figure_Sx_alignment_entropy')]:
    fig,axs=plt.subplots(2,2,figsize=(8.1,5.6),height_ratios=[3,1],sharex='col',layout='constrained')
    for j,arm in enumerate(['3p','5p']):
        ax=axs[0,j]; occ=axs[1,j]
        for tier,style,color in [('unique','-','#254b54'),('accessions','--','#b87524')]:
            g=d[(d.arm==arm)&(d.tier==tier)&(d.coordinate==coordinate)]
            ax.plot(g.position,g.entropy_bits,style,marker='o' if tier=='unique' else None,markersize=3,linewidth=1.5,color=color,label='Distinct sequences' if tier=='unique' else 'All accessions')
            occ.plot(g.position,g.occupancy,style,color=color,linewidth=1.3)
        if coordinate=='mature_5prime':
            for a in [ax,occ]: a.axvspan(1.5,8.5,color='#d9e5e8',alpha=.65,zorder=0)
            ax.text(5,1.96,'Seed (2–8)',ha='center',va='top',fontsize=9)
        ax.set_ylim(-.04,2.06);ax.set_title(f'{chr(65+j)}   {arm} mature arm',loc='left',fontweight='bold')
        ax.set_yticks([0,.5,1,1.5,2]);ax.grid(axis='y',alpha=.15)
        occ.axhline(.8,color='.5',linestyle=':',linewidth=1);occ.set_ylim(-.03,1.05);occ.set_yticks([0,.5,1]);occ.set_xlabel('Mature nucleotide position (5′ → 3′)' if coordinate=='mature_5prime' else 'Alignment column (1-based)');occ.set_xticks(np.arange(1,g.position.max()+1,2 if coordinate=='mature_5prime' else 4))
        if j==0: ax.set_ylabel('Shannon entropy (bits)');occ.set_ylabel('Occupancy')
        if j==1: ax.legend(loc='upper right' if coordinate=='alignment' else 'lower left',fontsize=8,frameon=False)
    for ext in ['png','pdf','svg']:fig.savefig(P/f'{name}.{ext}',dpi=600)
    plt.close(fig)
