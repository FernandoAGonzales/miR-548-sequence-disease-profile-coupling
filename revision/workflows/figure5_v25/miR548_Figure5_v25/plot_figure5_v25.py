from pathlib import Path
from collections import defaultdict
from itertools import combinations
import json, math
import pandas as pd
from Bio import Phylo
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

base=Path(__file__).resolve().parent; inp=base/'inputs'
matplotlib.rcParams.update({'svg.fonttype':'none','pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':6.5,'savefig.facecolor':'white'})
t=Phylo.read(inp/'all_unique_105_ML_T92_AllSites_SPR5_NJ_BS2000_Original.nwk','newick')
cross0=pd.read_csv(inp/'S4_Tip_crosswalk.csv').query("Dataset=='all_unique'").set_index('Tree ID')
clinical=pd.read_csv(inp/'Clinical_edges_reconciled_v24.csv')
def broad(tier):
 m=pd.read_csv(inp/f'{tier}_broad_all105_tips.csv').set_index('Tree ID',drop=False)
 m['All names']=cross0['All names'];m['All MIMATs']=cross0['All MIMATs'];m['Arm']=cross0['Annotated arm']
 labels=clinical[clinical[tier]==1].groupby('Tree ID')['Mapped names'].agg(lambda x:'; '.join(sorted(set(x))))
 m['Evidence labels']=labels.reindex(m.index).fillna('')
 return m
q=broad('Qualified'); e=broad('Expanded')
cross=pd.read_csv(inp/'S4_Tip_crosswalk.csv').query("Dataset=='all_unique'").set_index('Tree ID')
side=set(pd.read_csv(inp/'Arm_bipartitions.csv').iloc[0]['Side A IDs'].split('; '))
cats=['Cancer','Infectious','Inflammatory','Autoimmune']; tips={c.name:c for c in t.get_terminals()}; universe=set(tips)
assert len(tips)==105 and set(q.index)==set(e.index)==set(cross.index)==universe
assert q.index.is_unique and e.index.is_unique and cross.index.is_unique
for col,c2 in [('All names','All names'),('All MIMATs','All MIMATs'),('Arm','Annotated arm')]:
 assert all(q.loc[i,col]==e.loc[i,col]==cross.loc[i,c2] for i in universe)
assert (q[cats].isin([0,1])).all().all() and (e[cats].isin([0,1])).all().all() and (q[cats]<=e[cats]).all().all()
assert q[cats].sum().sum()==21 and e[cats].sum().sum()==39
# Unrooted adjacency, edge length + support from original Newick. Insert a display-only root at midpoint of arm split.
g=defaultdict(list); arm_edge=None; supported=[]
for p in t.find_clades():
 for c in p.clades:
  l=c.branch_length; assert l is not None and l>=0
  s=None if c.confidence is None else c.confidence*100
  g[p].append((c,l,s));g[c].append((p,l,s))
  ds={z.name for z in c.get_terminals()}
  if ds==side or universe-ds==side: arm_edge=(p,c,l,s,ds==side)
  if s is not None and s>=50: supported.append((p,c,l,s))
assert arm_edge and len(supported)==4 and abs(arm_edge[3]-71.4)<1e-8
p,c,l,s,c_is_a=arm_edge; a,b=(c,p) if c_is_a else (p,c); root=object()
g[p]=[v for v in g[p] if v[0] is not c];g[c]=[v for v in g[c] if v[0] is not p]
g[root]=[(a,l/2,None),(b,l/2,None)];g[a].append((root,l/2,None));g[b].append((root,l/2,None))
children={}; xx={root:0}; yy={}; order=[]; edges=[]
def visit(n,pa):
 ch=[(z,d,s) for z,d,s in g[n] if z is not pa];children[n]=ch
 if not ch:
  order.append(n.name);yy[n]=len(order)-1;return
 for z,d,s in ch:
  xx[z]=xx[n]+d;edges.append((n,z,d,s));visit(z,n)
 yy[n]=(yy[ch[0][0]]+yy[ch[-1][0]])/2
visit(root,None)
assert set(order[:51])==side and len(order)==105 and len(edges)==208
assert abs(sum(d for _,_,d,_ in edges)-sum(z.branch_length or 0 for z in t.find_clades()))<1e-10
# Verify all 5,460 pairwise patristic distances via independent original tree depth paths.
orig_depth=t.depths(); parents={c:p for p in t.find_clades() for c in p.clades}
orig_anc={n:set(t.get_path(n))|{t.root} for n in tips.values()}
new_parent={z:n for n,z,_,_ in edges}; new_anc={}
for n in tips.values():
 x=n; anc={n}
 while x in new_parent: x=new_parent[x];anc.add(x)
 new_anc[n]=anc
err=0
for i,j in combinations(order,2):
 u,v=tips[i],tips[j]; oc=max(orig_anc[u]&orig_anc[v],key=lambda z:orig_depth[z]);nc=max(new_anc[u]&new_anc[v],key=lambda z:xx[z]);
 err=max(err,abs((orig_depth[u]+orig_depth[v]-2*orig_depth[oc])-(xx[u]+xx[v]-2*xx[nc])))
assert err<1e-10
# Tip order and full alias provenance; labels keep all accession names, abbreviating common prefix only.
rows=[]; exceptions={'release23.1_all_SEQ054','release23.1_all_SEQ102'}
for rank,i in enumerate(order,1):
 z=q.loc[i]; names=z['All names'].split('; '); label=names[0].removeprefix('hsa-')
 for name in names[1:]: label+=' / '+name.removeprefix('hsa-miR-548')
 if i in exceptions: label+=' *'
 rows.append({'Plot row':rank,'Tree ID':i,'Display label':label,'Arm group':'3p-enriched' if rank<=51 else '5p-enriched','Annotated arm':z['Arm'],'All names':z['All names'],'All MIMATs':z['All MIMATs'],'Qualified evidence labels':z['Evidence labels'],'Expanded evidence labels':e.loc[i,'Evidence labels'],**{f'Qualified {c}':int(z[c]) for c in cats},**{f'Expanded {c}':int(e.loc[i,c]) for c in cats}})
pd.DataFrame(rows).to_csv(base/'Figure5_plot_order_and_evidence.csv',index=False)
maxd=max(xx.values()); print('maximum distance',maxd,'all pairwise error',err)
# Equal scale and layout for primary and sensitivity figures, using actual length for tree only.
blue='#285879'; weak='#a8b1b9'; arm3='#437aab'; arm5='#3b9275'; qual='#254b54'; cond='#b87524'; border='#d4dce1'; black='#202a32'
W,H=180/25.4,310/25.4
for expanded,stem in [(False,'Figure_5A_qualified'),(True,'Figure_SxA_expanded')]:
 fig=plt.figure(figsize=(W,H),facecolor='white'); ax=fig.add_axes([.025,.095,.95,.835]);ax.set_xlim(-.04,1.02);ax.set_ylim(105,-1);ax.axis('off')
 # columns in normalized figure units; all phylogenetic distances linearly scaled.
 t0=.015; tw=.325; X=lambda n:t0+tw*xx[n]/maxd
 # pale backgrounds confined to arm strip and matrix, no misleading branch emphasis.
 for y0,y1 in [(-.5,50.5),(50.5,104.5)]:
  ax.add_patch(Rectangle((.695,y0),.255,y1-y0,facecolor='#f7f9fa',edgecolor='none',zorder=0))
 ax.plot([.347,.95],[50.5,50.5],color='#9eabb3',lw=.55,zorder=1)
 for n,ch in children.items():
  if ch:
   ys=[yy[z] for z,_,_ in ch];ax.plot([X(n),X(n)],[min(ys),max(ys)],color=weak,lw=.52,solid_capstyle='butt',zorder=2)
 for n,z,d,sup in edges:
  isroot=n is root; strong=isroot or (sup is not None and sup>=50)
  ax.plot([X(n),X(z)],[yy[z],yy[z]],color=blue if strong else weak,lw=1.12 if strong else .55,solid_capstyle='butt',zorder=3)
  if sup is not None and sup>=50:
   ax.text((X(n)+X(z))/2,yy[z]-.22,f'{sup:.2f}'.rstrip('0').rstrip('.'),fontsize=6.1,color=blue,ha='center',va='bottom',bbox=dict(facecolor='white',edgecolor='none',pad=.55),zorder=6)
 ax.text(t0+.005,yy[root]-.32,'71.4',ha='left',va='bottom',fontsize=6.3,color=blue,bbox=dict(facecolor='white',edgecolor='none',pad=.55),zorder=7)
 # show terminal leaders separately from evolutionary edges
 for r in rows:
  i=r['Tree ID']; y=r['Plot row']-1
  ax.plot([X(tips[i]),.35],[y,y],color='#d5dce1',lw=.38,linestyle=(0,(1.5,2.6)),zorder=1)
  ax.text(.358,y,r['Display label'],fontsize=6.4,va='center',ha='left',color=black if i not in exceptions else '#9b481e',fontweight='bold' if i in exceptions else 'normal')
  ax.add_patch(Rectangle((.699,y-.32),.024,.64,facecolor=arm3 if r['Annotated arm']=='3p' else arm5,edgecolor='none'))
  for j,cat in enumerate(cats):
   v=r['Qualified '+cat];w=r['Expanded '+cat]; fill=qual if v else cond if expanded and w else 'white'
   ax.add_patch(Rectangle((.750+j*.048,y-.32),.032,.64,facecolor=fill,edgecolor=border if fill=='white' else fill,lw=.35,zorder=3))
 for y0,y1,txt in [(-.25,50.25,'3p-enriched group (n=51)'),(50.75,104.25,'5p-enriched group (n=54)')]:
  ax.plot([.957,.967,.967,.957],[y0,y0,y1,y1],lw=.7,color='#50616b');ax.text(.982,(y0+y1)/2,txt,rotation=90,ha='center',va='center',fontsize=6.8,fontweight='medium',color=black)
 # titles and columns, placed above plotting frame using axes coords
 for x,txt in [(t0,'ML tree'),(.358,'Distinct mature miRNA'),(.711,'Arm')]:
  ax.text(x,-1.9,txt,ha='center' if x==.711 else 'left',va='bottom',fontsize=7.2,fontweight='bold',clip_on=False,color=black)
 for j,cat in enumerate(cats): ax.text(.766+j*.048,-1.5,cat,rotation=60,ha='left',va='bottom',fontsize=6.6,clip_on=False,color=black)
 fig.text(.035,.984,'Figure 5A  |  Mature miR-548 sequences and clinical disease associations' if not expanded else 'Supplementary Figure Sx-A  |  Expanded clinical evidence',fontsize=9.5,fontweight='bold',va='top',color=black)
 fig.text(.035,.967,'105 distinct mature sequences  •  T92, SPR5–NJ  •  2,000 bootstrap replicates  •  v24 clinical snapshot',fontsize=7,va='top',color='#52636d')
 # scale (0.2 substitutions/site) drawn in data x units on same axis
 scale=.2; xpos=t0; ypos=107.4; xe=xpos+tw*scale/maxd
 ax.plot([xpos,xe],[ypos,ypos],color=blue,lw=1.1,clip_on=False);ax.plot([xpos,xpos],[ypos-.3,ypos+.3],color=blue,lw=.75,clip_on=False);ax.plot([xe,xe],[ypos-.3,ypos+.3],color=blue,lw=.75,clip_on=False);ax.text(xe+.01,ypos,'0.2 substitutions/site',va='center',fontsize=6.6,clip_on=False,color=black)
 # legend placed below axes in figure coordinates
 handles=[Line2D([0],[0],color=blue,lw=1.3,label='Bootstrap ≥50%'),Line2D([0],[0],color=weak,lw=.8,label='Other branches'),Rectangle((0,0),1,1,facecolor=arm3,label='Annotated 3p'),Rectangle((0,0),1,1,facecolor=arm5,label='Annotated 5p'),Rectangle((0,0),1,1,facecolor=qual,label='Qualified evidence')]
 if expanded:handles.append(Rectangle((0,0),1,1,facecolor=cond,label='Conditional-only cell'))
 handles.append(Rectangle((0,0),1,1,facecolor='white',edgecolor=border,label='No eligible evidence'))
 fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.027,.038),ncol=4,frameon=False,fontsize=6.3,handlelength=1.5,columnspacing=1.3,labelspacing=.55)
 fig.text(.035,.028,'* Arm-discordant placement. Slash-separated names share an identical mature sequence.',fontsize=6.1,color=black)
 fig.text(.035,.018,'Evidence is attributed to the reported label in the accompanying table, not every alias.',fontsize=6.1,color=black)
 fig.text(.035,.008,'Display root on arm-associated split only; dotted tip leaders are not branch lengths.',fontsize=6.1,color=black)
 for ext in ['svg','pdf','png']:
  fig.savefig(base/f'{stem}.{ext}',dpi=600 if ext=='png' else 200)
 fig.savefig(base/f'{stem}_preview.png',dpi=170);plt.close(fig)
qc={'tips':len(order),'accessions':int(cross['Accessions'].sum()),'all_pairwise_distances_checked':5460,'max_absolute_patristic_distance_error':err,'supported_original_edges':len(supported),'support_percentages':sorted([s for _,_,_,s in supported]),'arm_group_sizes':[51,54],'arm_agreement':sum((q.loc[i,'Arm']=='3p')==(k<51) for k,i in enumerate(order)),'qualified_positive_cells':int(q[cats].sum().sum()),'expanded_positive_cells':int(e[cats].sum().sum()),'conditional_only_cells':int((e[cats]-q[cats]).sum().sum()),'qualified_nonempty_tips':int(q[cats].any(axis=1).sum()),'expanded_nonempty_tips':int(e[cats].any(axis=1).sum()),'dimensions_mm':[180,310],'display_root':'midpoint of supported arm-associated edge, no evolutionary direction implied'}
(base/'Figure5_QC.json').write_text(json.dumps(qc,indent=2)+'\n');print(qc)

from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np
from textwrap import wrap
phen=clinical.groupby('Normalized phenotype')['Category'].agg(lambda x: set(x))
assert all(len(x)==1 for x in phen)
category={k:next(iter(v)) for k,v in phen.items()}
qg=pd.read_csv(inp/'Qualified_granular_all105_tips.csv').set_index('Tree ID');eg=pd.read_csv(inp/'Expanded_granular_all105_tips.csv').set_index('Tree ID')
assert set(qg.index)==set(eg.index)==set(order)
assert (qg.isin([0,1])).all().all() and (eg.isin([0,1])).all().all()
assert (qg.reindex(columns=eg.columns,fill_value=0)<=eg).all().all()
# Independently reconstruct all four matrices from source components.
for tier,bb,gg in [('Qualified',q,qg),('Expanded',e,eg)]:
 for f,m in [('Category',bb[cats]),('Normalized phenotype',gg)]:
  z=pd.crosstab(clinical.loc[clinical[tier]==1,'Tree ID'],clinical.loc[clinical[tier]==1,f]).gt(0).astype(int).reindex(index=m.index,columns=m.columns,fill_value=0)
  assert z.equals(m.astype(int))
label={r['Tree ID']:r['Display label'] for r in rows}
for expanded,m,stem in [(False,qg,'Figure_5B_qualified'),(True,eg,'Figure_SxB_expanded')]:
 ids=[i for i in order if m.loc[i].any()];cols=sorted([c for c in m if m[c].any()],key=lambda c:(cats.index(category[c]),c.casefold()))
 arr=m.loc[ids,cols].to_numpy(); qq=qg.reindex(index=ids,columns=cols,fill_value=0).to_numpy(); vals=np.where(arr==0,0,np.where(qq==1,1,2))
 assert (len(ids),len(cols),int(arr.sum()))==((29,36,56) if expanded else (18,21,27))
 # Horizontal phenotype labels, transpose for legibility at normal page width.
 fig,ax=plt.subplots(figsize=(10.8 if expanded else 8.8,10.5 if expanded else 9.0))
 fig.subplots_adjust(left=.32 if expanded else .34,right=.98,top=.88,bottom=.24 if expanded else .31)
 ax.imshow(vals.T,aspect='auto',cmap=ListedColormap(['#ffffff',qual,cond]),norm=BoundaryNorm([-.5,.5,1.5,2.5],3),interpolation='none')
 ax.set_yticks(range(len(cols)),cols,fontsize=7.6 if expanded else 8.2)
 ax.set_xticks(range(len(ids)),[label[i] for i in ids],rotation=90,fontsize=7.4 if expanded else 8.1)
 ax.set_xticks(np.arange(-.5,len(ids),1),minor=True);ax.set_yticks(np.arange(-.5,len(cols),1),minor=True);ax.grid(which='minor',color=border,lw=.45);ax.tick_params(which='both',length=0,pad=3)
 for k in range(1,len(cols)):
  if category[cols[k]]!=category[cols[k-1]]:ax.axhline(k-.5,color='#65737c',lw=1.25)
 for spine in ax.spines.values():spine.set_color(border)
 fig.text(.04,.97,('Supplementary Figure Sx-B' if expanded else 'Figure 5B')+' | Curated clinical phenotypes',fontsize=13,fontweight='bold',va='top',color=black)
 fig.text(.04,.93,f'{len(ids)} occupied sequence tips × {len(cols)} recorded phenotypes | {int(arr.sum())} positive cells',fontsize=10,va='top',color='#52636d')
 handles=[Patch(facecolor=qual,label='Qualified evidence')]
 if expanded:handles.append(Patch(facecolor=cond,label='Conditional-only cell'))
 handles.append(Patch(facecolor='white',edgecolor=border,label='No eligible evidence identified'))
 fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.066),ncol=len(handles),frameon=False,fontsize=8)
 fig.text(.04,.035,'Sequence order follows Figure 5A; phenotype rows grouped by broad category. Only occupied rows/columns shown.',fontsize=7.7,color=black)
 fig.text(.04,.02,'Exact curated phenotype labels, not ontology semantic distances. White cells do not establish biological absence.',fontsize=7.7,color=black)
 for ext in ['svg','pdf','png']:fig.savefig(base/f'{stem}.{ext}',dpi=600 if ext=='png' else 200)
 fig.savefig(base/f'{stem}_preview.png',dpi=140);plt.close(fig)
 pd.DataFrame(vals,index=ids,columns=cols).rename_axis('Tree ID').to_csv(base/f'{stem}_plot_values.csv')
qc.update({'qualified_granular':[18,21,27],'expanded_granular':[29,36,56],'granular_value_codes':{'0':'no eligible evidence','1':'qualified','2':'conditional-only'},'all_four_matrices_reconstructed_from_edges':True,'clinical_snapshot':'v24, unresolved source reviews retained, no promotions'})
(base/'Figure5_QC.json').write_text(json.dumps(qc,indent=2)+'\n')
