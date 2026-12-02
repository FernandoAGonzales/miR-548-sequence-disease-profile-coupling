from pathlib import Path
import numpy as np, pandas as pd, re, hashlib
from scipy.stats import rankdata
from scipy.spatial.distance import pdist,squareform
from Bio import Phylo
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
P=Path(__file__).resolve().parent; I=P/'inputs'; N=9999; SEED=548
cross=pd.read_csv(I/'S4_Tip_crosswalk.csv'); cross=cross[cross.Dataset=='all_unique'].set_index('Tree ID'); ids=list(cross.index); assert len(ids)==105 and cross['Mature RNA'].nunique()==105 and cross.Accessions.sum()==112
seq=cross['Mature RNA'].to_dict(); arms=cross['Annotated arm'].to_dict(); assert all(len(s)>=8 and set(s)<=set('ACGU') for s in seq.values()); assert all(s[1:8]==cross.loc[k,'Seed nt 2–8'] for k,s in seq.items())
tree=Phylo.read(next(I.glob('*.nwk')),'newick'); assert set(ids)=={t.name for t in tree.get_terminals()}; assert all(c.branch_length is None or c.branch_length>=0 for c in tree.find_clades())
def lev(a,b):
 d=list(range(len(b)+1))
 for i,x in enumerate(a,1):
  e=[i]
  for j,y in enumerate(b,1):e.append(min(d[j]+1,e[-1]+1,d[j-1]+(x!=y)))
  d=e
 return d[-1]/max(len(a),len(b))
def make_dist(keys,ss,metric):
 out=np.zeros((len(keys),len(keys)))
 for i,a in enumerate(keys):
  for j,b in enumerate(keys[:i]):
   v=tree.distance(a,b) if metric=='Patristic' else lev(ss[a],ss[b]) if metric=='Edit' else sum(x!=y for x,y in zip(ss[a][1:8],ss[b][1:8]))/7
   out[i,j]=out[j,i]=v
 return out
all_dist={m:pd.DataFrame(make_dist(ids,seq,m),index=ids,columns=ids) for m in ['Edit','Seed','Patristic']}
for m,d in all_dist.items(): d.to_csv(P/f'{m}_distance_all105.csv')
# Each test permutes full labels (rows and columns simultaneously); rank ties use average ranks.
def test(x,y,labels,restricted):
 n=len(labels); ix=np.triu_indices(n,1); a=rankdata(x[ix]); b=rankdata(y[ix]); a-=a.mean(); b-=b.mean(); den=np.linalg.norm(a)*np.linalg.norm(b)
 assert den>0
 obs=float(np.dot(a,b)/den); br=np.zeros_like(y);br[ix]=b;br[(ix[1],ix[0])]=b
 rng=np.random.default_rng(SEED); groups=[np.flatnonzero(np.array(labels)==g) for g in sorted(set(labels))]; exceed=0; null=[]
 for start in range(0,N,256):
  k=min(256,N-start); perms=np.tile(np.arange(n),(k,1))
  if restricted:
   for g in groups: perms[:,g]=g[np.argsort(rng.random((k,len(g))),axis=1)]
  else: perms=np.argsort(rng.random((k,n)),axis=1)
  vals=np.sum(br[perms[:,ix[0]],perms[:,ix[1]]]*a,axis=1)/den
  exceed+=int(np.sum(np.abs(vals)>=abs(obs)-1e-12));null.extend(vals.tolist())
 return obs,(exceed+1)/(N+1),np.mean(null),np.std(null),len(np.unique(x[ix])),len(np.unique(y[ix]))
def bh(p):
 p=np.asarray(p); order=np.argsort(p); q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
edges=pd.read_csv(I/'Clinical_edges_MONDO_v26.csv'); assert len(edges)==56
res=[];summary=[]; matrices={}
for tier in ['Qualified','Expanded']:
 for resolution in ['Broad','Phenotype','MONDO exact','MONDO anchor']:
  f={'Broad':f'{tier}_broad_occupied_tips.csv','Phenotype':f'{tier}_granular_occupied_tips.csv','MONDO exact':f'{tier}_exact_MONDO_occupied.csv','MONDO anchor':f'{tier}_anchor_MONDO_occupied.csv'}[resolution]
  mat=pd.read_csv(I/f,index_col=0); assert mat.index.is_unique and set(mat.index)<=set(ids) and np.isin(mat.values,[0,1]).all() and (mat.sum(axis=1)>0).all(); assert (mat.sum(axis=0)>0).all()
  keys=sorted(mat.index); mat=mat.loc[keys]; d=squareform(pdist(mat.values.astype(bool),'jaccard')); ix=np.triu_indices(len(keys),1); y=d[ix]; matrices[tier,resolution]=(mat,d)
  summary.append(dict(Tier=tier,Resolution=resolution,Tips=len(keys),Arm3p=sum(arms[k]=='3p' for k in keys),Arm5p=sum(arms[k]=='5p' for k in keys),Columns=len(mat.columns),Positive_cells=int(mat.values.sum()),Distinct_profiles=len(np.unique(mat.values,axis=0)),Pairs=len(y),No_overlap=int((y==1).sum()),Identical_profiles=int((y==0).sum()),Mean_Jaccard=y.mean()))
  pd.DataFrame(d,index=keys,columns=keys).to_csv(P/f'{tier}_{resolution.replace(" ","_")}_Jaccard.csv')
  for metric,full in all_dist.items():
   x=full.loc[keys,keys].values
   for restricted in [False,True]:
    r,p,mu,sd,nx,ny=test(x,d,[arms[k] for k in keys],restricted)
    res.append(dict(Tier=tier,Resolution=resolution,Metric=metric,Permutation='Within arm' if restricted else 'Unrestricted',Tips=len(keys),Pairs=len(y),Rho=r,P=p,Null_mean=mu,Null_SD=sd,Unique_sequence_distances=nx,Unique_disease_distances=ny,Permutations=N))
R=pd.DataFrame(res);R['BH_q_24']=R.groupby('Permutation').P.transform(bh); R['BH_q_all48']=bh(R.P);S=pd.DataFrame(summary);R.to_csv(P/'matrix_correlations.csv',index=False);S.to_csv(P/'profile_summary.csv',index=False)
# Historical reference sensitivity: exact name normalization for source-attributed names only.
h=pd.read_csv(I/'historical_crosswalk.csv');h=h[(h.Reference=='historical')&(h['Arm subset']=='all')]; old={}
for _,row in h.iterrows():
 for name in row['Original FASTA headers'].split('; '):
  k=re.sub(r'\((3p|5p)\)$',r'-\1',name).lower(); assert k not in old;old[k]=row.RNA
lookup=[]; hist={}
for tip,group in edges.groupby('Tree ID'):
 names=sorted({name.strip().lower() for s in group['Mapped names'] for name in s.split(';')}); found={old[n] for n in names if n in old}; ok=len(found)==1 and all(n in old for n in names)
 if ok:hist[tip]=next(iter(found))
 lookup.append(dict(Tip=tip,Attributed_names='; '.join(names),Historical_RNA='; '.join(sorted(found)),Current_RNA=seq[tip],Matched=ok))
pd.DataFrame(lookup).to_csv(P/'historical_mapping.csv',index=False)
H=[]
for tier in ['Qualified','Expanded']:
 for resolution in ['Broad','Phenotype']:
  mat,d=matrices[tier,resolution];keys=[k for k in mat.index if k in hist]; # exclude non-one-to-one historical sequences to preserve matched units
  dup={s for s in [hist[k] for k in keys] if sum(hist[j]==s for j in keys)>1};keys=[k for k in keys if hist[k] not in dup]; excluded=sorted(set(mat.index)-set(keys));y=squareform(pdist(mat.loc[keys].values.astype(bool),'jaccard'))
  for ref,ss in [('Historical',hist),('Current matched',seq)]:
   x=make_dist(keys,ss,'Edit');r,p,mu,sd,nx,ny=test(x,y,[arms[k] for k in keys],False);H.append(dict(Tier=tier,Resolution=resolution,Reference=ref,Tips=len(keys),Pairs=len(keys)*(len(keys)-1)//2,Rho=r,P=p,Excluded='; '.join(excluded)))
H=pd.DataFrame(H);H['BH_q_8']=bh(H.P);H.to_csv(P/'historical_sensitivity.csv',index=False)
# Figures: descriptive overlap fractions; correlations, no CI implied by dots.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
resolutions=['Broad','Phenotype','MONDO exact','MONDO anchor'];colors={'Qualified':'#254b54','Expanded':'#b87524'}
fig,ax=plt.subplots(figsize=(8.2,3.6));pos=np.arange(4);w=.34
for tier,off in [('Qualified',-w/2),('Expanded',w/2)]:
 z=S.set_index(['Tier','Resolution']).loc[tier].loc[resolutions]; bars=ax.bar(pos+off,100*z.No_overlap/z.Pairs,width=w,label=tier,color=colors[tier]);ax.bar_label(bars,labels=[f'{n}/{p}' for n,p in zip(z.No_overlap,z.Pairs)],padding=3,fontsize=8)
ax.set_xticks(pos,resolutions);ax.set_ylim(0,113);ax.set_ylabel('Pairs with no shared recorded association (%)');ax.legend(frameon=False,loc='upper center',ncol=2);fig.tight_layout()
for ext in ['png','pdf','svg']:fig.savefig(P/f'Figure_7_disease_overlap.{ext}',dpi=600,bbox_inches='tight')
plt.close(fig)
fig,axs=plt.subplots(1,3,figsize=(10.5,4.5),sharey=True);ys=np.arange(4)
for ax,m,title in zip(axs,['Edit','Seed','Patristic'],['Whole mature RNA','Canonical seed','ML patristic']):
 for tier,off in [('Qualified',-.13),('Expanded',.13)]:
  z=R[(R.Metric==m)&(R.Permutation=='Unrestricted')& (R.Tier==tier)].set_index('Resolution').loc[resolutions];ax.scatter(z.Rho,ys+off,color=colors[tier],s=38,zorder=3);ax.scatter(z.Rho[z.BH_q_24<.05],(ys+off)[z.BH_q_24<.05],facecolors='none',edgecolors='black',s=105,zorder=4)
 ax.axvline(0,color='0.55',lw=.8,ls='--');ax.set_title(title);ax.set_xlabel('Spearman matrix correlation');ax.set_xlim(-.65,.65);ax.grid(axis='x',alpha=.15);ax.set_yticks(ys,resolutions)
axs[0].invert_yaxis();fig.legend(handles=[Line2D([0],[0],marker='o',ls='',color=colors[t],label=t) for t in colors],loc='upper center',ncol=2,frameon=False);fig.tight_layout(rect=(0,0,1,.89))
for ext in ['png','pdf','svg']:fig.savefig(P/f'Figure_8_sequence_disease.{ext}',dpi=600,bbox_inches='tight')
plt.close(fig)
print(S.to_string(index=False));print(R[['Tier','Resolution','Metric','Permutation','Rho','P','BH_q_24']].to_string(index=False));print(H.to_string(index=False));print('max abs rho',R.Rho.abs().max())
