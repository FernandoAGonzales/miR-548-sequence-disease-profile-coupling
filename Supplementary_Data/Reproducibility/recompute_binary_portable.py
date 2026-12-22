#!/usr/bin/env python3
"""Reproduce legacy binary matrix results and extend exactly the same test to locked scenarios."""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from scipy.spatial.distance import pdist,squareform
import argparse
p=argparse.ArgumentParser();p.add_argument('baseline',type=Path);p.add_argument('matrices',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
O=a.out;O.mkdir(parents=True,exist_ok=True);M=a.matrices
z=zipfile.ZipFile(a.baseline)
b=pd.read_csv(z.open('S10_Sequence_disease_statistics/matrix_correlations.csv'))
A=pd.read_csv(z.open('S8_Disease_profiles/Figure5_plot_order_and_evidence.csv')).set_index('Tree ID')['Annotated arm']
dist={s:pd.read_csv(z.open('S10_Sequence_disease_statistics/'+f+'_distance_all105.csv'),index_col=0) for s,f in [('Edit','Edit'),('Seed','Seed'),('Patristic','Patristic')]}
res_map={'granular':'Phenotype','broad':'Broad','exact':'MONDO exact','anchor':'MONDO anchor'}
scenarios=['Qualified_v58','Expanded_v58','Expanded_higher_support','Expanded_broad']
N=9999
rows=[]; draws={}
for sc in scenarios:
 for res,name in res_map.items():
  m=pd.read_csv(M/'matrices'/f'{sc}_{res}_occupied.csv',index_col=0).sort_index()
  k=m.index;n=len(k);i,j=np.triu_indices(n,1)
  y=squareform(pdist(m.to_numpy(),'jaccard')); yv=y[i,j]
  yr=rankdata(yv);yr-=yr.mean();Y=np.zeros_like(y);Y[i,j]=yr;Y[j,i]=yr
  xs=np.array([d.loc[k,k].to_numpy()[i,j] for d in dist.values()])
  xr=np.array([rankdata(v) for v in xs]);xr-=xr.mean(axis=1,keepdims=True)
  den=np.linalg.norm(xr,axis=1)*np.linalg.norm(yr)
  obs=xr@yr/den
  for restricted in [False,True]:
   rng=np.random.default_rng(548);arm=A.loc[k].to_numpy();groups=[np.flatnonzero(arm==a) for a in sorted(set(arm))]
   out=[]
   for start in range(0,N,256):
    t=min(256,N-start)
    if restricted:
     p=np.tile(np.arange(n),(t,1))
     for g in groups:p[:,g]=g[np.argsort(rng.random((t,len(g))),axis=1)]
    else:p=np.argsort(rng.random((t,n)),axis=1)
    # use summation matching saved legacy implementation; memory bounded.
    yy=Y[p[:,i],p[:,j]]
    out.append(np.stack([(yy*v).sum(axis=1)/d for v,d in zip(xr,den)],axis=1))
   null=np.concatenate(out)
   perm='Within arm' if restricted else 'Unrestricted'
   for m_idx,metric in enumerate(dist):
    v=null[:,m_idx];rho=obs[m_idx]
    pv=(1+np.sum(np.abs(v)>=abs(rho)-1e-12))/(N+1)
    r=dict(scenario=sc,Resolution=name,Metric=metric,Permutation=perm,Tips=n,Pairs=len(yv),Rho=rho,P=pv,Null_mean=v.mean(),Null_SD=v.std(),Unique_sequence_distances=len(np.unique(xs[m_idx])),Unique_disease_distances=len(np.unique(yv)),Permutations=N)
    if sc.endswith('_v58'):
     old=b[(b.Tier==sc.split('_')[0])&(b.Resolution==name)&(b.Metric==metric)&(b.Permutation==perm)].iloc[0]
     r['legacy_rho_delta']=rho-old.Rho;r['legacy_p_delta']=pv-old.P
    rows.append(r);draws[f'{sc}_{res}_{metric}_{perm.replace(" ","_")}']=v
def bh(p):
 a=np.asarray(p);o=np.argsort(a);q=np.empty(len(a));q[o]=np.minimum(1,np.minimum.accumulate((a[o]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]);return q
r=pd.DataFrame(rows)
for sc in scenarios:r.loc[r.scenario==sc,'BH_q_within_scenario24']=bh(r.loc[r.scenario==sc,'P'])
r['BH_q_new48']=np.nan;new=~r.scenario.str.endswith('_v58')
r.loc[new,'BH_q_new48']=bh(r.loc[new,'P'])
r.to_csv(O/'Binary_correlations_all_scenarios.csv',index=False)
np.savez_compressed(O/'Binary_correlations_null_draws.npz',**draws)
print('Legacy max Rho and P deltas:',r.legacy_rho_delta.abs().max(),r.legacy_p_delta.abs().max())
print('New 48 comparisons min p and BH q:',r.loc[new,'P'].min(),r.loc[new,'BH_q_new48'].min())
print(r[(r.Permutation=='Unrestricted')&(r.Metric=='Edit')][['scenario','Resolution','Rho','P','BH_q_new48']].to_string(index=False))
