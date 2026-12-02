from pathlib import Path
from functools import lru_cache
from itertools import combinations
import random
import numpy as np
import pandas as pd
from scipy.stats import rankdata,norm
R=Path(__file__).resolve().parent; I=R/'inputs'; N=10000; B=5000
rng=np.random.default_rng(54830); prng=random.Random(54830)
def stats(a):
 i,j=np.triu_indices(len(a),1); x=(a@a.T)[i,j]; u=a.sum(1)[i]+a.sum(1)[j]-x
 return np.array([(x>0).mean(),(x==u).mean(),(x/u).mean()])
def sampler(a):
 row=tuple(map(int,a.sum(1))); cols=tuple(map(int,a.sum(0))); n,c=a.shape
 opts={k:list(combinations(range(c),k)) for k in set(row)}
 @lru_cache(None)
 def count(i,rem):
  if any(x<0 or x>n-i for x in rem) or sum(rem)!=sum(row[i:]):return 0
  if i==n:return int(not any(rem))
  return sum(count(i+1,tuple(x-(j in s) for j,x in enumerate(rem))) for s in opts[row[i]])
 @lru_cache(None)
 def choices(i,rem):
  q=[]; cum=0
  for s in opts[row[i]]:
   r=tuple(x-(j in s) for j,x in enumerate(rem)); w=count(i+1,r)
   if w:cum+=w;q.append((cum,s,r))
  return q
 total=count(0,cols);assert total>0
 def draw():
  m=np.zeros_like(a); rem=cols
  for i in range(n):
   q=choices(i,rem); z=prng.randrange(q[-1][0]); _,s,rem=next(x for x in q if x[0]>z);m[i,list(s)]=1
  return m
 return total,draw
# weighted midranks equal ranks of replicated nonself dyads
class Ranker:
 def __init__(self,x):
  self.o=np.argsort(x,kind='stable'); self.starts=np.r_[0,np.flatnonzero(np.diff(x[self.o]))+1];self.lens=np.diff(np.r_[self.starts,len(x)])
 def __call__(self,w):
  s=np.add.reduceat(w[self.o],self.starts); m=np.cumsum(s)-s/2+.5; r=np.empty(len(w));r[self.o]=np.repeat(m,self.lens);return r

def wc(rx,ry,w):
 if not w.sum():return np.nan
 x=rx(w);y=ry(w);x-=np.average(x,weights=w);y-=np.average(y,weights=w);d=np.sqrt(np.sum(w*x*x)*np.sum(w*y*y));return np.sum(w*x*y)/d if d else np.nan
null=[];ci=[];det=[]
old=pd.read_csv(I/'matrix_correlations.csv');old=old[old.Permutation=='Unrestricted']
for tier in ['Qualified','Expanded']:
 a=pd.read_csv(I/f'{tier}_broad_occupied_tips.csv',index_col=0).to_numpy(int);total,draw=sampler(a);obs=stats(a); sims=[]
 for _ in range(N):
  m=draw();assert np.array_equal(m.sum(0),a.sum(0)) and np.array_equal(m.sum(1),a.sum(1));sims.append(stats(m))
 sims=np.array(sims);np.savez_compressed(R/f'{tier}_null_draws.npz',statistics=sims)
 for j,label in enumerate(['Shared category fraction','Identical profile fraction','Mean Jaccard similarity']):
  v=sims[:,j];null.append(dict(Tier=tier,Statistic=label,Tips=len(a),Cancer=a[:,0].sum(),Infectious=a[:,1].sum(),Inflammatory=a[:,2].sum(),Autoimmune=a[:,3].sum(),Possible_matrices=total,Observed=obs[j],Null_mean=v.mean(),Null_SD=v.std(ddof=1),Null_q025=np.quantile(v,.025),Null_q975=np.quantile(v,.975),P_upper=(1+np.count_nonzero(v>=obs[j]-1e-12))/(N+1),Draws=N))
 for res in ['Broad','Phenotype','MONDO_exact','MONDO_anchor']:
  d=pd.read_csv(I/f'{tier}_{res}_Jaccard.csv',index_col=0);n=len(d);i,j=np.triu_indices(n,1);y=d.to_numpy()[i,j];ry=Ranker(y)
  counts=rng.multinomial(n,np.full(n,1/n),size=B)
  for metric in ['Edit','Seed','Patristic']:
   x=pd.read_csv(I/f'{metric}_distance_all105.csv',index_col=0).loc[d.index,d.index].to_numpy()[i,j];rx=Ranker(x);rho=wc(rx,ry,np.ones(len(x)))
   o=old[(old.Tier==tier)&(old.Resolution==res.replace('_',' '))&(old.Metric==metric)].iloc[0];assert abs(rho-o.Rho)<1e-10
   v=np.array([wc(rx,ry,c[i]*c[j]) for c in counts]);g=v[np.isfinite(v)]
   ci.append(dict(Tier=tier,Resolution=res,Metric=metric,Tips=n,Rho=rho,CI_low=np.quantile(g,.025),CI_high=np.quantile(g,.975),Valid=len(g),Degenerate=B-len(g),Draws=B))
   sd=o.Null_SD;det.append(dict(Tier=tier,Resolution=res,Metric=metric,Tips=n,Rho=rho,Null_SD=sd,Approx_80pct_detectable_rho_nominal=(norm.ppf(.975)+norm.ppf(.8))*sd,Approx_80pct_detectable_rho_Bonferroni24=(norm.ppf(1-.05/48)+norm.ppf(.8))*sd))
 print(tier,'done',flush=True)
for name,data in [('fixed_margin_overlap',null),('node_bootstrap_intervals',ci),('detectability_benchmark',det)]:pd.DataFrame(data).to_csv(R/f'{name}.csv',index=False)
