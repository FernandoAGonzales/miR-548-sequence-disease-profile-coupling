# Executed after analyze.py; reproduces distance/QC and six source-restriction sensitivity tests.
import runpy
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist,squareform
P=Path(__file__).resolve().parent
v=runpy.run_path(str(P/'analyze.py')); edges=v['edges']; matrices=v['matrices']; arms=v['arms']; test=v['test']; bh=v['bh']; R=v['R']; all_dist=v['all_dist']
checks=[]
for (tier,res),(mat,d) in matrices.items():
 e=edges[edges[tier]==1]
 if res=='MONDO exact':e=e[e['Mapping scope']=='exact']
 col={'Broad':'Category','Phenotype':'Normalized phenotype','MONDO exact':'MONDO ID','MONDO anchor':'MONDO ID'}[res]
 rebuilt=pd.crosstab(e['Tree ID'],e[col]).gt(0).astype(int)
 assert set(rebuilt.index)==set(mat.index) and set(rebuilt.columns)==set(mat.columns)
 assert rebuilt.loc[mat.index,mat.columns].equals(mat)
 for m,full in all_dist.items():
  ix=np.triu_indices(len(mat),1); rr=spearmanr(full.loc[mat.index,mat.index].values[ix],d[ix]).statistic
  a=R[(R.Tier==tier)&(R.Resolution==res)&(R.Metric==m)&(R.Permutation=='Unrestricted')].iloc[0]
  assert abs(rr-a.Rho)<1e-12
 checks.append({'Tier':tier,'Resolution':res,'Matrix_rebuilt_from_edges':True,'Spearman_independent_check':True})
pd.DataFrame(checks).to_csv(P/'independent_QC.csv',index=False)
# Targeted queue restriction (not a final adjudication); exclude all records listed as deferred, plus shared Son group.
queue=pd.read_csv(P/'inputs/Remaining_queue_v24.csv');deferred={int(x) for s in queue.loc[queue['Screening status'].str.startswith('Deferred'),'Physical row'].astype(str) for x in s.split('/')}; out=[]
for scenario in ['Remove shared Son cohort','Remove deferred queue rows']:
 for tier in (['Expanded'] if scenario=='Remove shared Son cohort' else ['Qualified','Expanded']):
  e=edges[edges[tier]==1];orig=e.copy()
  if scenario=='Remove shared Son cohort':e=e[e['Working cohort key']!='SON-2019-ACUTE']
  else:e=e[~e['Physical row'].astype(int).isin(deferred)]
  for res,col in [('Broad','Category'),('Phenotype','Normalized phenotype')]:
   mat=pd.crosstab(e['Tree ID'],e[col]).gt(0).astype(int);keys=sorted(mat.index);mat=mat.loc[keys]; d=squareform(pdist(mat.values.astype(bool),'jaccard'));x=all_dist['Edit'].loc[keys,keys].values
   rho,p,mu,sd,nx,ny=test(x,d,[arms[k] for k in keys],False)
   out.append(dict(Scenario=scenario,Tier=tier,Resolution=res,Removed_edges=len(orig)-len(e),Removed_rows='; '.join(map(str,sorted(set(orig['Physical row'])-set(e['Physical row'])))),Tips=len(keys),Pairs=len(keys)*(len(keys)-1)//2,Rho=rho,P=p))
D=pd.DataFrame(out);D['BH_q_6']=bh(D.P);D.to_csv(P/'source_restriction_sensitivity.csv',index=False);print(D.to_string(index=False))
