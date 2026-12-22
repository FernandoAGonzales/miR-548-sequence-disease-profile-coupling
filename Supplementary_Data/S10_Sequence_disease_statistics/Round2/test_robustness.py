#!/usr/bin/env python3
"""Alternative rank and overlap statistics, all using joint node-label permutations.
Usage: python test_robustness.py BASELINE_SUPPLEMENT.zip MONDO.obo OUTDIR
"""
import argparse,hashlib,re,zipfile
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata,kendalltau
from scipy.spatial.distance import pdist,squareform
p=argparse.ArgumentParser();p.add_argument('baseline',type=Path);p.add_argument('ontology',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
assert hashlib.sha256(a.ontology.read_bytes()).hexdigest()=='2631e8e165d41def1a46749adb1ce0a336c8aba7f6bc0978729592cee8fed60b'
z=zipfile.ZipFile(a.baseline)
parents={}
for b in a.ontology.read_text().split('\n[Term]\n')[1:]:
    i=re.search(r'^id: (MONDO:\d+)',b,re.M)
    if i and 'is_obsolete: true' not in b:parents[i[1]]=re.findall(r'^is_a: (MONDO:\d+)',b,re.M)
@lru_cache(None)
def ancestors(mid):
    seen={mid};todo=[mid]
    while todo:
        for parent in parents.get(todo.pop(),[]):
            if parent not in seen:seen.add(parent);todo.append(parent)
    # Root and generic disease or disorder top-level node convey no useful specific relationship.
    return frozenset(seen-{'MONDO:0000001','MONDO:0700096'})
@lru_cache(None)
def sim(i,j):
    x,y=ancestors(i),ancestors(j)
    assert x and y
    return len(x & y)/len(x | y)
def semantic(mat):
    # Balanced symmetric best-match average, each disease equally weighted within a profile.
    # Broad/parent anchors are not exact identities; this is a sensitivity analysis only.
    s=np.array([[sim(x,y) for y in mat.columns] for x in mat.columns])
    out=np.zeros((len(mat),len(mat)))
    memberships=[np.flatnonzero(m) for m in mat.to_numpy()]
    for i in range(len(mat)):
        for j in range(i):
            pairs=s[np.ix_(memberships[i],memberships[j])]
            out[i,j]=out[j,i]=1-(pairs.max(axis=0).mean()+pairs.max(axis=1).mean())/2
    pd.DataFrame(s,index=mat.columns,columns=mat.columns).to_csv(a.out/'semantic_distances'/f'{mat.attrs["name"]}_phenotype_similarity.csv')
    return out
full=pd.read_csv(z.open('S10_Sequence_disease_statistics/Edit_distance_all105.csv'),index_col=0)
arm=pd.read_csv(z.open('S8_Disease_profiles/Figure5_plot_order_and_evidence.csv')).set_index('Tree ID')['Annotated arm']
old=pd.read_csv(z.open('S10_Sequence_disease_statistics/matrix_correlations.csv'))
N=9999; SEED=548
def bh(p):
    p=np.asarray(p);o=np.argsort(p);q=np.empty(len(p));q[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
def perms(n,labels,restricted):
    rng=np.random.default_rng(SEED);groups=[np.flatnonzero(np.array(labels)==g) for g in sorted(set(labels))]
    for start in range(0,N,256):
        k=min(256,N-start)
        if restricted:
            ps=np.tile(np.arange(n),(k,1))
            for g in groups:ps[:,g]=g[np.argsort(rng.random((k,len(g))),axis=1)]
        else:ps=np.argsort(rng.random((k,n)),axis=1)
        yield ps
def stat(x,y,method):
    if method=='Kendall tau-b':return kendalltau(x,y).statistic
    if method=='Overlap AUC':
        # Probability a no-shared-phenotype pair has greater edit distance than a shared pair
        # (ties half weight); 0.5 denotes no rank separation.
        no=y==1; n=no.sum();m=len(y)-n
        if not n or not m:return np.nan
        return (rankdata(x)[no].sum()-n*(n+1)/2)/(n*m)
    ar=rankdata(x);br=rankdata(y)
    ar-=ar.mean();br-=br.mean()
    return np.dot(ar,br)/(np.linalg.norm(ar)*np.linalg.norm(br))
def test(x,y,labels,method,restricted):
    n=len(x);ix=np.triu_indices(n,1); xv=x[ix];yv=y[ix];obs=stat(xv,yv,method)
    ar=rankdata(xv);center=.5 if method=='Overlap AUC' else 0.
    if method=='Overlap AUC':
        ny=(yv==1).sum();my=len(yv)-ny
        ymat=(y==1)
    elif method!='Kendall tau-b':
        br=rankdata(yv);ar-=ar.mean();br-=br.mean();den=np.linalg.norm(ar)*np.linalg.norm(br)
        ymat=np.zeros_like(y);ymat[ix]=br;ymat.T[ix]=br
    else:ymat=y
    vals=[]
    for ps in perms(n,labels,restricted):
        b=ymat[ps[:,ix[0]],ps[:,ix[1]]]
        if method=='Kendall tau-b':v=np.array([kendalltau(xv,row).statistic for row in b])
        elif method=='Overlap AUC':v=(np.sum(b*ar,axis=1)-ny*(ny+1)/2)/(ny*my)
        else:v=np.sum(b*ar,axis=1)/den
        vals.extend(v)
    vals=np.asarray(vals);assert len(vals)==N and np.isfinite(vals).all()
    p=(1+np.sum(np.abs(vals-center)>=abs(obs-center)-1e-12))/(N+1)
    # Leave-one-sequence-out stability; descriptive ranges, not confidence intervals.
    leave=[]
    for j in range(n):
        mask=(ix[0]!=j)&(ix[1]!=j)
        leave.append(stat(xv[mask],yv[mask],method))
    return obs,p,vals.mean(),vals.std(),np.nanmin(leave),np.nanmax(leave),vals
a.out.joinpath('semantic_distances').mkdir(exist_ok=True)
results=[];null_archive={}
scenarios=['Qualified_v58','Expanded_v58','Expanded_higher_support','Expanded_broad']
for scenario in scenarios:
    for resolution in ['granular','anchor','exact']:
        f=a.out/'matrices'/f'{scenario}_{resolution}_occupied.csv'
        mat=pd.read_csv(f,index_col=0).sort_index();keys=mat.index
        mat.attrs['name']=f'{scenario}_{resolution}'
        x=full.loc[keys,keys].to_numpy()
        if resolution=='granular':
            y=squareform(pdist(mat.to_numpy(),'jaccard'))
            methods=['Spearman baseline','Kendall tau-b','Overlap AUC']
        else:
            y=semantic(mat)
            pd.DataFrame(y,index=keys,columns=keys).to_csv(a.out/'semantic_distances'/f'{scenario}_{resolution}_profile_distance.csv')
            methods=['Semantic Spearman']
        ix=np.triu_indices(len(keys),1)
        for restricted in [False,True]:
            for method in methods:
                obs,p,mu,sd,lo,hi,null=test(x,y,arm.loc[keys].tolist(),method,restricted)
                key=f'{scenario}_{resolution}_{method.replace(" ","_")}_{"within_arm" if restricted else "unrestricted"}'
                null_archive[key]=null
                results.append(dict(scenario=scenario,resolution=resolution,method=method,permutation='Within annotated arm' if restricted else 'Unrestricted',tips=len(keys),pairs=len(y[ix]),effect=obs,p=p,null_mean=mu,null_sd=sd,leave_one_node_min=lo,leave_one_node_max=hi,distinct_disease_distances=len(np.unique(y[ix])),pairs_distance_one=int((y[ix]==1).sum()),permutations=N))
                if scenario.endswith('_v58') and method=='Spearman baseline':
                    original=old[(old.Tier==scenario.split('_')[0])&(old.Resolution=='Phenotype')&(old.Metric=='Edit')&(old.Permutation==('Within arm' if restricted else 'Unrestricted'))].iloc[0]
                    assert abs(original.Rho-obs)<1e-12,(original.Rho,obs)
                    assert abs(original.P-p)<1e-12,(original.P,p)
        print(scenario,resolution,'done',flush=True)
r=pd.DataFrame(results)
# A deliberately conservative single family of all alternative tests across linked scenarios; reproduction tests are separate.
alt=r.method!='Spearman baseline'
r['BH_q_alternative_family']=np.nan;r.loc[alt,'BH_q_alternative_family']=bh(r.loc[alt,'p'])
r.to_csv(a.out/'Alternative_statistics.csv',index=False)
np.savez_compressed(a.out/'Permutation_null_draws.npz',**null_archive)
print(r[['scenario','resolution','method','permutation','tips','effect','p','BH_q_alternative_family','distinct_disease_distances','pairs_distance_one']].to_string(index=False))
