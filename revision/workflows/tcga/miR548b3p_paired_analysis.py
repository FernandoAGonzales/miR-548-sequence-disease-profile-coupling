"""Step 7: prespecified paired RPM analysis. Run beside final cohort and pair CSVs.
Python dependencies: numpy, pandas, scipy, matplotlib.
Primary test: two-sided exact Wilcoxon signed rank, no zeros/tied absolute differences
in these data. Sensitivity tests are supportive, not independent replications.
CI: 50,000 paired-patient percentile bootstrap replicates, seed 548.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, rankdata
import matplotlib.pyplot as plt
import scipy

root = Path(__file__).resolve().parent
p = pd.read_csv(root/'miR548b3p_TCGA_THCA_final_PTC_pairs.csv')
c = pd.read_csv(root/'miR548b3p_TCGA_THCA_final_cohort.csv')
e = pd.read_csv(root/'miR548b3p_cohort_expression.csv')
assert len(p)==59 and p.Case_UUID.is_unique and p.Patient.is_unique
assert len(c)==len(e)==573 and c.File_UUID.is_unique and e.File_UUID.is_unique
assert set(c.File_UUID)==set(e.File_UUID)
assert (c.Status=='PASS').all()
assert (e.A_Count==e.C_Count).all() and (e.A_RPM==e.C_RPM).all()
lookup=c.set_index('File_UUID'); exp=e.set_index('File_UUID')
for side, tissue in [('Tumor','Primary Tumor'),('Normal','Solid Tissue Normal')]:
    q=lookup.loc[p[f'File_UUID_{side}']]
    z=exp.loc[p[f'File_UUID_{side}']]
    assert np.array_equal(q.Case_UUID.to_numpy(),p.Case_UUID.to_numpy())
    assert np.array_equal(q.Patient.to_numpy(),p.Patient.to_numpy())
    assert q.Sample_Type.eq(tissue).all() and q.Primary_Comparison_Eligible.all()
    assert q.Matched_PTC_Pair.all()
    for s in 'ABCD':
        for unit in ['Count','RPM']:
            col=f'{s}_{unit}'
            assert np.array_equal(p[f'{col}_{side}'].to_numpy(),q[col].to_numpy())
            assert np.array_equal(p[f'{col}_{side}'].to_numpy(),z[col].to_numpy())
            assert np.isfinite(z[col]).all() and (z[col]>=0).all()
assert (~p.Additional_Other_or_Unreported).sum()==54

rows=[]
for pop, q in [('All PTC pairs',p),('Restrictive subset',p[~p.Additional_Other_or_Unreported])]:
    for s in 'ABCD':
        t=q[f'{s}_RPM_Tumor'].to_numpy(); n=q[f'{s}_RPM_Normal'].to_numpy()
        d=t-n; nz=d[d!=0]; ranks=rankdata(abs(nz))
        assert len(nz)==len(d) and len(np.unique(abs(nz)))==len(nz), 'Exact test requires review for ties/zero differences'
        w=wilcoxon(d,alternative='two-sided',zero_method='wilcox',method='exact')
        rng=np.random.default_rng(548); idx=rng.integers(0,len(q),size=(50000,len(q)))
        db=d[idx]; lo,hi=np.quantile(np.median(db,axis=1),[.025,.975])
        ratio=np.median(t)/np.median(n)
        # Positive effect means higher expression in tumor.
        rbc=float(np.sum(ranks*np.sign(nz))/ranks.sum())
        rows.append(dict(Population=pop,Strategy=s,N=len(q),Normal_median_RPM=np.median(n),Tumor_median_RPM=np.median(t),Normal_Q1=np.quantile(n,.25),Normal_Q3=np.quantile(n,.75),Tumor_Q1=np.quantile(t,.25),Tumor_Q3=np.quantile(t,.75),Normal_mean=np.mean(n),Tumor_mean=np.mean(t),Median_paired_difference=np.median(d),Median_difference_CI_low=lo,Median_difference_CI_high=hi,Group_median_ratio=ratio,Group_median_log2_ratio=np.log2(ratio),W=float(w.statistic),P_exact=float(w.pvalue),Rank_biserial=rbc,Tumor_lower=int(sum(d<0)),Tumor_higher=int(sum(d>0)),Equal=int(sum(d==0)),Normal_zero=int(sum(n==0)),Tumor_zero=int(sum(t==0))))
r=pd.DataFrame(rows)
r.to_csv(root/'miR548b3p_paired_statistics.csv',index=False)
print(r[['Population','Strategy','N','Normal_median_RPM','Tumor_median_RPM','Median_paired_difference','Median_difference_CI_low','Median_difference_CI_high','Group_median_ratio','W','P_exact','Rank_biserial','Tumor_lower','Tumor_higher']].to_string(index=False))
print('SciPy',scipy.__version__)
# Plot all matched pairs with marginal medians; no log transformation/pseudocount.
n=p.A_RPM_Normal.to_numpy(); t=p.A_RPM_Tumor.to_numpy()
fig,ax=plt.subplots(figsize=(4.3,5.0),layout='constrained')
for a,b in zip(n,t):
    ax.plot([0,1],[a,b],color='#6B7785',alpha=.32,linewidth=.8,zorder=1)
ax.scatter(np.zeros(len(n)),n,s=18,color='#16816E',alpha=.85,zorder=2,edgecolors='white',linewidths=.3)
ax.scatter(np.ones(len(t)),t,s=18,color='#B15C48',alpha=.85,zorder=2,edgecolors='white',linewidths=.3)
for x,y in [(0,n),(1,t)]:
    ax.hlines(np.median(y),x-.14,x+.14,color='black',linewidth=2.4,zorder=3)
primary=r.iloc[0]
ymax=max(n.max(),t.max()); y=ymax+0.7
ax.plot([0,0,1,1],[y-.18,y,y,y-.18],color='black',linewidth=.9)
ax.text(.5,y+.16,f"Paired Wilcoxon P = {primary.P_exact:.2e}",ha='center',va='bottom',fontsize=10)
ax.set(xticks=[0,1],xticklabels=['Normal','PTC tumor'],xlim=(-.38,1.38),ylim=(-.25,y+1.05),ylabel='miR-548b-3p expression (RPM)',title='TCGA-THCA | 59 matched pairs')
ax.spines[['top','right']].set_visible(False)
fig.savefig(root/'miR548b3p_paired_expression.png',dpi=600)
fig.savefig(root/'miR548b3p_paired_expression.svg')
plt.close(fig)
