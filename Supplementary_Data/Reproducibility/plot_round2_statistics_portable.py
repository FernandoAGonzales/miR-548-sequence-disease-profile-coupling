#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import argparse
p=argparse.ArgumentParser();p.add_argument('out',type=Path);a=p.parse_args()
root=Path(__file__).resolve().parents[1]; O=a.out.resolve();O.mkdir(parents=True,exist_ok=True)
M=root/'S10_Sequence_disease_statistics/Round2'; matrices=root/'S8_Disease_profiles/Round2'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
sc=['Qualified_v58','Expanded_higher_support','Expanded_broad']
labels=['Qualified (27)','Updated expanded (80)','Broader sensitivity (96)']
colors=['#234b54','#b97b23','#788791']; markers=['o','s','^']
def save(fig,name):
 for ext in ['pdf','svg','png']:
  fig.savefig(O/f'{name}.{ext}',bbox_inches='tight',dpi=450,facecolor='white')
 plt.close(fig)
summary=pd.read_csv(matrices/'Matrix_summary.csv')
alt=pd.read_csv(M/'Alternative_statistics.csv')
binary=pd.read_csv(M/'Binary_correlations_all_scenarios.csv')
# Figure 7: separate binary no-overlap and semantic tie diagnostics.
fig,(ax,ay)=plt.subplots(1,2,figsize=(9.0,4.0),width_ratios=[2.5,1.2])
res=['broad','granular','exact','anchor'];x=np.arange(4)
for i,(s,label,color) in enumerate(zip(sc,labels,colors)):
 d=summary[summary.scenario.eq(s)].set_index('resolution').loc[res]
 vals=d.pairs_no_overlap/d.pairs
 ax.bar(x+(i-1)*.235,vals,width=.22,color=color,label=label)
 for j,(_,r) in enumerate(d.iterrows()):
  ax.text(x[j]+(i-1)*.235,vals.iloc[j]+.018,f'{r.pairs_no_overlap}/{r.pairs}',ha='center',va='bottom',fontsize=6.6,rotation=90)
ax.set_xticks(x,['Broad','Phenotype','MONDO\nexact','MONDO\nanchor']);ax.yaxis.set_major_formatter(PercentFormatter(1));ax.set_ylim(0,1.2);ax.set_yticks(np.linspace(0,1,6));ax.set_ylabel('Pairs with no shared recorded association');ax.grid(axis='y',alpha=.17);ax.set_axisbelow(True);ax.set_title('A  Binary profile dissimilarity',loc='left',weight='bold')
qq=alt[(alt.scenario=='Qualified_v58')&(alt.permutation=='Unrestricted')]
g=qq[(qq.resolution=='granular')&(qq.method=='Spearman baseline')].iloc[0];s=qq[(qq.resolution=='anchor')&(qq.method=='Semantic Spearman')].iloc[0]
ay.bar([0,1],[g.distinct_disease_distances,s.distinct_disease_distances],color=['#9faeb1','#234b54'],width=.55)
for i,v in enumerate([g,s]):
 ay.text(i,v.distinct_disease_distances+3,f'{int(v.distinct_disease_distances)}/153',ha='center',weight='bold')
ay.set_xticks([0,1],['Phenotype\nJaccard','MONDO\nsemantic']);ay.set_ylim(0,158);ay.set_ylabel('Distinct distances (153 qualified pairs)');ay.set_title('B  Tie reduction',loc='left',weight='bold');ay.grid(axis='y',alpha=.17);ay.set_axisbelow(True)
fig.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,-.045),ncol=3,frameon=False)
fig.tight_layout(rect=[0,.08,1,1]);save(fig,'Figure_7_Round2')
# Figure 8: binary results across three sequence metrics plus alternative correlation tests.
fig=plt.figure(figsize=(9.2,6.5));gs=fig.add_gridspec(2,3,height_ratios=[1,0.85],hspace=.53,wspace=.15)
positions=np.arange(4)
for k,(met,title) in enumerate([('Edit','Whole mature RNA'),('Seed','Canonical seed'),('Patristic','ML patristic')]):
 ax=fig.add_subplot(gs[0,k])
 for i,(s,l,col,mar) in enumerate(zip(sc,labels,colors,markers)):
  d=binary[(binary.scenario==s)&(binary.Metric==met)&(binary.Permutation=='Unrestricted')].set_index('Resolution').loc[['Broad','Phenotype','MONDO exact','MONDO anchor']]
  ax.scatter(d.Rho,positions+(i-1)*.18,c=col,marker=mar,s=39,label=l,zorder=3)
 ax.axvline(0,color='.45',ls='--',lw=1);ax.set_xlim(-.34,.34);ax.set_xticks([-.3,-.15,0,.15,.3]);ax.set_ylim(3.5,-.5);ax.set_yticks(positions,['Broad','Phenotype','MONDO exact','MONDO anchor'] if k==0 else ['']*4);ax.grid(axis='x',alpha=.18);ax.set_title(title);ax.set_xlabel('Spearman correlation')
 if k==0:ax.text(-.24,1.16,'A  Binary disease-profile distances',transform=ax.transAxes,weight='bold')
 if k==1:handles,lab=ax.get_legend_handles_labels()
ay=fig.add_subplot(gs[1,:2]);az=fig.add_subplot(gs[1,2])
methods=[('granular','Kendall tau-b','Phenotype Kendall tau-b'),('anchor','Semantic Spearman','MONDO anchor semantic'),('exact','Semantic Spearman','MONDO exact semantic')]
for i,(s,l,col,mar) in enumerate(zip(sc,labels,colors,markers)):
 for j,(res,method,desc) in enumerate(methods):
  row=alt[(alt.scenario==s)&(alt.resolution==res)&(alt.method==method)&(alt.permutation=='Unrestricted')].iloc[0]
  ay.scatter(row.effect,j+(i-1)*.18,c=col,marker=mar,s=40,zorder=3)
 row=alt[(alt.scenario==s)&(alt.method=='Overlap AUC')&(alt.permutation=='Unrestricted')].iloc[0]
 az.scatter(row.effect,i,c=col,marker=mar,s=40,zorder=3)
ay.axvline(0,color='.45',ls='--');ay.set_xlim(-.34,.34);ay.set_yticks(range(3),[v[2] for v in methods]);ay.set_ylim(2.5,-.5);ay.grid(axis='x',alpha=.18);ay.set_xlabel('Rank-correlation effect estimate');ay.set_title('B  Tie-adjusted and semantic alternatives (whole mature RNA)',loc='left',weight='bold',fontsize=9)
az.axvline(.5,color='.45',ls='--');az.set_xlim(.30,.70);az.set_yticks(range(3),['Q','Updated','Broader']);az.set_ylim(2.5,-.5);az.grid(axis='x',alpha=.18);az.set_xlabel('Rank AUC');az.set_title('C  Shared/no-shared\nphenotype separation',fontsize=9,weight='bold')
fig.legend(handles,lab,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.55,-.01))
fig.subplots_adjust(left=.24,right=.98,top=.91,bottom=.13);save(fig,'Figure_8_Round2')
