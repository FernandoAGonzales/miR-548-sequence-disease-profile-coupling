from pathlib import Path
from collections import defaultdict
import hashlib,json,re,zipfile,sys
import pandas as pd,numpy as np,networkx as nx
from scipy.spatial.distance import pdist,squareform
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
from textwrap import fill
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data'); out=Path(__file__).resolve().parent
obo=base/'mondo.obo'; edges=pd.read_csv(base/'miR548_clinical_reconciliation_v24/Clinical_edges_reconciled_v24.csv').fillna(''); order=pd.read_csv(base/'miR548_Figure5_v25/Figure5_plot_order_and_evidence.csv').sort_values('Plot row'); ids=order['Tree ID'].tolist(); labels=order.set_index('Tree ID')['Display label'].to_dict()
text=obo.read_text(); version=re.search(r'^data-version: (.+)$',text,re.M)[1]; assert version=='releases/2026-10-06'; terms={}
for b in text.split('\n[Term]\n')[1:]:
 d=defaultdict(list)
 for l in b.splitlines():
  if l.startswith('['):break
  k,sep,v=l.partition(': ')
  if sep:d[k].append(v)
 if d['id']:
  i=d['id'][0]; assert i not in terms; terms[i]=dict(d)
active={i:d for i,d in terms.items() if i.startswith('MONDO:') and d.get('is_obsolete')!=['true']}; G=nx.DiGraph();G.add_nodes_from(active)
for i,d in active.items():
 for p in d.get('is_a',[]):
  j=p.split()[0]
  if j in active:G.add_edge(i,j)
assert nx.is_directed_acyclic_graph(G)
# Manual scope adjudication of previously curated labels, not re-review of primary papers.
# exact = equivalence to normalized label; qualifiers in brackets remain recorded, not promoted.
# broader = chosen anchor does not represent full phenotype, so excluded from exact-ID matrix.
overrides={
'Endometrial carcinoma':('MONDO:0002447','exact','Exact preferred label for curated carcinoma; no new verification of histology in source.'),
'Lung squamous cell carcinoma':('MONDO:0005097','exact','Preferred label squamous cell lung carcinoma; source remains conditional.'),
'HTLV-2 infection (pooled PBMC)':('MONDO:0021183','exact','Disease matches; pooled PBMC is sampling context, not an independent patient-level claim.'),
'Stage I breast carcinoma':('MONDO:0004989','broader','Stage I retained; no exact stage-specific term identified in reviewed release.'),
'Follicular-variant papillary thyroid carcinoma':('MONDO:0005075','broader','Candidate MONDO:0006214 definition specifically nonencapsulated; encapsulation not established by ledger. Use PTC disease anchor; candidate not an exact mapping. Release lacks a direct is_a link from candidate to PTC.'),
'Myasthenia gravis with thymic hyperplasia':('MONDO:0009688','broader','Candidate MONDO:0011768 matches name but has no definition and OMIM cross-reference; avoid inferring a distinct inherited entity. Keep thymic hyperplasia qualifier.'),
'Pancreatic carcinoma':('MONDO:0009831','broader','Earlier candidate MONDO:0005192 specifies exocrine origin; source ledger does not establish that subtype. Use malignant pancreatic neoplasm as anchor.'),
'Non-small cell lung cancer (histology hold)':('MONDO:0005233','exact','Normalized NSCLC label matches; original histology hold stays conditional, not verified by ontology.'),
}
# ordering anchors: only applied where actual reachable is_a ancestor or self; these are display groups, not propagated disease evidence.
group_choices=['MONDO:0002108','MONDO:0005627','MONDO:0007254','MONDO:0005138','MONDO:0002516','MONDO:0001416','MONDO:0005108']
cat_order=['Cancer','Infectious','Inflammatory','Autoimmune'];rows=[];paths=[];root='MONDO:0000001'
for name,g in edges.groupby('Normalized phenotype',sort=True):
 old=next((i for i in g['Candidate MONDO ID'] if i),''); prior=next((i for i in g['Mapping relation'] if i),'');
 if name in overrides: i,rel,note=overrides[name]
 else:
  i=old;rel='exact' if prior=='candidate exact' else 'broader';note='Preferred label/definition consistent with curated disease label; source restrictions retained.' if rel=='exact' else 'Anchor is broader than complete clinical phenotype; retain original age, stage, severity or composite qualifier.'
 assert i in active,(name,i);d=active[i];assert nx.has_path(G,i,root),(name,i)
 anc=nx.descendants(G,i)|{i};grp=next((p for p in group_choices if p in anc),''); pth=nx.shortest_path(G,i,root)
 for a,b in zip(pth,pth[1:]):paths.append({'Phenotype':name,'Child ID':a,'Child label':active[a]['name'][0],'Parent ID':b,'Parent label':active[b]['name'][0]})
 preferred=d['name'][0];qual=' | '.join(dict.fromkeys(v for v in g['Preserved qualifier / review note'] if v));
 rows.append({'Normalized phenotype':name,'Category':g.Category.iloc[0],'MONDO ID':i,'Preferred label':preferred,'Mapping scope':rel,'Decision rationale':note,'Previous candidate ID':old,'Previous mapping relation':prior,'Clinical qualifiers / earlier notes':qual,'Qualified records':int(g.Qualified.sum()),'Expanded records':int(g.Expanded.sum()),'Physical rows':' | '.join(map(str,g['Physical row'].unique())),'Source components':' | '.join(map(str,g['Included source component'].unique())),'Ontology definition':d.get('def',[''])[0],'Exact synonyms':' | '.join(v for v in d.get('synonym',[]) if re.search(r'" EXACT\b',v)),'Direct is_a parents':' | '.join(f'{p} {active[p]["name"][0]}' for p in sorted(G.successors(i))),'Root path':' > '.join(pth),'Root reachable':True,'Exact crossrefs':' | '.join(v for v in d.get('property_value',[]) if v.startswith('skos:exactMatch ')),'Display group ID':grp,'Display group':active[grp]['name'][0] if grp else 'Other / ungrouped','Release':version})
mapdf=pd.DataFrame(rows);assert len(mapdf)==36;mapdf.to_csv(out/'MONDO_phenotype_mapping_v26.csv',index=False);pd.DataFrame(paths).to_csv(out/'MONDO_verified_root_paths.csv',index=False)
lookup=mapdf.set_index('Normalized phenotype'); joined=edges.merge(mapdf[['Normalized phenotype','MONDO ID','Preferred label','Mapping scope','Decision rationale','Display group ID','Display group','Release']],on='Normalized phenotype',validate='many_to_one');assert len(joined)==len(edges);joined.to_csv(out/'Clinical_edges_MONDO_v26.csv',index=False)
# Retain phenotype distinctions in figures. Exact-ID and anchor-ID matrices are separate derivatives.
summary=[]; qual='#254b54';cond='#b87524';border='#d4dce1';black='#202a32'
for tier in ['Qualified','Expanded']:
 sub=joined[joined[tier]==1]; oldmat=pd.read_csv(base/f'miR548_clinical_reconciliation_v24/{tier}_granular_all105_tips.csv').set_index('Tree ID')
 check=pd.crosstab(sub['Tree ID'],sub['Normalized phenotype']).gt(0).astype(int).reindex(index=oldmat.index,columns=oldmat.columns,fill_value=0);assert check.equals(oldmat.astype(int))
 for mode in ['exact','anchor']:
  z=sub[sub['Mapping scope']=='exact'] if mode=='exact' else sub; mat=pd.crosstab(z['Tree ID'],z['MONDO ID']).gt(0).astype(int).reindex(ids,fill_value=0); mat.index.name='Tree ID'; mat.to_csv(out/f'{tier}_{mode}_MONDO_all105.csv'); occ=mat.loc[mat.any(axis=1)]; occ.to_csv(out/f'{tier}_{mode}_MONDO_occupied.csv'); dist=pd.DataFrame(squareform(pdist(occ.to_numpy(),metric='jaccard')),index=occ.index,columns=occ.index);dist.to_csv(out/f'{tier}_{mode}_MONDO_Jaccard_distance.csv'); n=len(occ);summary.append({'Tier':tier,'Resolution':mode,'Source records':len(z),'Occupied sequence tips':n,'MONDO IDs':mat.shape[1],'Positive binary cells':int(mat.sum().sum()),'Pairs':n*(n-1)//2,'Pairs with no shared ID':int(np.isclose(pdist(occ.to_numpy(),'jaccard'),1).sum()),'Excluded previously occupied tips':' | '.join(sorted(set(sub['Tree ID'])-set(occ.index)))})
 cols=sorted(sub['Normalized phenotype'].unique(),key=lambda n:(cat_order.index(lookup.loc[n,'Category']),lookup.loc[n,'Display group']=='Other / ungrouped',lookup.loc[n,'Display group'],lookup.loc[n,'Preferred label'],n)); oid=[i for i in ids if i in set(sub['Tree ID'])]; arr=check.reindex(index=oid,columns=cols).to_numpy(); q=joined[joined.Qualified==1]; qmat=pd.crosstab(q['Tree ID'],q['Normalized phenotype']).gt(0).astype(int).reindex(index=oid,columns=cols,fill_value=0);vals=np.where(arr==0,0,np.where(qmat==1,1,2));assert int((vals>0).sum())==int(check.sum().sum());
 def display(n):
  r=lookup.loc[n]; name=r['Preferred label'] if r['Mapping scope']=='exact' else n+' *';
  if n in ['HTLV-2 infection (pooled PBMC)','Non-small cell lung cancer (histology hold)']:name=n
  return fill(name,54)+'\n'+r['MONDO ID']
 exp=tier=='Expanded';stem='Figure_SxB_MONDO_expanded' if exp else 'Figure_5B_MONDO_qualified';fig,ax=plt.subplots(figsize=(12.4 if exp else 10.5,16.5 if exp else 10.0));fig.subplots_adjust(left=.36,right=.98,top=.89,bottom=.17 if exp else .25);ax.imshow(vals.T,aspect='auto',cmap=ListedColormap(['white',qual,cond]),norm=BoundaryNorm([-.5,.5,1.5,2.5],3),interpolation='none');ax.set_yticks(range(len(cols)),[display(n) for n in cols],fontsize=7.5 if exp else 8.2);ax.set_xticks(range(len(oid)),[labels[i] for i in oid],rotation=90,fontsize=8);ax.set_xticks(np.arange(-.5,len(oid),1),minor=True);ax.set_yticks(np.arange(-.5,len(cols),1),minor=True);ax.grid(which='minor',color=border,lw=.4);ax.tick_params(which='both',length=0,pad=4)
 for k in range(1,len(cols)):
  a,b=lookup.loc[cols[k-1]],lookup.loc[cols[k]]
  if a.Category!=b.Category:ax.axhline(k-.5,color='#52636d',lw=1.4)
  elif a['Display group']!=b['Display group']:ax.axhline(k-.5,color='#9eabb3',lw=.9)
 for sp in ax.spines.values():sp.set_color(border)
 fig.text(.035,.97,('Supplementary Figure Sx-B' if exp else 'Figure 5B')+' | MONDO-linked clinical phenotypes',fontsize=15,fontweight='bold',color=black,va='top');fig.text(.035,.94,f'{len(oid)} sequence tips × {len(cols)} curated phenotypes | {int(arr.sum())} positive cells | MONDO 2026-10-06',fontsize=10,color='#52636d',va='top');handles=[Patch(facecolor=qual,label='Qualified evidence')]+([Patch(facecolor=cond,label='Conditional-only cell')] if exp else [])+[Patch(facecolor='white',edgecolor=border,label='No eligible recorded evidence')];fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.055),ncol=len(handles),frameon=False,fontsize=9);fig.text(.035,.035,'* Broader MONDO anchor: original phenotype retained. IDs are shown beneath disease labels.',fontsize=8.5,color=black);fig.text(.035,.019,'Rows grouped by original broad category, then verified MONDO ancestor where available. No parent evidence propagation.',fontsize=8.2,color=black)
 for ext in ['png','svg','pdf']:fig.savefig(out/f'{stem}.{ext}',dpi=600 if ext=='png' else 150)
 fig.savefig(out/f'{stem}_preview.png',dpi=130);plt.close(fig);pd.DataFrame(vals,index=oid,columns=cols).rename_axis('Tree ID').to_csv(out/f'{stem}_plot_values.csv')
summary=pd.DataFrame(summary);summary.to_csv(out/'MONDO_matrix_summary.csv',index=False)
qc={'release':version,'bytes':obo.stat().st_size,'SHA256':hashlib.sha256(obo.read_bytes()).hexdigest(),'active_MONDO_terms':len(active),'active_MONDO_is_a_edges':G.number_of_edges(),'is_a_DAG':True,'all_selected_anchors_root_reachable':bool(mapdf['Root reachable'].all()),'mapping_counts':mapdf['Mapping scope'].value_counts().to_dict(),'qualified_phenotypes_mapping_counts':mapdf.loc[mapdf['Qualified records']>0,'Mapping scope'].value_counts().to_dict(),'edge_counts':joined.groupby('Mapping scope')[['Qualified','Expanded']].sum().to_dict(),'unique_anchor_ids':int(mapdf['MONDO ID'].nunique()),'clinical_tiers_unchanged':True,'matrix_reconstruction_pass':True,'semantic_similarity_not_computed':True}
(out/'MONDO_QC.json').write_text(json.dumps(qc,indent=2)+'\n');print(json.dumps(qc,indent=2));print(summary.to_string(index=False))
