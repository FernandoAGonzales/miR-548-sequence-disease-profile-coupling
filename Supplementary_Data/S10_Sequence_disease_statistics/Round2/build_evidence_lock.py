#!/usr/bin/env python3
"""Materialize author-agreed scenario scope without altering underlying source assessments.
Run from workspace root. The grouped approval is not a new per-paper certification.
"""
from pathlib import Path
import hashlib,zipfile
import pandas as pd
import numpy as np
P=Path('outputs/round2_matrix_adjudication')
M=Path('outputs/round2_mondo_statistics'); A=Path('outputs/round2_search_closeout')
O=Path('outputs/round2_evidence_lock'); O.mkdir(exist_ok=True)
z=zipfile.ZipFile('upload/biomolecules-4632895-supplementary.zip')
def rd(f):return pd.read_csv(f,dtype=str).fillna('')
assert hashlib.sha256(Path('upload/biomolecules-4632895-supplementary.zip').read_bytes()).hexdigest()=='5e03d959286b33c4d26fde6b394b44992349039369bae6014fb3b9b9273eb031'
c=rd(M/'Clinical_MONDO_reconciled.csv')
r=rd(P/'Provisional_reporter_key_inventory.csv')
for df in [c,r]:
 df['source_PMID']=df.source_PMID.str.replace(r'^(\d+)\.0$',r'\1',regex=True)
cx=rd(P/'Clinical_adjudication_proposed.csv').set_index('component_id')
rx=rd(P/'Molecular_adjudication_proposed.csv').set_index('component_id')
s1=rd(z.open('S1_Clinical_evidence/Clinical_associations.csv'))
s3=rd(z.open('S3_Molecular_interactions/Host_mRNA_reporter_candidates.csv'))
s2=rd(z.open('S2_Source_evidence/Bibliographic_register.csv')).set_index('Article reference number')
historical=rd(A/'Historical_bibliography_reconciliation_171.csv').set_index('Source identifier')
master=rd(A/'Master_575_search_accounting_reconciled.csv').set_index('PMID')
assert len(c)==96 and c.qualified.eq('1').sum()==27 and c.expanded_v58.eq('1').sum()==56 and c.expanded_higher_support.eq('1').sum()==80 and c.expanded_broad.eq('1').sum()==96
assert len(r)==44 and r.main_reporter_table.eq('1').sum()==43 and r.site_disruption.eq('1').sum()==44
assert r[['sequence_key','target']].duplicated().sum()==0
assert c[['sequence_key','phenotype_reconciled']].duplicated().sum()==0
# Preserve original phenotype names and provenance; now explicitly designate scenario membership.
c['analysis_membership']=np.select([c.qualified.eq('1'),c.expanded_v58.eq('1'),c.expanded_higher_support.eq('1')],['Qualified; all scenarios','Inherited conditional; all expanded scenarios','New conditional; updated and broader expanded'],default='New exploratory conditional; broader sensitivity only')
r['analysis_membership']=np.where(r.main_reporter_table.eq('1'),'Main reported site-mutant reporter table','Separate regional site-deletion record')
for df in [c,r]:
 df['scope_confirmation']='Grouped scope accepted 20 December 2026; source-level qualifications and original decisions retained; not independent assay certification'
# Crosswalk evidence keys to all original references or new PMID(s); no renumbering yet.
links=[]
def baseline_links(row, typ):
 if typ=='Clinical':
  d=s1[(s1['Source component ID']==row.source_component)&(s1['Mature sequence entity'].str.endswith(row.sequence_key))&(s1['Clinical phenotype']==row.source_phenotype)]
 else:
  d=s3[(s3['Interaction record ID']==row.source_component)&(s3['Molecular entity']==row.target)]
 assert len(d)==1,(typ,row.source_component,len(d))
 for no in d.iloc[0]['Article reference number(s)'].split(';'):
  no=no.strip();ref=s2.loc[no];hist=historical.loc[ref['Source identifier']]
  links.append(dict(evidence_type=typ,sequence_key=row.sequence_key,phenotype_or_target=row.phenotype_reconciled if typ=='Clinical' else row.target,source_component=row.source_component,analysis_membership=row.analysis_membership,source_identifier=ref['Source identifier'],prior_article_reference_number=no,PMID=hist.reconciled_fresh_PMID,retrieval_provenance=hist.reconciled_match_status,citation=ref.Citation,source_location='Inherited S1/S3; preserved original reference linkage'))
def new_link(row,typ):
 x=(cx if typ=='Clinical' else rx).loc[row.source_component]
 assert x.PMID==row.source_PMID and x.PMID in master.index
 links.append(dict(evidence_type=typ,sequence_key=row.sequence_key,phenotype_or_target=row.phenotype_reconciled if typ=='Clinical' else row.target,source_component=row.source_component,analysis_membership=row.analysis_membership,source_identifier=x.PMID,prior_article_reference_number='',PMID=x.PMID,retrieval_provenance='MATCHED_FRESH; new assessed',citation=x.title,source_location=x.source_location,source_url=x.source_url,source_qualification=x.adjudication_reason))
for row in c.itertuples():
 if row.origin=='v58 inherited, unmodified':baseline_links(row,'Clinical')
 else:new_link(row,'Clinical')
for row in r.itertuples():
 if row.origin=='v58 baseline':baseline_links(row,'Molecular')
 else:new_link(row,'Molecular')
l=pd.DataFrame(links).fillna('')
l['source_identity']=np.where(l.PMID!='','PMID:'+l.PMID,'HIST:'+l.source_identifier)
# Add support-only references in separate relation table, avoid double-count of keys.
supp=[]
for d,t in [(cx,'Clinical'),(rx,'Molecular')]:
 for comp,row in d[d.recommended_adjudication.isin(['SUPPORT_EXISTING_ROUND2_KEY','SUPPORT_BASELINE_KEY','SUPPORT_EXISTING_REPORTER'])].iterrows():
  supp.append(dict(evidence_type=t,component_id=comp,sequence_key=row.sequence_key,phenotype_or_target=row.get('phenotype',row.get('target','')),PMID=row.PMID,title=row.title,source_url=row.source_url,source_location=row.source_location,reason=row.adjudication_reason,disposition='Additional support only; do not count new key'))
pd.DataFrame(supp).to_csv(O/'Supporting_sources_no_new_keys.csv',index=False)
c.to_csv(O/'Clinical_associations_locked_96.csv',index=False)
c[c.expanded_higher_support=='1'].to_csv(O/'Clinical_associations_updated_80.csv',index=False)
r.to_csv(O/'Reporter_candidates_43_plus_separate_HLAG.csv',index=False)
l.to_csv(O/'Evidence_reference_crosswalk.csv',index=False)
# Verify all source links carry stable source identifiers, even where historical PMID absent.
assert l.source_identity.ne('').all()
# Phenotypes and counts for anatomical figure; use reconciled labels with original qualifiers retained in separate column.
counts=[]
for (cat,ph),g in c.groupby(['disease_category','phenotype_reconciled']):
 q=g.qualified.eq('1').sum();h=g.expanded_higher_support.eq('1').sum();b=len(g)
 counts.append(dict(category=cat,phenotype=ph,MONDO_ID='; '.join(sorted(set(g.MONDO_ID))),qualified=int(q),additional_conditional=int(h-q),expanded_total=int(h),exploratory_additional=int(b-h),broader_sensitivity_total=b))
f=pd.DataFrame(counts).sort_values(['category','phenotype'])
assert f.qualified.sum()==27 and f.additional_conditional.sum()==53 and f.expanded_total.sum()==80 and f.broader_sensitivity_total.sum()==96
f.to_csv(O/'Figure2_3_anatomical_counts.csv',index=False)
# Independent counts by source links (clinical only, reporter only, union), per scenario.
summary=[]
for name,fl in [('Qualified','qualified'),('Submitted expanded','expanded_v58'),('Updated expanded','expanded_higher_support'),('Broader sensitivity','expanded_broad')]:
 x=c[c[fl]=='1']; lk=l[(l.evidence_type=='Clinical')&l.source_component.isin(x.source_component)]
 rl=l[(l.evidence_type=='Molecular')&l.source_component.isin(r[(r.main_reporter_table=='1')&((r.origin=='v58 baseline') if name in ['Qualified','Submitted expanded'] else True)].source_component)]
 summary.append(dict(scenario=name,clinical_keys=len(x),qualified=int(x.qualified.eq('1').sum()),conditional=int(x.qualified.eq('0').sum()),occupied_sequences=x.sequence_key.nunique(),phenotypes=x.phenotype_reconciled.nunique() if name not in ['Qualified','Submitted expanded'] else x.source_phenotype.nunique(),clinical_source_links=lk.source_identity.nunique(),main_reporter_keys=31 if name in ['Qualified','Submitted expanded'] else 43,reporter_source_links=rl.source_identity.nunique(),clinical_or_reporter_source_links=pd.concat([lk,rl]).source_identity.nunique()))
pd.DataFrame(summary).to_csv(O/'Locked_counts.csv',index=False)
# append scope milestone, not overwrite per-paper author decision.
log=rd(A/'Decision_log_through_search_audit.csv')
rec={col:'' for col in log.columns}
rec.update(event_id=f'R2-{int(log.event_id.iloc[-1].split("-")[-1])+1:05d}',date='2026-12-20',record_key='ROUND2_ANALYSIS_SCOPE',stage='Author accepted grouped proposed analytical scope',prior_decision='Proposed aggregate counts; no author approval inferred',new_decision='Lock 27 qualified, updated expanded 80, broader sensitivity 96, main reporters 43; HLA-G separate. Stop routine deep extraction.',reason='User confirmed preceding proposed scope (ok); preserve individual source limitations and unresolved records. No per-paper certification or final full-text screening claim.',code='GROUP_SCOPE_LOCK',source_file='Clinical_associations_locked_96.csv; Reporter_candidates_43_plus_separate_HLAG.csv',status='Grouped workflow scope accepted; manuscript and editorial review pending',author_notes='306 not source-assessed + 2 abstract-only remain documented; screening proposals not individually certified. No new qualified association.')
pd.concat([log,pd.DataFrame([rec])],ignore_index=True).to_csv(O/'Decision_log_through_evidence_lock.csv',index=False)
print(pd.DataFrame(summary).to_string(index=False))
print(f.groupby('category')[['qualified','additional_conditional','expanded_total','exploratory_additional','broader_sensitivity_total']].sum().to_string())
