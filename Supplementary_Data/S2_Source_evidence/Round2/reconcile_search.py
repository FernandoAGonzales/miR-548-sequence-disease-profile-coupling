#!/usr/bin/env python3
"""Reconcile fresh retrieval, previous bibliography, and assessment coverage without changing eligibility.
Run from workspace root: python outputs/round2_search_closeout/reconcile_search.py
The script uses read-only source files and writes a new audit overlay.
"""
from pathlib import Path
import zipfile,hashlib,re,json
import pandas as pd
P=Path('outputs/resubmission_freeze')
A=Path('outputs/round2_matrix_adjudication')
O=Path('outputs/round2_search_closeout')
Z=zipfile.ZipFile('tmp/search_audit/miR548_Round2_HMDD_Merged_Retrieval_2026-12-11.zip')
S=zipfile.ZipFile('upload/biomolecules-4632895-supplementary.zip')
prefix='miR548_round2_HMDD_merge/'
def rd(f):return pd.read_csv(f,dtype=str).fillna('')
m=rd(P/'Master_publication_register_575.csv')
e=rd(P/'All_evidence_consolidated_726.csv')
defer=rd(P/'Deferred_queue_81_not_excluded.csv')
c=rd(A/'Clinical_adjudication_proposed.csv')
r=rd(A/'Molecular_adjudication_proposed.csv')
hist=rd(Z.open(prefix+'raw/Previous_inventory_reconciliation.csv'))
base=rd(S.open('S2_Source_evidence/Bibliographic_register.csv'))
cl=rd(S.open('S1_Clinical_evidence/Clinical_associations.csv'))
mr=rd(S.open('S3_Molecular_interactions/Host_mRNA_reporter_candidates.csv'))
wi=rd(S.open('S1_Clinical_evidence/Within_disease_comparisons.csv'))
s2=rd(S.open('S2_Source_evidence/Source_assessments.csv'))
q=rd(Z.open(prefix+'raw/PubMed_screening_register.csv'))
cmb=rd(Z.open(prefix+'audit/Combined_screening_register.csv'))
qc=json.loads(Z.read(prefix+'audit/HMDD_retrieval_QC.json'))
for line in Z.read(prefix+'audit/SHA256_manifest.tsv').decode().splitlines()[1:]:
 h,f=line.split('\t');assert hashlib.sha256(Z.read(prefix+f)).hexdigest()==h,(f,h)
assert len(m)==m.PMID.nunique()==len(q)==len(cmb)==575
assert set(m.PMID)==set(q.PMID)==set(cmb.PMID)
assert qc['combined_unique_PMIDs']==575 and qc['overlap']==132
assert len(re.findall(rb'^PMID-\s*\d+',Z.read(prefix+'raw/PubMed_575_Records_2026-12-11.txt'),re.M))==575
assert hashlib.sha256(Path('upload/biomolecules-4632895-supplementary.zip').read_bytes()).hexdigest()=='5e03d959286b33c4d26fde6b394b44992349039369bae6014fb3b9b9273eb031'
# Independently repeat archived filter from raw delimited data.
h=pd.read_csv(Z.open(prefix+'raw/alldata_v4.txt'),sep='\t',dtype=str).fillna('')
primary=h.miRNA.str.fullmatch(r'hsa-mir-548[a-z]*(?:-[0-9]+)?(?:-[35]p)?',case=False)
desc=h.description.str.contains(r'(?<!\w)(?:hsa[\s-]*)?(?:mirna|microrna|mirn|mir)[\s-]*548(?![0-9])',case=False,regex=True)
P0=set(h.loc[primary,'PMID']);P1=set(h.loc[~primary&desc,'PMID'])
assert len(h)==53553 and primary.sum()==151 and (~primary&desc).sum()==158
assert len(P0)==127 and len(P1)==42 and len(P1-P0)==5 and len(P0|P1)==132
assert P0|P1==set(m[m.retrieval_source=='PubMed + HMDD'].PMID)
# Repair two missing assessment metadata overlays from their documented batch rows.
repair=[]
for fn,pmid in [('Evidence_current_batch02.csv','37457712'),('Evidence_current_batch05.csv','40647380')]:
 src=rd(P/fn);row=src[src.PMID==pmid];assert len(row)==1;row=row.iloc[0]
 ix=m.index[m.PMID==pmid];assert len(ix)==1;ix=ix[0]
 assert m.loc[ix,'latest_source_review_level']=='Not assessed in Batch 1' and pmid in set(e.PMID)
 for dest,orig in {'latest_evidence_id':'evidence_id','latest_source_review_level':'source_review_level','latest_clinical_proposal':'clinical_matrix_proposal','latest_molecular_proposal':'molecular_proposal','latest_matrix_exclusion_code':'matrix_exclusion_code','latest_action':'next_action','latest_evidence_author_decision':'author_decision','latest_evidence_author_notes':'author_notes'}.items():
  m.loc[ix,dest]=row[orig]
 repair.append({'PMID':pmid,'title':row.title,'source_file':fn,'evidence_id':row.evidence_id,'assessment_date':row.assessment_date,'scope':row.source_review_level,'clinical':row.clinical_matrix_proposal,'molecular':row.molecular_proposal,'decision':'Restore missing metadata only; no new scientific inclusion or authorization'})
pd.DataFrame(repair).to_csv(O/'Repaired_assessment_status_2.csv',index=False)
# Reconcile 171 retained/excluded historical bibliographic items without changing raw archive.
assert len(hist)==171 and hist['Source identifier'].is_unique
old=m[m.previous_match_status!='UNMATCHED']
assert len(old)==140 and len(set(old.previous_source_identifier))==140
oldmap=old.set_index('previous_source_identifier')
hist['reconciled_fresh_PMID']=hist['Source identifier'].map(oldmap.PMID).fillna('')
hist['reconciled_match_method']=hist['Source identifier'].map(oldmap.match_method).fillna('')
hist['reconciled_match_status']=hist.reconciled_fresh_PMID.map(lambda x:'MATCHED_FRESH' if x else 'NOT_RETRIEVED_HISTORICAL')
manual=hist[(hist.matched_pmid=='')&(hist.reconciled_fresh_PMID!='')]
assert len(manual)==1 and manual.iloc[0].reconciled_fresh_PMID=='22128589'
assert all(hist.loc[hist.matched_pmid!='','matched_pmid']==hist.loc[hist.matched_pmid!='','reconciled_fresh_PMID'])
assert (hist.reconciled_fresh_PMID=='').sum()==31
# Baseline source linkage by bibliographic reference number (not conclusive independent support).
def refs(x):return {v.strip() for s in x['Article reference number(s)'] for v in s.split(';') if v.strip()}
def sourceids(x):
 R=refs(x);assert R<=set(base['Article reference number']),R-set(base['Article reference number'])
 return set(base[base['Article reference number'].isin(R)]['Source identifier'])
bq=sourceids(cl[cl['Qualified (1/0)']=='1']);bc=sourceids(cl);br=sourceids(mr);bw=sourceids(wi)
for name,group in [('baseline_qualified_link',bq),('baseline_expanded_link',bc),('baseline_reporter_link',br),('baseline_within_disease_link',bw)]:
 m[name]=m.previous_source_identifier.isin(group).astype(int)
 hist[name]=hist['Source identifier'].isin(group).astype(int)
hist.to_csv(O/'Historical_bibliography_reconciliation_171.csv',index=False)
hist[hist.reconciled_fresh_PMID==''].to_csv(O/'Historical_not_retrieved_31.csv',index=False)
# Separate initial screening, source coverage, and candidate-matrix linkage.
advance=m.latest_TA_proposal=='PROPOSE_ADVANCE'
excluded=m.latest_TA_proposal=='PROPOSE_EXCLUDE'
assessed=m.latest_source_review_level!='Not assessed in Batch 1'
abstract=m.latest_source_review_level.str.contains('abstract only',case=False,regex=False)
# Verify every retrieved evidence-ledger source has source status.
assert (set(m[assessed].PMID)-(set(e.PMID)&set(m.PMID)))=={'38139300'} # summary-level partial assessment B01-01-01; no component rows
assert (set(e.PMID)&set(m.PMID))<=set(m[assessed].PMID)
assert assessed.sum()==80 and abstract.sum()==2 and (assessed&~abstract).sum()==78
assert set(m[abstract].PMID)<=set(defer.PMID)
assert len(defer)==81 and defer.PMID.nunique()==81 and len(set(defer.PMID)&set(m[assessed].PMID))==2
initial_priority=set(m[assessed].PMID)|set(defer.PMID)
assert len(initial_priority)==159
assert all(m.loc[m.PMID.isin(initial_priority),'previous_match_status']=='UNMATCHED')
Mmain=set(r[r.proposed_addition_main_reporter=='1'].PMID)
Msite=set(r[r.proposed_addition_site_disruption=='1'].PMID)
Chigh=set(c[c.proposed_addition_higher_support_expanded=='1'].PMID)
Cbroad=set(c[c.proposed_addition_broad_expanded=='1'].PMID)
support=set(c[c.recommended_adjudication.isin(['SUPPORT_EXISTING_ROUND2_KEY','SUPPORT_BASELINE_KEY'])].PMID)|set(r[r.recommended_adjudication=='SUPPORT_EXISTING_REPORTER'].PMID)
assert (Msite|Cbroad|support)<=set(m[assessed&~abstract].PMID)
for label,S0 in [('higher_support_clinical_candidate',Chigh),('broad_clinical_candidate',Cbroad),('main_reporter_candidate',Mmain),('site_disruption_candidate',Msite),('supports_existing_key',support)]:
 m[label]=m.PMID.isin(S0).astype(int)
def role(p):
 if p in Chigh|Mmain:return 'New higher-support conditional and/or main reporter candidate'
 if p in Cbroad:return 'New exploratory clinical candidate only'
 if p in Msite:return 'Separate regional site-deletion reporter candidate'
 if p in support:return 'Support for existing clinical/reporter key; no new key'
 return 'No proposed addition to selected key inventories; retain scope/negative/hold findings in ledger'
def status(row):
 if row.latest_TA_proposal=='PROPOSE_EXCLUDE':return 'Title/abstract exclusion proposed'
 if row.previous_match_status=='RETAINED_IN_PREVIOUS_BIBLIOGRAPHY':return 'Previously retained bibliography (not new assessment)'
 if row.previous_match_status=='EXCLUDED_IN_PREVIOUS_BIBLIOGRAPHY':return 'Previously excluded bibliography (retain audit only)'
 if row.PMID in set(m[abstract].PMID):return 'Abstract-only assessed; full text unavailable'
 if row.PMID in set(m[assessed].PMID):return 'Main-source or partial-source assessed'
 if row.PMID in initial_priority:return 'Priority queue deferred; not full-text assessed'
 return 'Other advanced candidate; not newly source-assessed'
m['audit_screening_stratum']=m.apply(status,axis=1)
m['audit_new_assessment_role']=m.apply(lambda x:role(x.PMID) if x.audit_screening_stratum=='Main-source or partial-source assessed' else '',axis=1)
m['audit_decision_status']='Proposed/recorded provenance; final scientific inclusion not inferred'
assert excluded.sum()==49 and advance.sum()==526
expected={'Title/abstract exclusion proposed':49,'Previously retained bibliography (not new assessment)':135,'Previously excluded bibliography (retain audit only)':5,'Main-source or partial-source assessed':78,'Abstract-only assessed; full text unavailable':2,'Priority queue deferred; not full-text assessed':79,'Other advanced candidate; not newly source-assessed':227}
assert m.audit_screening_stratum.value_counts().to_dict()==expected
m.to_csv(O/'Master_575_search_accounting_reconciled.csv',index=False)
m.loc[m.PMID.isin(initial_priority),['PMID','Title','audit_screening_stratum','latest_evidence_id','latest_source_review_level','latest_clinical_proposal','latest_molecular_proposal','audit_new_assessment_role','higher_support_clinical_candidate','broad_clinical_candidate','main_reporter_candidate','site_disruption_candidate','supports_existing_key']].to_csv(O/'Priority_159_reconciled.csv',index=False)
m.loc[excluded,['PMID','Title','TA_code_after_recheck','exclusion_recheck_reason','linked_notice_PMIDs','TA_author_decision']].to_csv(O/'Screening_exclusion_proposals_49.csv',index=False)
m.loc[assessed&~abstract,['PMID','Title','latest_evidence_id','latest_source_review_level','audit_new_assessment_role','latest_clinical_proposal','latest_molecular_proposal','higher_support_clinical_candidate','broad_clinical_candidate','main_reporter_candidate','site_disruption_candidate','supports_existing_key']].to_csv(O/'Assessed_78_source_roles.csv',index=False)
e[~e.PMID.isin(m.PMID)].to_csv(O/'Additional_source_leads_outside_retrieval.csv',index=False)
# Build summary (units explicit).
rows=[]
def add(stage,metric,n,unit,note=''):rows.append((stage,metric,int(n),unit,note))
for name,n in [('PubMed retrieved',575),('HMDD unique candidate PMIDs',132),('Cross-database duplicate PMIDs',132),('Unique retrieved',575),('Advanced (initial screening only)',526)]:add('retrieval',name,n,'PMIDs')
for k,n in expected.items():add('exclusive retrieval strata',k,n,'PMIDs')
for code,n in m[excluded].TA_code_after_recheck.value_counts().sort_index().items():add('exclusion proposals',code,n,'PMIDs')
for k,n in m[m.audit_new_assessment_role!=''].audit_new_assessment_role.value_counts().items():add('exclusive assessed-source roles',k,n,'PMIDs')
for name,srcs in [('qualified baseline association rows',bq),('expanded baseline association rows',bc),('baseline main reporter rows',br),('expanded baseline and main reporters (union)',bc|br)]:
 add('baseline source links',name,len(srcs),'bibliographic references','Source links on selected entries, not independently verified supporting studies')
 add('baseline source links',name+' — in fresh retrieval',len(srcs&set(old.previous_source_identifier)),'PMIDs')
 add('baseline source links',name+' — not retrieved',len(srcs-set(old.previous_source_identifier)),'historical references')
for label,S0 in [('higher-support clinical',Chigh),('broad clinical',Cbroad),('main reporter',Mmain),('all site disruption',Msite),('higher-support clinical or main reporter',Chigh|Mmain),('broad clinical or main reporter',Cbroad|Mmain),('broad clinical or all site disruption',Cbroad|Msite),('existing-key support only',support-(Cbroad|Msite))]:
 add('new proposed source links',label,len(S0),'PMIDs','Not final scientific inclusion')
add('historical bibliography','previously retained, not retrieved',sum((hist.reconciled_fresh_PMID=='')&hist['Bibliographic decision'].str.startswith('RETAIN')),'references')
add('historical bibliography','previously excluded, not retrieved',sum((hist.reconciled_fresh_PMID=='')&hist['Bibliographic decision'].str.startswith('EXCLUDE')),'references')
add('additional source leads','outside fresh retrieval, separate from previous bibliography',e[~e.PMID.isin(m.PMID)].PMID.nunique(),'PMIDs','Context/assay or shared-cohort reassessment; no new selected key')
pd.DataFrame(rows,columns=['stage','metric','count','unit','qualification']).to_csv(O/'Search_accounting_summary.csv',index=False)
# Append audit events to copy of prior decision log. No underlying author decisions altered.
log=rd('outputs/round2_mondo_statistics/Decision_log_MONDO_and_statistics.csv')
new_event_rows=[
 ('37457712','Status overlay correction','No latest assessment metadata','Restored existing main-source assessment B02-08-01','Batch 02 source audit already present; no scientific key change','SEARCH_AUDIT_METADATA_REPAIR','Evidence_current_batch02.csv','B02-08-01'),
 ('40647380','Status overlay correction','No latest assessment metadata','Restored existing main-source assessment B05-10-01','Batch 05 source audit already present; no scientific key change','SEARCH_AUDIT_METADATA_REPAIR','Evidence_current_batch05.csv','B05-10-01'),
 ('22128589','Historical crosswalk reconciliation','Raw exact matching missed one source','Reconciled prior Lee et al. bibliography link','Existing master records PMID_FROM_FROZEN_S2_AND_EXACT_TITLE; historical-only total 31 rather than raw 32','SEARCH_AUDIT_CROSSWALK','Master_publication_register_575.csv','PMID 22128589'),
 ('ROUND2_SEARCH_FLOW','Search accounting','Incomplete coverage/status tally','575 total; 49 proposed excluded; 526 advanced, partitioned into 135+5 prior, 78 main/partial, 2 abstract, 79 priority deferred, 227 other deferred','All unique PMIDs partitioned; 159 priority resolved; no deferred source treated as scientific exclusion','SEARCH_AUDIT_PARTITION','Search_accounting_summary.csv','exclusive retrieval strata')]
for key,stage,oldv,newv,reason,code,source,location in new_event_rows:
 n=int(log.event_id.iloc[-1].split('-')[-1])+1
 rec={col:'' for col in log.columns}
 rec.update(event_id=f'R2-{n:05d}',date='2026-12-20',record_key=key,stage=stage,prior_decision=oldv,new_decision=newv,reason=reason,code=code,source_file=source,source_location=location,status='Audit verified; final scientific dispositions pending',author_notes='Workflow assent only; no independent scientific inclusion authorization inferred')
 log=pd.concat([log,pd.DataFrame([rec])],ignore_index=True)
log.to_csv(O/'Decision_log_through_search_audit.csv',index=False)
print(pd.DataFrame(rows,columns=['stage','metric','count','unit','qualification']).to_string(index=False,max_colwidth=70))
