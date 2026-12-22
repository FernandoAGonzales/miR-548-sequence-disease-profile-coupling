#!/usr/bin/env python3
"""Reconcile Round 2 provisional clinical keys; reproduce submission and generate candidate matrices.
Usage: python build_round2_matrices.py BASELINE_SUPPLEMENT.zip MONDO.obo ADJUDICATION_DIR OUTDIR
"""
import argparse,csv,hashlib,io,re,zipfile
from pathlib import Path
from collections import deque
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

parser=argparse.ArgumentParser()
parser.add_argument('baseline',type=Path);parser.add_argument('ontology',type=Path)
parser.add_argument('proposals',type=Path);parser.add_argument('out',type=Path)
args=parser.parse_args()
out=args.out;out.mkdir(parents=True,exist_ok=True)
matdir=out/'matrices';matdir.mkdir(exist_ok=True)
assert hashlib.sha256(args.ontology.read_bytes()).hexdigest()=='2631e8e165d41def1a46749adb1ce0a336c8aba7f6bc0978729592cee8fed60b'
obo=args.ontology.read_text()
assert 'data-version: releases/2026-10-06' in obo
terms={}
for b in obo.split('\n[Term]\n')[1:]:
    i=re.search(r'^id: (MONDO:\d+)',b,re.M)
    n=re.search(r'^name: (.*)',b,re.M)
    if i and n and 'is_obsolete: true' not in b:
        terms[i[1]]=(n[1],re.findall(r'^is_a: (MONDO:\d+)',b,re.M))
def rootpath(mid):
    todo=deque([(mid,)]);seen={mid}
    while todo:
        path=todo.popleft();n=path[-1]
        if n=='MONDO:0000001':return ' > '.join(path)
        for p in terms.get(n,('',[]))[1]:
            if p not in seen:seen.add(p);todo.append(path+(p,))
    return ''
# Manual source-aware mapping into frozen ontology. Category is descriptive, not inferred by ontology.
# keys: source phenotype, ontology accession, scope, descriptive category, justification
entries=[
('Alzheimer disease','0004975','exact','Neurological','Active disease term; generic Alzheimer disease only.'),
('Bronchiolitis obliterans syndrome in DSA-positive lung transplant recipients','0958127','broader','Transplant/alloimmune','Transplant-related BOS anchor; definition does not encode DSA-positive comparator stratum.'),
('Osteoarthritis','0005178','exact','Musculoskeletal','Degenerative joint disease, not classified as inflammatory merely because the tissue may show inflammation.'),
('Non-small cell lung cancer','0005233','exact','Cancer','Same disease concept as inherited NSCLC histology-hold label; preserve original historical qualifier and separate source evidence.'),
('Myelodysplastic syndromes','0018881','exact','Cancer','Clonal hematopoietic neoplasm; grouped with hematologic neoplasia, without assuming subtype.'),
('Rheumatoid arthritis','0008383','exact','Autoimmune','Specific active autoimmune disease term.'),
('Obesity','0011122','exact','Metabolic/endocrine','Obesity disorder; study-specific BMI cutoff remains in evidence record.'),
('Hashimoto thyroiditis','0007699','exact','Autoimmune','Specific autoimmune thyroid disease term.'),
('Takayasu arteritis','0017991','exact','Inflammatory','Rare inflammatory large-vessel vasculitis; avoid assuming proven autoimmune etiology.'),
('Dilated cardiomyopathy','0005021','exact','Cardiovascular/cerebrovascular','Specific cardiomyopathy term; six exploratory candidates only, conflicting seventh held.'),
('Ischemic stroke','1060198','exact','Cardiovascular/cerebrovascular','Stroke due to ischemia; preserve timing and cohort/assay limitations.'),
('Osteoporosis','0005298','exact','Musculoskeletal','Generic osteoporosis; postmenopausal comparison without fracture remains a clinical qualifier.'),
('Acute respiratory distress syndrome','0006502','exact','Inflammatory','Acute inflammatory lung injury syndrome; descriptive grouping, not a claim of infectious etiology.'),
('Acute viral myocarditis','0023161','broader','Infectious','Viral myocarditis does not specify acute presentation; categorize by specified infectious etiology.'),
('Acute graft-versus-host disease','0020546','exact','Transplant/alloimmune','Specific acute GVHD term; not autoimmunity; transplant comparator remains explicit.'),
('Metabolic dysfunction-associated steatotic liver disease','0013209','exact','Metabolic/endocrine','Current MASLD disease term; BMI-confounded normal-weight comparator remains explicit.'),
('Type 2 diabetes','0005148','exact','Metabolic/endocrine','Type 2 diabetes mellitus; no subtype or comorbidity assumed.'),
('Esophageal squamous cell carcinoma','0005580','exact','Cancer','Identical frozen disease concept; new sequence key only.'),
('Glioma','0021042','broader','Cancer','Source title specifies malignant glioma; grade not established in assessment. Broad glioma anchor can comprise benign or malignant glioma; do not assume grade III/IV required by MONDO:0100342.'),
('Growth hormone-secreting pituitary adenoma','0006238','exact','Other neoplastic','Specific growth hormone-producing pituitary gland adenoma; do not equate adenoma with carcinoma or assume a familial syndrome.'),
('Malignant pleural mesothelioma','0005112','exact','Cancer','Specific malignant pleural mesothelioma term.'),
('Primary Sjögren syndrome with dry eye','0010030','broader','Autoimmune','Generic Sjogren syndrome anchor does not encode primary disease with dry eye; preserve phenotype and comparator.'),
('Triple-negative breast cancer','0005494','exact','Cancer','Same frozen disease concept; retain receptor-negative subtype rather than collapse to parent breast cancer.')
]
mapping={p:('MONDO:'+i,s,c,r) for p,i,s,c,r in entries}
assert len(mapping)==23
z=zipfile.ZipFile(args.baseline)
base=pd.read_csv(z.open('S8_Disease_profiles/MONDO_phenotype_mapping.csv')).fillna('')
a=pd.read_csv(args.proposals/'Provisional_clinical_key_inventory.csv').fillna('')
adjud=pd.read_csv(args.proposals/'Clinical_adjudication_proposed.csv').fillna('').set_index('component_id')
a['source_phenotype']=a.phenotype
a['phenotype_reconciled']=a.phenotype.replace({'Non-small cell lung cancer (histology hold)':'Non-small cell lung cancer','Glioma':'Malignant glioma (grade not specified)'})
a['legacy_category']=a.disease_category
a['mapping_rationale']=''
a['clinical_qualifier_evidence']=''
a['root_path']=''
for ix,r in a.iterrows():
    if r.origin=='Round 2 proposal':
        i,s,c,reason=mapping[r.phenotype]
        a.loc[ix,['MONDO_ID','MONDO_label','mapping_scope','disease_category','mapping_rationale','ontology_review','author_status','clinical_qualifier_evidence']]=[i,terms[i][0],s,c,reason,'Active ID and root path verified in frozen MONDO; source-aware mapping proposed','Group strategy accepted to proceed; final scientific lock pending',adjud.loc[r.source_component,'evidence_rationale']]
    else:
        b=base[base['Normalized phenotype']==r.phenotype]
        assert len(b)==1
        b=b.iloc[0]
        assert (b['MONDO ID'],b['Mapping scope'],b.Category)==(r.MONDO_ID,r.mapping_scope,r.disease_category)
        a.loc[ix,['mapping_rationale','clinical_qualifier_evidence','ontology_review']]=[b['Decision rationale'],b['Clinical qualifiers / earlier notes'],'Frozen mapping; active ID and root path confirmed, not independently recertified']
    i=a.loc[ix,'MONDO_ID']
    assert i in terms
    assert terms[i][0]==a.loc[ix,'MONDO_label'],(i,terms[i][0],a.loc[ix,'MONDO_label'])
    rp=rootpath(i);assert rp,i
    a.loc[ix,'root_path']=rp
    a.loc[ix,'direct_is_a_parents']='; '.join(terms[i][1])
a.to_csv(out/'Clinical_MONDO_reconciled.csv',index=False)
mcols=['source_phenotype','phenotype_reconciled','MONDO_ID','MONDO_label','mapping_scope','disease_category','mapping_rationale','root_path','direct_is_a_parents']
a[mcols].drop_duplicates().sort_values('source_phenotype').to_csv(out/'Round2_MONDO_mapping.csv',index=False)
a[a.origin=='Round 2 proposal'][mcols].drop_duplicates().sort_values('source_phenotype').to_csv(out/'Round2_MONDO_mapping_new23.csv',index=False)
a[a.duplicated(['sequence_key','phenotype_reconciled'],keep=False)].to_csv(out/'Reconciled_same_key_duplicates.csv',index=False)
categories=['Cancer','Infectious','Inflammatory','Autoimmune','Neurological','Cardiovascular/cerebrovascular','Metabolic/endocrine','Musculoskeletal','Transplant/alloimmune','Other neoplastic']
scenarios=[('Qualified_v58','qualified'),('Expanded_v58','expanded_v58'),('Expanded_higher_support','expanded_higher_support'),('Expanded_broad','expanded_broad')]
resolutions={'granular':None,'broad':None,'exact':'MONDO_ID','anchor':'MONDO_ID'}
base_order=pd.read_csv(z.open('S8_Disease_profiles/Qualified_granular_all105_tips.csv'))['Tree ID'].tolist()
assert len(base_order)==105 and len(set(base_order))==105
qcs=[];summ=[];cs=[]
for scenario,flag in scenarios:
    d=a[a[flag]==1].copy()
    baseline=scenario.endswith('_v58')
    pcol='phenotype' if baseline else 'phenotype_reconciled'
    keynum=len(d.drop_duplicates(['sequence_key',pcol]))
    for c,n in d.groupby('disease_category').size().items():cs.append((scenario,c,int(n)))
    for resolution in resolutions:
        selected=d[d.mapping_scope=='exact'] if resolution=='exact' else d
        ccol={'granular':pcol,'broad':'disease_category','exact':'MONDO_ID','anchor':'MONDO_ID'}[resolution]
        cols=(categories[:4] if baseline else [x for x in categories if x in set(selected[ccol])]) if resolution=='broad' else sorted(set(selected[ccol]))
        mat=pd.DataFrame(0,index=base_order,columns=cols)
        for r in selected.itertuples():mat.loc['release23.1_all_'+r.sequence_key,getattr(r,ccol)]=1
        mat.index.name='Tree ID'
        if baseline:
            orig_scenario=scenario.split('_')[0]
            suffix={'granular':'granular_all105_tips','broad':'broad_all105_tips','exact':'exact_MONDO_all105','anchor':'anchor_MONDO_all105'}[resolution]
            original=pd.read_csv(z.open(f'S8_Disease_profiles/{orig_scenario}_{suffix}.csv'),index_col=0)
            assert set(mat.columns)==set(original.columns),(scenario,resolution,set(mat.columns)^set(original.columns))
            assert set(mat.index)==set(original.index)
            mat=mat.loc[original.index,original.columns]
            assert mat.equals(original.astype(int)),(scenario,resolution)
            qcs.append((scenario,resolution,'PASS',len(mat),len(mat.columns),int(mat.values.sum())))
        occ=mat.loc[mat.sum(axis=1)>0];dist=pdist(occ.values,'jaccard')
        mat.to_csv(matdir/f'{scenario}_{resolution}_all105.csv')
        occ.to_csv(matdir/f'{scenario}_{resolution}_occupied.csv')
        summ.append((scenario,resolution,len(d),keynum,len(occ),len(mat.columns),int(mat.values.sum()),len(dist),sum(dist==1),len(np.unique(dist))))
pd.DataFrame(summ,columns=['scenario','resolution','source_key_rows','reconciled_granular_keys','occupied_sequences','columns','positive_cells','pairs','pairs_no_overlap','distinct_distances']).to_csv(out/'Matrix_summary.csv',index=False)
pd.DataFrame(qcs,columns=['scenario','resolution','baseline_cellwise_match','n_rows','n_columns','positive_cells']).to_csv(out/'Baseline_reproduction_QC.csv',index=False)
pd.DataFrame(cs,columns=['scenario','descriptive_category','source_key_rows']).to_csv(out/'Category_summary.csv',index=False)
log=pd.read_csv(args.proposals/'Decision_log_adjudication_proposed.csv').fillna('')
new=[]
def event(key,stage,prior,decision,reason,code,source,location,status):
    new.append({'event_id':f'R2-{1508+len(new):05d}','date':'2026-12-20','record_key':key,'stage':stage,'prior_decision':prior,'new_decision':decision,'reason':reason,'code':code,'source_file':source,'source_location':location,'status':status,'author_decision':'','author_notes':'User agreed to proceed with group strategy after baseline verification; detailed scientific classifications remain proposed.'})
event('ROUND2_GROUP_STRATEGY','Group workflow approval','Pending group workflow','Proceed to candidate matrix reconciliation','User replied Ok after verified submitted baseline and group recommendations. No inference of individual assay re-verification.','WORKFLOW_ASSENT','Round2_first_round_baseline_verification.md','Author correspondence','Proceed; final lock pending')
for p,(i,s,c,reason) in mapping.items():
    event(p,'MONDO reconciliation','Unmapped or inherited disease concept',f'{i}; {s}; {c}',reason,'MONDO_MAPPING_PROPOSAL','mondo.obo',i,'Active ID/root checked; author final lock pending')
event('ROUND2_NSCLC_NORMALIZATION','Granular key normalization','NSCLC separate historical label','Merge generic NSCLC phenotype labels in new scenarios only','Same MONDO ID; clinical histology hold retained in source row; submitted matrices untouched.','NORMALIZE_LABEL','Clinical_MONDO_reconciled.csv','MONDO:0005233','Proposed')
event('ROUND2_CATEGORY_EXTENSION','Descriptive grouping','Four legacy categories','Add six categories for new expanded scenarios','Do not force neurological, metabolic, musculoskeletal, cardiovascular, transplant/alloimmune, or adenoma phenotypes into the four old classes. Original categories remain intact.','CATEGORY_EXTENSION','Category_summary.csv','All new categories','Proposed')
pd.concat([log,pd.DataFrame(new)],ignore_index=True).to_csv(out/'Decision_log_MONDO_proposed.csv',index=False)
print(pd.read_csv(out/'Matrix_summary.csv').to_string(index=False))
