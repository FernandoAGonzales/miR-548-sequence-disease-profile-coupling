from pathlib import Path
import csv,re,json,hashlib,collections
ROOT=Path(__file__).resolve().parent
RAW=ROOT/'raw'; OUT=ROOT/'audit';OUT.mkdir(exist_ok=True)
def read(p,delimiter=','):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))
def write(name,rows,fields=None):
 with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
strict=re.compile(r'hsa-mir-548[a-z]*(?:-[0-9]+)?(?:-[35]p)?',re.I)
desc=re.compile(r'(?<!\w)(?:hsa[\s-]*)?(?:mirna|microrna|mirn|mir)[\s-]*548(?![0-9])',re.I)
numeric=re.compile(r'hsa-mir-548[0-9]+',re.I)
h=read(RAW/'alldata_v4.txt','\t'); p=read(RAW/'PubMed_screening_register.csv'); prev=read(RAW/'Previous_inventory_reconciliation.csv')
ids={r['PMID'] for r in p}; assert len(ids)==len(p)==575
exact=[]; supplement=[]; num=[]; matched=[]
for i,r in enumerate(h,1):
 a=bool(strict.fullmatch(r['miRNA'])); b=bool(desc.search(r['description'])); c=bool(numeric.fullmatch(r['miRNA']))
 if not(a or b or c):continue
 q={'HMDD_record_index':i,**r,'identifier_match':a,'description_match':b,'numeric_prefix_flag':c,'in_PubMed':r['PMID'] in ids,'adjudication':'PENDING'}
 if a:exact.append(q)
 elif b:supplement.append(q)
 if c:num.append(q)
 matched.append(q)
A={r['PMID'] for r in exact}; B={r['PMID'] for r in supplement}; C={r['PMID'] for r in num}; union=A|B
assert union<=ids
write('HMDD_identifier_matches.csv',exact);write('HMDD_description_matches_outside_identifier_filter.csv',supplement);write('HMDD_numeric_prefix_flags.csv',num);write('HMDD_all_candidate_rows.csv',matched)
write('HMDD_description_only_publications.csv',[{'PMID':i,'in_PubMed':i in ids,'status':'PENDING','description_rows':sum(r['PMID']==i for r in supplement)} for i in sorted(B-A)])
# Parse PubMed tagged export, preserving available abstracts as screening aids.
records={}; current={}; key=None
for line in (RAW/'PubMed_575_Records_2026-12-11.txt').read_text(encoding='utf-8-sig').splitlines():
 m=re.match(r'^([A-Z0-9]{2,4})\s*- (.*)$',line)
 if m:
  k,v=m.groups()
  if k=='PMID':
   if 'PMID' in current: records[current['PMID'][0]]=current
   current={}
  current.setdefault(k,[]).append(v);key=k
 elif line.startswith('      ') and key:current[key][-1]+=' '+line.strip()
if 'PMID' in current:records[current['PMID'][0]]=current
assert set(records)==ids
ac=collections.Counter(r['PMID'] for r in exact); bc=collections.Counter(r['PMID'] for r in supplement); cc=collections.Counter(r['PMID'] for r in num)
combined=[]
for r in p:
 i=r['PMID']; combined.append({**r,'retrieval_source':'PubMed + HMDD' if i in union else 'PubMed only','HMDD_identifier_rows':ac[i],'HMDD_additional_description_rows':bc[i],'HMDD_numeric_prefix_flag_rows':cc[i],'abstract':' '.join(records[i].get('AB',[]))})
write('Combined_screening_register.csv',combined)
write('Previous_inventory_unmatched_for_reconciliation.csv',[r for r in prev if not r['matched_pmid']])
write('HMDD_publication_index.csv',[{'PMID':i,'identifier_rows':ac[i],'additional_description_rows':bc[i],'numeric_prefix_flag_rows':cc[i],'in_PubMed':i in ids,'previous_match_status':next(r['previous_match_status'] for r in p if r['PMID']==i)} for i in sorted(union)])
q={'HMDD_release':'2023.07','retrieval_date':'2026-12-11','raw_records':len(h),'raw_columns':list(h[0]),'missing_field_values':sum(v is None or v=='' for r in h for v in r.values()),'exact_duplicate_rows':len(h)-len({tuple(r.values()) for r in h}),'identifier_regex':strict.pattern,'description_regex':desc.pattern,'identifier_records':len(exact),'identifier_unique_PMIDs':len(A),'identifier_unique_labels':len({r['miRNA'] for r in exact}),'additional_description_records':len(supplement),'additional_description_PMIDs':len(B),'additional_description_only_PMIDs':len(B-A),'additional_description_only_records':sum(r['PMID'] not in A for r in supplement),'numeric_prefix_flag_records':len(num),'numeric_prefix_flag_PMIDs':len(C),'numeric_prefix_flag_PMIDs_outside_HMDD_union':sorted(C-union),'numeric_prefix_flag_PMIDs_outside_PubMed':sorted(C-ids),'HMDD_union_PMIDs':len(union),'PubMed_unique_PMIDs':len(ids),'overlap':len(union&ids),'HMDD_only_PMIDs':len(union-ids),'PubMed_only_PMIDs':len(ids-union),'combined_unique_PMIDs':len(ids|union),'HMDD_previous_status':dict(collections.Counter(r['previous_match_status'] for r in p if r['PMID'] in union)),'screening':'PENDING; no eligibility changes'}
(OUT/'HMDD_retrieval_QC.json').write_text(json.dumps(q,indent=2)+'\n');print(json.dumps(q,indent=2))
with (OUT/'SHA256_manifest.tsv').open('w') as f:
 f.write('sha256\tpath\n')
 for file in sorted(ROOT.rglob('*')):
  if file.is_file() and file.name!='SHA256_manifest.tsv':f.write(hashlib.sha256(file.read_bytes()).hexdigest()+'\t'+str(file.relative_to(ROOT))+'\n')
