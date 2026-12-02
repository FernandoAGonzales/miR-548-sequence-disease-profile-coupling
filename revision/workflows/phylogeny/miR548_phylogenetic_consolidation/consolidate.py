from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from statistics import mean,median
import re,csv,hashlib,sys,json,math
from Bio import Phylo,SeqIO
from artifact_tool import Workbook,SpreadsheetFile,Blob
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
out=Path(sys.argv[2]) if len(sys.argv)>2 else base/'miR548_phylogenetic_consolidation';out.mkdir(exist_ok=True)
sheets={};sources=set()
def src(name):
 p=base/name;assert p.exists(),p;sources.add(p);return p
def table(name,head,rows):sheets[name]=[head]+list(rows)
def fasta(name):return {r.id:str(r.seq).upper().replace('U','T') for r in SeqIO.parse(src(name),'fasta')}
reference={};byseq=defaultdict(list)
for r in SeqIO.parse(src('mature.fa'),'fasta'):
 if r.id.startswith('hsa-miR-548') and r.id.endswith(('-3p','-5p')):
  a=r.description.split()[1]; s=str(r.seq).replace('U','T'); reference[r.id+'_'+a]=s;byseq[s].append((r.id,a,r.id[-2:]))
assert len(reference)==112 and len(byseq)==105
aligns={};alrows=[];colrows=[];cross=[]
for arm in ['3p','5p','all']:
 for kind in ['accessions','unique']:
  k=arm+'_'+kind; fn=f'release23.1_{k}_MEGA.fas';a=fasta(fn);aligns[k]=a;n=len(a);L=len(next(iter(a.values())));assert all(len(s)==L and set(s)<=set('ACGT-') for s in a.values()); ref={i:s for i,s in reference.items() if arm=='all' or i.split('_')[0].endswith(arm)};u={i:s.replace('-','') for i,s in a.items()};assert (u==ref if kind=='accessions' else len(set(u.values()))==n and set(u.values())==set(ref.values()))
  occ=[];info=[]
  for j in range(L):
   c=Counter(s[j] for s in a.values());g=c.pop('-',0);v=n-g;pi=sum(x>=2 for x in c.values())>=2;occ.append(v);info.append(pi);colrows.append([k,j+1,v,g,v/n,*[c.get(x,0) for x in 'ACGT'],pi])
  alrows.append([k,n,len(set(u.values())),L,min(map(len,u.values())),max(map(len,u.values())),sum(n-x for x in occ),sum(n-x for x in occ)/(n*L),sum('-' in s.strip('-') for s in a.values()),sum(x==n for x in occ),sum(x/n>=.95 for x in occ),sum(x/n>=.8 for x in occ),sum(info),sum(p and x/n>=.8 for p,x in zip(info,occ)),fn])
  if kind=='unique':
   for i,s in u.items():
    ms=byseq[s]; arms=sorted(set(x[2] for x in ms));assert len(arms)==1;cross.append([k,i,s.replace('T','U'),s[1:8].replace('T','U'),arms[0],'; '.join(x[0] for x in ms),'; '.join(x[1] for x in ms),len(ms)])
table('S6 Alignment QC',['Dataset','Records','Distinct','Columns','Min nt','Max nt','Gap cells','Gap fraction','Internal-gap records','100% occupancy','≥95% occupancy','≥80% occupancy','Informative sites','Informative ≥80%','Source FASTA'],alrows)
table('Column QC',['Dataset','Column','Non-gap n','Gap n','Occupancy','A','C','G','T','Parsimony informative'],colrows)
table('S4 Tip crosswalk',['Dataset','Tree ID','Mature RNA','Seed nt 2–8','Annotated arm','All names','All MIMATs','Accessions'],cross)
# model selection exports: exact input filenames, one row per candidate
prefix={'3p_accessions':'3p_accessions_  _','3p_unique':'3p_unique_51_','5p_accessions':'5p_accessions_59_','5p_unique':'5p_unique_54_','all_accessions':'all_accessions_112_','all_unique':'all_unique_105_'}
models=[];best=[];bestmap={}
for k,p in prefix.items():
 for site in ['AllSites','PartialDeletion80']:
  fn=p+'ModelSelection_'+site+'.xlsx';w=SpreadsheetFile.import_xlsx(Blob.load(str(src(fn))));s=w.worksheets.get_item_at(0);vals=s.get_range('A1:X60').values;assert vals[0][:5]==['Model','#Param','BIC','AICc','lnL'];rs=[r for r in vals[1:] if isinstance(r[0],str) and isinstance(r[2],(int,float))];assert len(rs)==24,(fn,len(rs));rs.sort(key=lambda r:r[2]);b=rs[0];bestmap[k,site]=b;best.append([k,site,b[0],b[2],b[3],b[4],rs[1][0],rs[1][2]-b[2],min(rs,key=lambda r:r[3])[0],fn]);
  for rank,r in enumerate(rs,1):models.append([k,site,rank,*r[:8],r[2]-b[2],fn])
table('S5 Best models',['Dataset','Sites','Best BIC model','BIC','AICc','lnL','Runner-up','ΔBIC runner-up','Best AICc model','Source workbook'],best)
table('S5 All models',['Dataset','Sites','BIC rank','Model','Parameters','BIC','AICc','lnL','Invariant fraction','Gamma','R','ΔBIC','Source workbook'],models)
# original and exploratory trees. NNI/SPR level from run protocol, not caption.
configs=[('3p_NNI_full','3p_unique','AllSites','T92+I','NNI','NJ/MP',2000,'3p_unique_51_ML_T92I_AllSites'),('3p_NNI_80','3p_unique','PartialDeletion80','T92','NNI','NJ/MP',2000,'3p_unique_51_ML_T92_PartialDeletion80'),('5p_NNI_full','5p_unique','AllSites','K2+I','NNI','NJ/MP',2000,'5p_unique_54_ML_K2I_AllSites'),('5p_NNI_80','5p_unique','PartialDeletion80','K2','NNI','NJ/MP',2000,'5p_unique_54_ML_K2_PartialDeletion80'),('all_NNI_full','all_unique','AllSites','T92','NNI','NJ/MP',2000,'all_unique_105_ML_T92_AllSites'),('all_NNI_80','all_unique','PartialDeletion80','K2+G','NNI','NJ/MP',2000,'all_unique_105_ML_K2G_PartialDeletion80'),('3p_SPR_full','3p_unique','AllSites','T92+I','SPR5','NJ',2000,'3p_unique_51_ML_T92I_AllSites_SPR5_NJ_BS2000'),('all_SPR_full','all_unique','AllSites','T92','SPR5','NJ',2000,'all_unique_105_ML_T92_AllSites_SPR5_NJ_BS2000'),('3p_SPR_NJMP_noBS','3p_unique','AllSites','T92+I','SPR5','NJ/MP',0,'3p_unique_51_ML_T92I_AllSites_SPR5_NoBootstrap'),('3p_SPR_NJ_noBS','3p_unique','AllSites','T92+I','SPR5','NJ',0,'3p_unique_51_ML_T92I_AllSites_SPR5_NJ_NoBootstrap(1)'),('all_SPR_NJ_I_noBS','all_unique','AllSites','T92+I','SPR5','NJ',0,'3p_unique_51_ML_T92I_AllSites_SPR5_NJ_NoBootstrap'),('all_SPR_NJ_noBS','all_unique','AllSites','T92','SPR5','NJ',0,'all_unique_105_ML_T92_AllSites_SPR5_NJ_NoBootstrap')]
def canonical(a,b):return tuple(sorted(a if (len(a),tuple(sorted(a)))<=(len(b),tuple(sorted(b))) else b))
def parse(fn,expected,bs,cons=False):
 t=Phylo.read(src(fn),'newick');tips=[x.name for x in t.get_terminals()];assert len(tips)==len(set(tips)) and set(tips)==expected,(fn,len(tips));sp={};term=[]
 for c in t.find_clades():
  if c==t.root:continue
  if not cons:assert c.branch_length is not None and c.branch_length>=0
  if c.is_terminal():term.append(c.branch_length);continue
  a={x.name for x in c.get_terminals()};b=expected-a
  if min(len(a),len(b))<2:continue
  key=canonical(a,b);assert key not in sp;sp[key]=(c.branch_length, None if c.confidence is None else 100*c.confidence)
 if not cons:assert len(sp)==len(tips)-3 and all((v[1] is not None)==bool(bs) for v in sp.values())
 return t,sp,term
tr=[];splits=[];consrows=[];trees={};bins=[];cfgmap={}
for tid,k,site,model,search,start,bs,stem in configs:
 fn=stem+('_Original' if bs else '')+'.nwk';cap=stem+'.txt';txt=src(cap).read_text();n=int(re.search(r'(\d+) nucleotide sequences',txt)[1]);L=int(re.search(r'(\d+) positions',txt)[1]);m=re.search(r'log likelihood \(([-\d.]+)\)',txt);ll=float(m[1]) if m else -305.73 if tid=='3p_NNI_full' else None;assert ll is not None;assert n==len(aligns[k]);assert L==next(r[3] if site=='AllSites' else r[11] for r in alrows if r[0]==k);assert ('2,000 replicates' in txt)==bool(bs);t,sp,term=parse(fn,set(aligns[k]),bs);trees[tid]=sp;cfgmap[tid]=(k,site,model,bs);supports=[v[1] for v in sp.values()] if bs else [];lens=[v[0] for v in sp.values()];ref=bestmap[k,site];invariant=re.search(r'([\d.]+)% of sites to be evolutionarily invariable',txt);gamma=re.search(r'parameter = ([\d.]+)',txt)
 tr.append([tid,k,site,model,search,start,bs,n,L,ll,ref[0],ref[4],ll-ref[4] if ref[0]==model else None,float(invariant[1])/100 if invariant else None,float(gamma[1]) if gamma else None,len(sp),sum(x==0 for x in lens),sum(x==0 for x in term),sum(lens)+sum(term),mean(supports) if bs else None,median(supports) if bs else None,max(supports) if bs else None,*[sum(x>=z for x in supports) if bs else None for z in [50,70,90]],fn,cap,'Accidental combined run; filename incorrectly says 3p' if tid=='all_SPR_NJ_I_noBS' else 'Primary Figure 5' if tid=='all_SPR_full' else 'lnL from prior recorded result, not saved consensus caption' if tid=='3p_NNI_full' else ''])
 for i,(key,(length,support)) in enumerate(sorted(sp.items()),1):splits.append([tid,i,len(key),'; '.join(key),length,support])
 if bs:
  bins.append([tid,*[sum(lo<=x<hi for x in supports) for lo,hi in [(0,10),(10,25),(25,50),(50,70),(70,90),(90,101)]]]);cf=stem+'_Consensus_comma_repaired.nwk';_,cs,_=parse(cf,set(aligns[k]),bs,True);raw=stem+'_Consensus.nwk';src(raw);same=sum(key in sp and abs(sp[key][1]-v[1])<1e-8 for key,v in cs.items());consrows.append([tid,len(cs),same,sum(v[1]>=50 for v in sp.values()),len(cs)==same==sum(v[1]>=50 for v in sp.values()),raw,cf])
table('S6 Tree QC',['Run','Dataset','Sites','Model','Search protocol','Start','Bootstraps','Tips','Sites used','lnL','BIC-best model','Model-selection lnL','ΔlnL vs model selection','Invariant fraction','Gamma shape','Internal splits','Zero internal','Zero terminal','Total length','Mean BS %','Median BS %','Max BS %','BS ≥50','BS ≥70','BS ≥90','Source Newick','Source caption','Note'],tr)
table('S7 Bootstrap bins',['Run','0–<10','10–<25','25–<50','50–<70','70–<90','90–100'],bins)
table('Consensus QC',['Run','Consensus splits','Matching original support','Original ≥50 splits','Exact match','Raw consensus','Repaired consensus'],consrows)
table('All internal splits',['Run','Split number','Smaller side size','Canonical side IDs','Branch length','Bootstrap %'],splits)
rf=[]
for a,b in combinations(trees,2):
 if cfgmap[a][0]!=cfgmap[b][0]:continue
 sa=set(trees[a]);sb=set(trees[b]);pa={x for x in sa if trees[a][x][0]>0};pb={x for x in sb if trees[b][x][0]>0};d=len(sa^sb);dp=len(pa^pb);rf.append([a,b,len(sa),len(sb),len(sa&sb),d,d/(len(sa)+len(sb)),len(pa),len(pb),len(pa&pb),dp,dp/(len(pa)+len(pb)) if pa or pb else None])
table('S7 Topology RF',['Run A','Run B','Splits A','Splits B','Shared','RF','Normalized RF','Positive A','Positive B','Shared positive','Positive RF','Positive RF normalized'],rf)
# all splits with >=50 support in any bootstrap run per dataset, mapping to original names
lookup={r[1]:r for r in cross};sr=[];arms=[];exception=[]
for k in ['3p_unique','5p_unique','all_unique']:
 ids=[tid for tid in trees if cfgmap[tid][0]==k and cfgmap[tid][3]];keys=set.union(*[{key for key,v in trees[tid].items() if v[1]>=50} for tid in ids]);alltips=set(aligns[k]);
 for key in sorted(keys,key=lambda x:(len(x),x)):
  a=set(key);b=alltips-a;names=' | '.join(lookup[x][5] for x in key);row=[k,len(a),len(b),'; '.join(key),names]+[trees[t].get(key,(None,None))[1] for t in ids];sr.append(row+[None]*(3-len(ids)))
  if k=='all_unique' and len(a)>2:
   ca=Counter(lookup[x][4] for x in a);cb=Counter(lookup[x][4] for x in b);agreement=max(ca['3p']+cb['5p'],ca['5p']+cb['3p']);arms.append([len(a),len(b),ca['3p'],ca['5p'],cb['3p'],cb['5p'],agreement,agreement/len(alltips),'; '.join(key),*row[5:]])
   if agreement>=100:
    aarm='3p' if ca['3p']>ca['5p'] else '5p';barm='5p' if aarm=='3p' else '3p'
    for side,arm in [(a,aarm),(b,barm)]:
     for x in sorted(side):
      if lookup[x][4]!=arm:
       seq=aligns[k][x];oc=[j for j in range(len(seq)) if sum(s[j]!='-' for s in aligns[k].values())/len(alltips)>=.8];exception.append([x,lookup[x][5],lookup[x][6],lookup[x][4],arm,lookup[x][2],lookup[x][3],len(seq.replace('-','')),sum(seq[j]!='-' for j in oc)])
table('S7 Supported splits',['Dataset','Side size','Other side size','Canonical side IDs','Canonical side names','NNI full BS %','NNI 80 BS %','SPR full BS %'],sr)
table('Arm bipartitions',['Side A n','Side B n','A 3p','A 5p','B 3p','B 5p','Arm agreement n','Arm agreement fraction','Side A IDs','NNI full BS %','NNI 80 BS %','SPR full BS %'],arms)
table('Arm exceptions',['Combined ID','Name','MIMAT','Annotated arm','Group enriched arm','Mature RNA','Seed','Length','Residues retained 80%'],exception)
# Audit duplicate model exports against canonical using exact byte hash (data equivalence not assumed)
for name in ['All_accessions_  _ModelSelection_AllSites.xlsx','All_accessions_  _ModelSelection_PartialDeletion80.xlsx','All_unique_  _ModelSelection_AllSites.xlsx','All_unique_  _ModelSelection_PartialDeletion80.xlsx']:
 src(name)
src('miR548_OPTION_B_MANUSCRIPT_REVISION_NOTES_v18.md')
table('Source manifest',['Source path','SHA256','Bytes'],[[str(p.relative_to(base)),hashlib.sha256(p.read_bytes()).hexdigest(),p.stat().st_size] for p in sorted(sources)])
notes=[['Purpose','Provisional S4–S7 phylogenetic consolidation; primary Figure 5 is all_SPR_full.'],['Inputs','Frozen supplied mature.fa and six MEGA aligned FASTAs; no new database retrieval.'],['Model selection','BIC is ranked within each dataset and site treatment. 12 runs × 24 models. AICc may favor other models.'],['3p original NNI lnL','The saved caption is consensus-only; −305.73 comes from the prior recorded result (revision notes v18), not the original caption.'],['Likelihood','Only compare same dataset, retained sites and model. Model-selection likelihood need not equal final tree-search likelihood.'],['Search provenance','NNI and SPR5 settings are from recorded workflow; not explicitly in MEGA captions. No MTS execution performed.'],['Bootstrap scale','Newick internal labels are proportions (0–1); converted to percent. Missing values are blank, not zero.'],['Split definition','Unrooted nontrivial bipartitions; canonical smaller side, lexicographic tie-break. Zero-length branches are counted separately.'],['RF','Symmetric difference of split sets divided by total splits. Positive-only RF uses strictly positive branch lengths; denominator is sum of positive split counts.'],['Consensus','Previously repaired copies retained; match to original tree splits and support verified independently; raw malformed exports retained.'],['Accidental run','3p...SPR5_NJ_NoBootstrap without (1) is actually 105 tips, T92+I; (1) is intended 51-tip run.'],['Supported split table','Blank means split absent from displayed tree or run not performed, not zero support. Only splits reaching ≥50% in at least one bootstrap reconstruction listed.'],['Arm exceptions','Mature-sequence placements do not prove arm switching or annotation errors. No precursor structural claims revalidated in this step.'],['Limitations','Short alignments, extensive missing data, numerous zero branches and low support limit phylogenetic resolution. All-sites means no column deletion, not full occupancy.'],['Scope','No clinical matrix or Figure 5 graphic generated yet. Supplementary numbering remains provisional.']]
table('READ ME',['Topic','Definition / decision'],notes)
# workbook and CSVs
w=Workbook.create()
for name in ['READ ME']+[n for n in sheets if n!='READ ME']:
 rows=sheets[name];sh=w.worksheets.add(name);ncol=len(rows[0]);assert all(len(r)==ncol for r in rows),(name,[len(r) for r in rows]);sh.get_range_by_indexes(0,0,len(rows),ncol).values=rows;header=sh.get_range_by_indexes(0,0,1,ncol);header.format={'fill':'#17465C','font':{'bold':True,'color':'#FFFFFF'},'wrap_text':True,'row_height':32};sh.freeze_panes.freeze_rows(1)
 for j,h in enumerate(rows[0]):
  col=sh.get_range_by_indexes(0,j,len(rows),1);m=max(len(str(x[j])) if x[j] is not None else 0 for x in rows);col.format.column_width=min(42,max(13,m*.85+2));
  if 'fraction' in h.lower() or h=='Occupancy':sh.get_range_by_indexes(1,j,len(rows)-1,1).set_number_format('0.00%')
  elif any(x in h for x in ['lnL','BIC','AICc','RF normalized','Normalized RF','Total length','Branch length','Gamma']):sh.get_range_by_indexes(1,j,len(rows)-1,1).set_number_format('0.0000')
 if name=='READ ME':sh.get_range('B:B').format.column_width=100;sh.get_range(f'B2:B{len(rows)}').format.wrap_text=True;sh.get_range(f'A2:B{len(rows)}').format.row_height=36
 if name=='S6 Tree QC':sh.get_range('A2:A13').format.font.bold=True
 with open(out/(re.sub(r'[^A-Za-z0-9]+','_',name)+'.csv'),'w',newline='',encoding='utf-8') as f:csv.writer(f).writerows(rows)
print(w.inspect({'kind':'table','range':'S6 Tree QC!A1:J13','table_max_rows':13,'table_max_cols':10}).ndjson)
SpreadsheetFile.export_xlsx(w).save(str(out/'miR548_Phylogenetic_Supplement_S4-S7.xlsx'))
print('TREE QC',json.dumps(tr));print('ARM',arms,exception);print('CONSENSUS',consrows);print('MODEL',best);print('RF',rf)
