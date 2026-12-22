#!/usr/bin/env python3
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib as mpl
O=Path(__file__).resolve().parents[2]/'S2_Source_evidence'/'Round2'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(9,7.8));ax.set_xlim(0,10);ax.set_ylim(0,10);ax.axis('off')
def box(x,y,w,h,t,fill='#f3f6f6',ec='#65808a',fs=9,weight='normal'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.035,rounding_size=.07',facecolor=fill,edgecolor=ec,lw=1.0))
 ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,weight=weight,color='#203039')
def line(x,y,xx,yy):
 ax.add_patch(FancyArrowPatch((x,y),(xx,yy),arrowstyle='-|>',mutation_scale=10,color='#6e7b80',lw=1.05,shrinkA=2,shrinkB=2))
box(.3,8.7,4.4,.9,'PubMed\n575 unique PMIDs',weight='bold')
box(5.3,8.7,4.4,.9,'HMDD v4.0\n132 candidate PMIDs',weight='bold')
line(2.5,8.7,4.05,8.0);line(7.5,8.7,5.95,8.0)
box(2.8,7.23,4.4,.76,'575 unique records\n132 cross-database duplicates removed',weight='bold')
line(5,7.23,5,6.68)
box(2.8,5.95,4.4,.73,'Initial title/abstract screening\n575 retrieved records')
line(5,5.95,5,5.35);line(7.2,6.32,7.47,6.32)
box(7.5,5.28,2.2,2.1,'49 confirmed exclusions\n\n6 unrelated identifiers/\nnon-human\n10 reviews/syntheses\n15 no eligible evidence\napparent\n18 linked notices',fill='#faf6ef',ec='#b97b23',fs=8)
box(2.8,4.62,4.4,.73,'526 records advanced\nNot 526 included studies',weight='bold')
line(4.25,4.62,2.25,3.97);line(5.75,4.62,7.75,3.97)
box(.3,3.04,3.95,.92,'140 previously catalogued\n135 retained; 5 previously excluded\n(not a new assessment)',fs=8.6)
box(5.25,3.04,4.45,.92,'386 newly identified candidates\n159 prioritized; 227 outside priority queue',weight='bold',fs=8.6)
# Use a branch from the new-candidate box to three distinct disposition boxes.
line(6.0,3.04,3.85,2.48);line(7.5,3.04,6.2,2.48);line(8.9,3.04,8.83,2.48)
box(2.6,1.4,2.5,1.07,'78 main-source or\npartial-source assessed',fill='#e8f1ef',ec='#427a71',fs=8.4)
box(5.23,1.4,1.95,1.07,'2 abstract only\nFull text unavailable',fill='#faf6ef',ec='#b97b23',fs=8.4)
box(7.33,1.4,2.45,1.07,'306 not source-assessed\n79 priority deferred\n227 other candidates',fill='#faf6ef',ec='#b97b23',fs=8.3)
box(.3,.4,9.4,.68,'Historical provenance outside the fresh retrieval: 31 records (30 previously retained + 1 excluded).\nUnassessed records are unresolved, not excluded. The flow is not a full-text PRISMA selection.',fill='#fff',ec='#b5c0c3',fs=8.8)
fig.text(.5,.965,'Supplementary retrieval and focused evidence update — 11 December 2026',fontsize=12,weight='bold',ha='center')
fig.subplots_adjust(left=.02,right=.98,bottom=.04,top=.94)
for ext in ['pdf','svg','png']:fig.savefig(O/f'Search_flow_Round2_confirmed.{ext}',dpi=450,bbox_inches='tight',facecolor='white')
