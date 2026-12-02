from pathlib import Path
import textwrap, shutil
import pandas as pd
import numpy as np
from PIL import Image, ImageDraw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
from matplotlib.lines import Line2D

BASE=Path(__file__).resolve().parent
ATLAS=BASE/'S1_Clinical_atlas.csv'
DATA=pd.read_csv(ATLAS)
COUNTS=pd.crosstab(DATA['Disease'], DATA['Evidence type'])
Q='Qualified clinical association'; C='Conditional clinical association (expanded only)'
TEAL='#204650'; OCHRE='#B67520'; BLACK='#253038'; LINE='#83929A'; PALE='#F4F6F7'
CAT={'Infectious':'#2166AC','Inflammatory':'#C85050','Autoimmune':'#198457','Cancer':'#506B76'}
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','font.size':12})
# Names are exactly those in the v54 atlas, including its clinical qualifiers.
# Grouping is a visual organizational choice, not an additional disease classification.
f2_left=[('Respiratory / sinonasal', [
('Chronic Pseudomonas aeruginosa infection in cystic fibrosis','Infectious'),
('Chronic rhinosinusitis with nasal polyps','Inflammatory'),
('Pediatric bronchial asthma','Inflammatory')],(.41,.59)),
('Hepatobiliary / pancreatic',[
('Chronic hepatitis B infection','Infectious'),('Hepatitis C virus infection','Infectious'),
('Acute pancreatitis','Inflammatory'),('Moderate/severe acute pancreatitis','Inflammatory')],(.39,.36)),
('Renal', [('Mesangial proliferative glomerulonephritis','Inflammatory')],(.38,.28))]
f2_right=[('Central nervous system',[('Subacute sclerosing panencephalitis','Infectious')],(.54,.92)),
('Hematopoietic / circulating cells',[('HTLV-2 infection (pooled PBMC)','Infectious')],(.76,.59)),
('Neuromuscular / immune',[('Myasthenia gravis with thymic hyperplasia','Autoimmune')],(.56,.69)),
('Pregnancy / obstetric',[('Preeclampsia','Inflammatory'),('Preterm birth with acute chorioamnionitis','Inflammatory')],None)]
f3_left=[('Endocrine / thyroid',[(x,'Cancer') for x in ['Papillary thyroid carcinoma','Follicular-variant papillary thyroid carcinoma']],(.52,.76)),
('Hematopoietic / lymphatic',[('Multiple myeloma','Cancer')],(.23,.57)),
('Digestive / hepatopancreatic',[(x,'Cancer') for x in ['Esophageal adenocarcinoma','Esophageal squamous cell carcinoma','Gastric cancer','Hepatocellular carcinoma','Pancreatic carcinoma','Colorectal cancer']],(.39,.37)),
('Skeletal (site unspecified)', [('Osteosarcoma','Cancer')],None)]
f3_right=[('Central nervous system',[('Astrocytoma WHO II–IV','Cancer')],(.55,.92)),
('Head and neck',[(x,'Cancer') for x in ['Hypopharyngeal squamous cell carcinoma','Laryngeal squamous cell carcinoma','Nasopharyngeal carcinoma']],(.57,.78)),
('Respiratory',[(x,'Cancer') for x in ['Lung adenocarcinoma','Lung squamous cell carcinoma','Non-small cell lung cancer (histology hold)']],(.60,.57)),
('Breast',[(x,'Cancer') for x in ['Breast cancer','Stage I breast carcinoma','Triple-negative breast cancer']],None),
('Gynecologic',[(x,'Cancer') for x in ['Ovarian carcinoma','Endometrial carcinoma','Grade 2 endometrioid endometrial carcinoma']],None)]

# Body crop is derived from original submitted Figure 2; old leaders/labels removed.
body=np.asarray(Image.open(BASE/'anatomy_base.png').convert('RGB'))
BODY=(.368,.145,.264,.746)

def counts(name):
    return int(COUNTS.loc[name,Q]),int(COUNTS.loc[name,C])

def wrap(name):
    return '\n'.join(textwrap.wrap(name,width=40,break_long_words=False,break_on_hyphens=False))

def block_measure(groups):
    return sum(1.13+sum(1.10+0.70*(wrap(n).count('\n')) for n,c in rows)+0.38 for g,rows,a in groups)

def make(number,left,right):
    fig=plt.figure(figsize=(16,10.5),facecolor='white')
    ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,1);ax.set_ylim(0,1);ax.set_axis_off()
    x,y,w,h=BODY
    # Separate aspect-auto axes preserves the body geometry at the chosen physical size.
    iax=fig.add_axes([x,y,w,h],zorder=1);iax.imshow(body,aspect='auto',interpolation='lanczos');iax.set_axis_off()
    ax.set_zorder(2); ax.patch.set_visible(False)
    # Legend at top, no duplicate figure title (Reviewer 2).
    ax.text(.5,.973,'Evidence tier per clinical phenotype',ha='center',va='center',fontsize=15,fontweight='bold',color=BLACK)
    for xx,col,lab in [(.27,TEAL,'Q  Qualified'),(.45,OCHRE,'C  Additional conditional-only'),(.72,BLACK,'T  Expanded total (Q + C)')]:
        ax.add_patch(FancyBboxPatch((xx-.018,.938),.015,.018,boxstyle='round,pad=0.001,rounding_size=0.002',fc=col,ec='none'))
        ax.text(xx,.947,lab,ha='left',va='center',fontsize=12,color=BLACK)
    # fit tallest side to common vertical range; shorter side retains breathing room
    max_units=max(block_measure(left),block_measure(right))
    unit=min(.80/max_units,.047)
    points=[]; allrows=[]
    def side(groups,x0,x1,side):
        width=x1-x0; yy=.895
        # headers on each side
        for xx,lab in [(x1-.088,'Q'),(x1-.052,'C'),(x1-.016,'T')]:
            ax.text(xx,.916,lab,ha='center',va='center',fontsize=11.4,fontweight='bold',color=BLACK)
        for g,rows,anchor in groups:
            top=yy
            gh=1.13*unit
            heights=[(1.10+.70*wrap(n).count('\n'))*unit for n,c in rows]
            bottom=top-gh-sum(heights)
            # connector goes behind the group and terminates at broad anatomical region
            if anchor:
                ex=x+w*anchor[0]; ey=y+h*anchor[1]
                p1=(x1 if side=='L' else x0,top-gh*.5)
                elbow=(x-.006 if side=='L' else x+w+.006,p1[1])
                ax.plot([p1[0],elbow[0],ex],[p1[1],elbow[1],ey],color=LINE,lw=1.10,zorder=2.2,solid_capstyle='round')
                ax.add_patch(Circle((ex,ey),.0035,fc='white',ec=LINE,lw=.9,zorder=2.5))
            ax.add_patch(FancyBboxPatch((x0,bottom),width,top-bottom,boxstyle='round,pad=0.002,rounding_size=0.005',fc='white',ec='#CBD4D9',lw=.85,zorder=3))
            ax.add_patch(FancyBboxPatch((x0+.002,top-gh+.001),width-.004,gh-.002,boxstyle='round,pad=0.001,rounding_size=0.003',fc=PALE,ec='none',zorder=3.1))
            ax.text(x0+.008,top-gh*.49,g,fontsize=13.0,fontweight='bold',va='center',color=BLACK,zorder=4)
            rowtop=top-gh
            for (name,cat),rh in zip(rows,heights):
                mid=rowtop-rh/2; q,c=counts(name); t=q+c
                ax.add_patch(Circle((x0+.011,mid),.0038,fc=CAT[cat],ec='none',zorder=4))
                ax.text(x0+.021,mid,wrap(name),va='center',ha='left',fontsize=11.5,color=BLACK,linespacing=1.10,zorder=4)
                for xx,v,col in [(x1-.088,q,TEAL),(x1-.052,c,OCHRE)]:
                    ax.add_patch(FancyBboxPatch((xx-.012,mid-.011),.024,.022,boxstyle='round,pad=0.001,rounding_size=0.003',fc=col if v else '#EEF1F2',ec='none',zorder=4))
                    ax.text(xx,mid,str(v),ha='center',va='center',fontsize=11.7,fontweight='bold',color='white' if v else '#71818A',zorder=5)
                ax.text(x1-.016,mid,str(t),ha='center',va='center',fontsize=12.0,fontweight='bold',color=BLACK,zorder=4)
                allrows.append((number,g,cat,name,q,c,t))
                rowtop-=rh
                if rowtop>bottom+.005: ax.plot([x0+.008,x1-.008],[rowtop,rowtop],lw=.45,color='#E5E9EA',zorder=3.5)
            yy=bottom-.38*unit
    side(left,.014,.355,'L');side(right,.645,.986,'R')
    # bottom note/legend separates category from evidence tier
    if number==2:
        legend=[('Infectious diseases','Infectious'),('Inflammatory diseases','Inflammatory'),('Autoimmune diseases','Autoimmune')]
        for xx,(lab,cat) in zip([.22,.45,.70],legend):
            ax.add_patch(Circle((xx-.01,.072),.0049,fc=CAT[cat],ec='none'))
            ax.text(xx,.072,lab,va='center',fontsize=12,color=BLACK)
    else:
        ax.add_patch(Circle((.425,.072),.0049,fc=CAT['Cancer'],ec='none'))
        ax.text(.438,.072,'Cancer-associated phenotypes',va='center',fontsize=12,color=BLACK)
    ax.text(.5,.040,'Counts are distinct mature-sequence entities per phenotype, not independent cohorts or causal relationships.',ha='center',va='center',fontsize=11,color='#4A5962')
    ax.text(.5,.019,'Anatomical leaders indicate broad clinical groupings, not sampling sites or molecular localization.',ha='center',va='center',fontsize=10.5,color='#4A5962')
    stem=BASE/f'Figure_{number}_anatomical_v54'
    fig.savefig(stem.with_suffix('.png'),dpi=300,facecolor='white')
    fig.savefig(stem.with_suffix('.svg'),facecolor='white')
    plt.close(fig)
    return allrows

rows=make(2,f2_left,f2_right)+make(3,f3_left,f3_right)
output=pd.DataFrame(rows,columns=['Figure','Anatomical grouping','Disease category','Clinical phenotype','Qualified','Additional conditional-only','Expanded total'])
assert len(output)==36 and output['Clinical phenotype'].is_unique
assert set(output['Clinical phenotype'])==set(COUNTS.index)
assert output['Qualified'].sum()==27 and output['Expanded total'].sum()==56
assert output.groupby('Figure').size().to_dict()=={2:13,3:23}
for _,r in output.iterrows(): assert (r.Qualified,r['Additional conditional-only'])==counts(r['Clinical phenotype'])
output.to_csv(BASE/'figure_counts_verified.csv',index=False)
print(output.groupby('Figure')[['Qualified','Additional conditional-only','Expanded total']].sum())
print(output.groupby('Figure').size())
