from base2 import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
import shutil
figdir=en/'Figures';figdir.mkdir(exist_ok=True)
for i in [1,3,4,5]:
 shutil.copyfile(rev/f'Biology 4726901 提交前审阅 第二版/英文提交/Figures/Figure {i}.png',figdir/f'Figure {i}.png')
src=rev/'Biology_R1_20261213/work'
z0=(src/'fig2.py').read_text(encoding='utf-8-sig').replace("W=Path(__file__).parent; output=W.parent/'English/Figures'","W=Path(__file__).parent; output=W.parent/'英文修订/Figures'")
shutil.copyfile(src/'figure.json',w/'figure.json')
z0=z0.replace('157,8,(-16','157,4,(-16').replace('];assert len(items)==8',' and r["endpoint"]=="OS"];assert len(items)==4').replace("'3-year RMST difference'","'3-year OS: ΔRMST'")
z0=z0.replace("('F','mixed','PFI, recurrence or RFS by cohort')","('F','REC','GSE14520: recurrence and event timing')")
z0=z0.replace(' ax=forest(x+.215',""" if i:
  rr=pd.read_csv(W.parents[1]/'Biology_Phase1_20261212/results/endpoint_models.csv')
  ax=forest(x+.192,.479,.135,.202,12,(.54,1.8),[.6,.8,1,1.5])
  for j,(term,lab,color) in enumerate(zip(['L','M','MLI'],['Lymphoid score','Myeloid score','MLI'],[blue,orange,pink])):
   at(ax,-1.36,11-j*4,lab,color,'left',True,8.8)
   if not j:at(ax,1.06,11,'HR (95% CI)',ink,'left',True,8.6)
   for kk,(ss,desc) in enumerate([('as_delivered','As recorded (120)'),('death_ties_as_competing','Death first (72)'),('events_strictly_before_OS_time','Earlier only (66)')]):
    v=rr[(rr.cohort=='GSE14520')&(rr.score==term)&(rr.term==term)&(rr.scenario==ss)].iloc[0]
    val=ci(v);y=pt(ax,4*j+1+kk,val,color);at(ax,-.055,y,desc,size=8.2);at(ax,1.06,y,textval(val),ink,'left',size=8.15)
  ax.set_xlabel('Adjusted hazard ratio',fontsize=8,labelpad=2)
  fig.text(.521,.423,'219 patients. Parentheses give recurrence counts.',fontsize=8.3)
  fig.text(.521,.406,'48 recurrences and deaths were recorded in the same month.',fontsize=8.3)
  continue
 ax=forest(x+.215""")
z0=z0.replace('.162,8,(.27','.162,4,(.27').replace("enumerate(data['flow'][:8])","enumerate([r for r in data['flow'][:8] if r['endpoint']=='OS'])").replace("'Associations during and after the first three years'","'Overall survival before and after year 3'").replace("'G only: NE indicates fewer than 10 events.'","'NE = fewer than 10 deaths.'").replace("fig.text(.796,.145","fig.text(.796,.145")
z0=z0.replace("'Figure_2.png'","'Figure 2.png'").replace("dpi=550","dpi=440")
(w/'figure2run.py').write_text(z0,encoding='utf8')
exec(compile(z0,str(w/'figure2run.py'),'exec'),{'__file__':str(w/'figure2run.py')})
mpl.rcParams.update({'font.family':'Arial','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black'})
def saveplot(fig,n):
 fig.savefig(w/f'S{n}.png',dpi=360,facecolor='white');fig.savefig(w/f'S{n}sm.png',dpi=84);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.9));ax.axis('off');a=rd('Followup').query('years==3')
for x,c,r0 in zip([.135,.38,.625,.87],F,a.itertuples()):
 ax.text(x,.963,c,ha='center',va='center',weight='bold',fontsize=12)
 for y,desc in zip([.825,.55,.275,.063],[f'{r0.expression} tumors',f'{r0.OS_usable} with OS',f'{r0.n} complete cases',f'{r0.deaths} deaths']):
  ax.text(x,y,desc,ha='center',va='center',fontsize=10.5,bbox=dict(boxstyle='round,pad=.45',fc='#e7f1f6' if y==.275 else 'white',ec='#496371'))
 for y,loss in zip([.825,.55,.275],[f'{r0.expression-r0.OS_usable} without OS',f'{r0.stage_missing} missing stage','']):
  ax.annotate('',(x,y-(.206 if loss else .151)),(x,y-.053),arrowprops=dict(arrowstyle='-|>',color='#496371'))
  if loss:ax.text(x,y-.13,loss,ha='center',va='center',fontsize=9,bbox=dict(fc='white',ec='none',pad=1))
fig.tight_layout(pad=.3);saveplot(fig,9)
fig,aa=plt.subplots(3,2,figsize=(8.35,9.25),sharex=True)
dc=rd('Benefit')
for i,c in enumerate(F[1:]):
 for j,y in enumerate([1,3]):
  ax=aa[i,j];dd=dc[(dc.cohort==c)&(dc.years==y)]
  for lab,desc,col,sty in [('all','All','#999999','--'),('none','None','k',':'),('base','Clinical','#775496','-.'),('L','Clinical + L','#0072B2','-'),('L_M','Clinical + L + M','#D55E00','--'),('MLI','Clinical + MLI','#007F61',':')]:
   d=dd[dd.model==lab];ax.plot(d.threshold,d.estimate,label=desc,c=col,ls=sty,lw=1.8)
  ax.set(xlim=(.05,.5),ylim=(-.10,dd.estimate.max()+.035))
  ax.set_title(f'{c}   /   Year {y}',weight='bold',fontsize=11,loc='left');ax.grid(axis='y',lw=.3);ax.tick_params(labelsize=9)
  if not j:ax.set_ylabel('Net benefit')
  if i==2:ax.set_xlabel('Mortality threshold')
fig.legend(*aa[0,0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,fontsize=10);fig.tight_layout(rect=(0,0,1,.928),h_pad=1.6);saveplot(fig,10)
fig,aa=plt.subplots(2,3,figsize=(8.45,5.55))
for i,at in enumerate(['GSE149614','GSE151530']):
 f=np.load(rev/f'Biology_MLI_20261212/local/{at}.npz');raw,label=f['a'],f['label']
 pt,pidx=np.unique(f['pt'],return_inverse=True)
 def group(a):return np.bincount(pidx,weights=a)
 r=np.column_stack([group(a) for a in raw.T]);mye=group(label==1)/group(label>0);x=np.log2(1+r[:,:14]*1e6/r[:,14:15]);l=z(x[:,:7].mean(1));m=z(x[:,7:14].mean(1))
 ref=pd.read_csv(rev/'Biology_MLI_20261212/results/single_cell.csv').query('atlas==@at and scenario=="all" and reference=="myeloid_among_annotated_immune"').iloc[0]
 for j,(v,lab,key0) in enumerate([(-l,'−L','negL'),(m,'M','M'),(m-l,'MLI','MLI')]):
  ax=aa[i,j];rho=stats.spearmanr(v,mye).statistic;assert abs(rho-ref[key0])<1e-7
  ax.scatter(v,mye,c=['#0072B2','#B94D0A'][i],s=32,edgecolors='white',lw=.55)
  ax.set_title(f'{at}   n = {len(pt)}',loc='left',fontsize=10.6,weight='bold')
  ax.set_xlabel(f'{lab}     (ρ = {rho:.2f})');ax.set_ylim(-.02,max(mye)*1.13)
  if j==0:ax.set_ylabel('Myeloid fraction')
fig.tight_layout(h_pad=2);saveplot(fig,11)
f,a=plt.subplots(1,2,figsize=(8.4,4.3))
inc=rd('Inclusion');inc=inc[inc.original].sort_values('fraction',ascending=False);a[0].bar(np.arange(1,46),inc.fraction,color=['#D55E00' if v=='C1QA' else '#0072B2' for v in inc.gene]);a[0].set(xlabel='Original genes ordered by frequency',ylabel='Selection frequency',ylim=(0,1.05));a[0].set_title('A    Membership in 1,000 resamples',loc='left',fontsize=11,weight='bold')
cc=rd('Coexpression')
for i,r1 in enumerate(cc.itertuples()):
 a[1].plot([r1.lo,r1.hi],[3-i]*2,c='k');a[1].scatter(r1.rho,3-i,c='#0072B2')
a[1].set(yticks=range(4),yticklabels=F[::-1],xlim=(.3,.8),ylim=(-.55,3.55),xlabel='Median pairwise Spearman ρ');a[1].set_title('B    Fixed module',loc='left',fontsize=11,weight='bold');f.tight_layout(w_pad=1.8);saveplot(f,12)

