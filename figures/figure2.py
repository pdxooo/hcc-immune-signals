from pathlib import Path
import json, numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test,logrank_test
from PIL import Image
W=Path(__file__).resolve().parents[1]; output=W/'output'; output.mkdir(exist_ok=True)
data=json.loads((W/'sources/figure2.json').read_text(encoding='utf8'))
inp=W/'original/results/external_validation'
D='TCGA GSE14520 GSE76427 CHCC-HBV'.split()
labs=['TCGA','GSE14520','GSE76427','CHCC-HBV']
cs=['Immune-low','Lymphoid-dominant','Myeloid-dominant','Immune-high']
grey,blue,orange,green,pink='#686F75','#126CA8','#C85912','#008265','#A4457B'
ink='#152B3D'
mpl.rcParams.update({'font.family':'Arial','font.size':8.1,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#81909c','axes.linewidth':.65,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.2,'ytick.major.size':2.2,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(8.55,11.05))
def title(x,y,lab,txt):
 fig.text(x,y,lab,fontsize=12,weight='bold',va='center');fig.text(x+.030,y,txt,fontsize=9.6,weight='bold',va='center')
def div(y):
 fig.add_artist(Line2D([.017,.987],[y,y],color='#b8c9d3',lw=.75,transform=fig.transFigure))
for i,c in enumerate(D[1:]):
 x=.016+i*.241
 title(x,.981,'ABC'[i],c)
 ax=fig.add_axes((x+.047,.845,.178,.112))
 d=pd.read_csv(inp/(c.lower().replace('-','_')+'_survival_input.csv')).dropna(subset=['OS','OS_time']); d=d[d.OS_time>0]
 assert len(d)==[221,115,159][i]
 d['yr']=d.OS_time/365.25
 ticks=[0,2,4,6] if i<2 else [0,2,4]; cap=ticks[-1]
 for k,(s,color) in enumerate(zip(cs,[grey,blue,orange,green])):
  a=d[d.immune_class==s];assert len(a)
  km=KaplanMeierFitter().fit(a.yr,a.OS)
  curve=km.survival_function_
  ax.step(curve.index,curve.iloc[:,0],where='post',lw=1.05,color=color)
  pts=a.loc[a.OS.eq(0),'yr'];ax.plot(pts,km.predict(pts),linestyle='None',marker='|',ms=2.65,mew=.6,color=color)
  for tick in ticks:ax.text(tick,-.404-.085*k,str(sum(a.yr>=tick)),c=color,fontsize=7.35,ha='center',va='center',clip_on=False)
 ax.set_xticks(ticks);ax.set_xlim(0,cap);ax.set_ylim(0,1.018);ax.set_yticks([0,.25,.5,.75,1])
 ax.tick_params(labelsize=7.4,pad=1.5);ax.spines[['top','right']].set_visible(False)
 if i==0:ax.set_ylabel('Overall survival',fontsize=8,labelpad=2)
 ax.text(.5,-.244,'Years',transform=ax.transAxes,ha='center')
 ax.text(0,-.34,'At risk',fontsize=7.1,ha='left',transform=ax.transAxes)
 p=multivariate_logrank_test(d.yr,d.immune_class,d.OS).p_value
 aa,bb=[d[d.immune_class==g] for g in cs[1:3]]
 p2=logrank_test(aa.yr,bb.yr,aa.OS,bb.OS).p_value
 ax.text(.035,.052,f'Log-rank P = {p:.2g}\nDominant classes P = {p2:.2g}\nn = {len(d)}, deaths = {int(d.OS.sum())}',fontsize=7.25,transform=ax.transAxes,va='bottom')
 print(c,len(d),p,p2)
fig.legend([Line2D([0],[0],color=z,lw=2) for z in [grey,blue,orange,green]],cs,ncol=4,loc='center',bbox_to_anchor=(.378,.741),fontsize=7.8,frameon=False,handlelength=1.5,columnspacing=1.2,handletextpad=.45)
def forest(x,y,w,h,n,lim,ticks,zero=1):
 ax=fig.add_axes((x,y,w,h))
 if zero:ax.set_xscale('log')
 ax.set_xlim(*lim);ax.set_ylim(-.6,n-.35);ax.set_xticks(ticks,labels=['%g'%v for v in ticks]);ax.set_yticks([]);ax.tick_params(which='minor',length=0,labelbottom=False);ax.tick_params(labelsize=7.7,pad=2)
 ax.spines[['left','top','right']].set_visible(False);ax.axvline(zero,lw=.7,ls='--',color='#718693');return ax
def pt(ax,i,vals,color,sy='o',off=0):
 y=ax.get_ylim()[1]+.35-1-i+off
 if not vals or vals[0] in ('',None):ax.text(.24,y,'NE',ha='center',va='center',transform=ax.get_yaxis_transform(),fontsize=7.4);return y
 v,l,h=map(float,vals);a,b=ax.get_xlim()
 assert a<=l<=v<=h<=b,(a,l,v,h,b)
 ax.plot([l,h],[y,y],lw=1,color=color,solid_capstyle='round')
 ax.plot(v,y,marker=sy,ms=3.4,lw=0,c=color);return y
def at(ax,x,y,s,col=ink,hal='right',bold=False,size=7.85):
 ax.text(x,y,s,transform=ax.get_yaxis_transform(),ha=hal,va='center',fontsize=size,color=col,weight='bold' if bold else 'normal',clip_on=False)
def ci(m,cols='HR lo hi'):return [m[c] for c in cols.split()]
def textval(v):return '%.2f (%.2f–%.2f)'%tuple(map(float,v))
title(.739,.981,'D','3-year OS: ΔRMST')
ax=forest(.855,.797,.121,.157,4,(-16,17),[-10,0,10],0)
items=[r for r in data['rmst'] if r['cohort'] in D and r['contrast']=='classes' and float(r['horizon_years'])==3 and r["endpoint"]=="OS"];assert len(items)==4
for i,r in enumerate(items):
 v=ci(r,'difference_months lo hi');y=pt(ax,i,v,orange if v[0] and float(v[0])<0 else blue);at(ax,-.06,y,r['cohort']+' '+r['endpoint'],size=7.5)
fig.text(.865,.758,'Myeloid − lymphoid (months)',fontsize=7.7,ha='center')
div(.722)
for i,(la,col,tt) in enumerate([('E','OS','Overall survival'),('F','REC','GSE14520: recurrence and event timing')]):
 x=.019+i*.501;title(x,.704,la,tt)
 if i:
  rr=pd.read_csv(W/'sources/endpoint_models.csv')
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
 ax=forest(x+.215,.431,.122,.257,24,(.235,3.05),[.25,.5,1,2])
 for j,(term,lab,color) in enumerate(zip(['L','M','MLI','LYM_module_z'],['Lymphoid score','Myeloid score','MLI','Lymphoid module'],[blue,orange,pink,blue])):
  k=j*6
  at(ax,-1.72,23-k,lab,color,'left',True,8.4)
  if not j:at(ax,1.09,23-k,'HR (95% CI)',ink,'left',True,8.2)
  for z,c in enumerate(D):
   u=next(x for x in data['cohort'] if x['term']==term and x['cohort']==c and ((x['endpoint']=='OS')==(i==0)))
   val=ci(u);y=pt(ax,k+1+z,val,color); at(ax,-.065,y,f"{c} {u['endpoint']} ({u['n']}, {u['events']})",size=7.65)
   at(ax,1.09,y,textval(val),ink,'left',size=7.85)
  if i==0:
   r=next(x for x in data['meta'] if x['term']==term and x['outcome']==col and x['population']=='four')
   val=ci(r,'DL_HR DL_lo DL_hi');y=pt(ax,k+5,val,ink,'D');at(ax,-.065,y,f"Pooled (I² = {float(r['I2']):.0f}%)",bold=True);at(ax,1.09,y,textval(val),ink,'left',True)
  elif j==3:at(ax,-1.72,0,'Endpoint-specific estimates shown separately',grey,'left',False,7.8)
 ax.set_xlabel('Adjusted hazard ratio',fontsize=8,labelpad=2)
div(.390)
title(.019,.372,'G','Overall survival before and after year 3')
title(.659,.372,'','MLI and overall survival')
for j,term in enumerate(['L','MLI']):
 x=.17+j*.239
 ax=forest(x,.172,.204,.162,4,(.27,2.64),[.3,.5,1,2])
 ax.set_title('Lymphoid score' if j==0 else term,fontsize=8.4,fontweight='bold',pad=4)
 for i,r in enumerate([r for r in data['flow'][:8] if r['endpoint']=='OS']):
  for z,ww in enumerate(['0-3y_restricted','landmark_>3y']):
   g=next((t for t in data['window'] if t['cohort']==r['cohort'] and t['endpoint']==r['endpoint'] and t['term']==term and t['window']==ww),None)
   v=ci(g,'HR CI_lower CI_upper') if g else None
   if not v or not v[0]:assert int(r['late'])<10
   y=pt(ax,i,v,[blue,orange][z],['o','s'][z],[.194,-.194][z])
  if not j:at(ax,-.037,y+.194,r['cohort']+' '+r['endpoint'],size=8)
 ax.set_xlabel('Adjusted hazard ratio',fontsize=8,labelpad=2)
fig.legend([Line2D([0],[0],lw=1,marker=sy,color=color,ms=3.7) for color,sy in zip([blue,orange],['o','s'])],['Through year 3','After year 3'],loc='center',bbox_to_anchor=(.39,.124),frameon=False,ncol=2,fontsize=8)
ax=forest(.78,.211,.092,.116,5,(.53,2.05),[.6,1,2])
for i,m in enumerate(['original']+['without_'+c for c in D]):
 val=ci(next(z for z in data['leave'] if z['set']==m),'DL_HR DL_lo DL_hi');y=pt(ax,i,val,ink if not i else pink,'D' if not i else 'o')
 at(ax,-.04,y,'All four' if not i else 'Omit '+m[8:],size=7.55);at(ax,1.05,y,textval(val),ink,'left',size=7.05)
ax.set_xlabel('Pooled HR',labelpad=2)
fig.text(.796,.145,'NE = fewer than 10 deaths.',fontsize=7.65,ha='center')
div(.107)
title(.019,.095,'H','External survival discrimination relative to the clinical model with L')
for j in range(2):
 x=.158+.485*j
 ax=forest(x,.028,.176,.046,3,(-.255,.11),[-.2,-.1,0,.1],0)
 for i,c in enumerate(D[1:]):
  r=next(z for z in data['cc'] if z['design'].startswith('fixed') and z['endpoint']=='OS' and z['cohort']==c and z['comparison']==['MLI minus L','L_M minus L'][j])
  val=ci(r,'estimate lo hi');y=pt(ax,i,val,[pink,green][j])
  at(ax,-.04,y,c);at(ax,1.04,y,'%+.3f (%.3f, %.3f)'%tuple(map(float,val)),ink,'left',size=7.8)
 at(ax,-.075,2.96,['MLI vs L','L + M vs L'][j],bold=True)
 at(ax,1.04,2.96,'ΔC (95% CI)',ink,'left',True,7.85)
fig.savefig(output/'Figure 2.png',dpi=440,facecolor='white')
fig.savefig(output/'Figure_2.pdf');fig.savefig(output/'new2.png',dpi=115)


