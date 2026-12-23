from common import *
from lifelines import CoxPHFitter
import warnings
report=[];timeline=[];models=[];comp=[];issues=[]
def run(d,ep,c,mode,covs,scores=['L','M','MLI','L_M'],out=report):
 t=ep+'_time'
 for s in scores:
  terms=s.split('_');cols=covs+terms;sub=d[cols+[ep,t]].dropna().copy()
  for a in terms:
   info=dict(cohort=c,endpoint=ep,scenario=mode,score=s,term=a,n=len(sub),events=int(sub[ep].sum()),adjust=' '.join(covs))
   try:
    with warnings.catch_warnings(record=True) as w:
     warnings.simplefilter('always')
     r=CoxPHFitter().fit(sub,t,ep).summary.loc[a]
    for q in w:issues.append(dict(**info,note=str(q.message)))
    out.append(dict(**info,HR=r['exp(coef)'],lo=r['exp(coef) lower 95%'],hi=r['exp(coef) upper 95%'],p=r.p))
   except Exception as e:issues.append(dict(**info,note=str(e)))
def aj(g,tm):
 risk=len(g);s=1;rec=other=0
 for t,a in g.groupby('REC_time'):
  if t>tm:break
  rec+=s*sum(a.event==1)/risk;other+=s*sum(a.event==2)/risk
  s*=1-sum(a.event>0)/risk;risk-=len(a)
 return rec,other,risk
for c in F:
 src=inp(c);tags={}
 if c=='TCGA':
  src['grade_hi']=src.grade.isin(['G3','G4']).astype(float).where(src.grade.notna())
  gdc=json.loads((P/'01_raw_data/clinical.project-tcga-lihc.2026-06-16.json').read_text())
  g={case['submitter_id']:d for case in gdc for d in case['diagnoses'] if d.get('diagnosis_is_primary_disease')=='true'}
  sub=[g[i[:12]] for i in src.index]
  src['vascular']=[{'Yes':1,'No':0}.get(x.get('pathology_details',[{}])[0].get('vascular_invasion_present'),np.nan) for x in sub]
  src['child_B']=[{'A':0,'B':1}.get(x.get('child_pugh_classification'),np.nan) for x in sub]
  src['fibrosis6']=[int(x.get('ishak_fibrosis_score','').startswith('6')) if x.get('ishak_fibrosis_score','')[:1].isdigit() else np.nan for x in sub]
  tags={'grade':['grade_hi'],'vascular':['vascular'],'vascular_grade':['vascular','grade_hi'],'ChildPugh':['child_B'],'fibrosis':['fibrosis6']}
 if c in ('GSE14520','CHCC-HBV'):
  src['afp']=src.AFP_high.map({'low':0.,'high':1.});src['cirr']=src.cirrhosis.map({'Y':1.,'N':0.})
  tags={'AFP_cirrhosis':['afp','cirr']}
  if c=='GSE14520':
   ann=pd.read_csv(R/'inputs/GSE14520_Extra_Supplement.txt.gz',sep='\t');ann=ann[ann['Tissue Type']=='Tumor'].set_index('Affy_GSM').loc[src.index]
   for col,target in [('Survival status','OS'),('Recurr status','REC'),('Survival months','OS_time'),('Recurr months','REC_time')]:
    val=pd.to_numeric(ann[col],errors='coerce')*(30.4375 if 'months' in col else 1);assert np.allclose(val,src[target],equal_nan=True)
   src['multi']=ann.Multinodular.map({'Y':1.,'N':0.});src['large']=ann['Main Tumor Size (>/<=5 cm)'].map({'large':1.,'small':0.})
   src['HBVactive']=ann['HBV viral status'].map({'CC':0.,'AVR-CC':1.})
   tags['tumour_features']=['afp','cirr','large','multi'];tags['HBV_subgroups']=['afp','cirr','HBVactive']
  else:
   ann=pd.read_csv(O/'data/processed/chcc_hbv_clinical.csv',index_col=0).loc[src.index]
   src['thrombus']=ann.tumour_thrombus;src['size_cm']=ann.tumour_size_cm;src['multi']=(ann.tumour_number>1).astype(float).where(ann.tumour_number.notna())
   tags['thrombus']=['thrombus'];tags['tumour_features']=['afp','cirr','thrombus','size_cm','multi']
 for ep in ['OS',E[c]]:
  d=src.loc[data(c,ep).index].copy()
  for key,cols in tags.items():
   q=d.dropna(subset=cols);print(c,ep,key,len(q),q[ep].sum(),flush=True)
   if not len(q) or q[cols].nunique().min()<2:continue
   run(q,ep,c,key+'_matched_reference',C)
   run(q,ep,c,key,C+cols)
  if 'BCLC_B' in d:run(d,ep,c,'BCLC_instead_stage',['BCLC_B','BCLC_C','age_10y','female'])
  if c=='GSE76427':run(d,ep,c,'age_sex_only',['age_10y','female'])
  if ep=='OS':continue
  t=ep+'_time'
  for scope,tb in [('available',src[src[t].gt(0)&src[ep].isin([0,1])]),('complete_cases',d)]:
   q=tb.dropna(subset=['OS','OS_time']);diff=(q[t]-q.OS_time).round(5)
   timeline.append(dict(cohort=c,endpoint=ep,scope=scope,total=len(tb),paired=len(q),all_events=int(tb[ep].sum()),event_before_last=int(((diff<0)&q[ep].eq(1)).sum()),event_at_death=int(((diff==0)&q.OS.eq(1)&q[ep].eq(1)).sum()),event_tied_last_alive=int(((diff==0)&q.OS.eq(0)&q[ep].eq(1)).sum()),event_after_last_alive=int(((diff>0)&q.OS.eq(0)&q[ep].eq(1)).sum()),unrecorded_event_at_death=int(((diff==0)&q.OS.eq(1)&q[ep].eq(0)).sum()),event_after_death=int(((diff>0)&q.OS.eq(1)&q[ep].eq(1)).sum())))
  run(d,ep,c,'as_delivered',C,out=models)
  if ep=='REC':
   for test in ['death_ties_as_competing','events_strictly_before_OS_time','recurrence_or_death']:
    q=d.copy();diff=(q[t]-q.OS_time).round(5)
    if test=='death_ties_as_competing':
     q.loc[diff.eq(0)&q.OS.eq(1),ep]=0
    if test=='events_strictly_before_OS_time':
     q.loc[diff.ge(0),ep]=0;q[t]=np.minimum(q[t],q.OS_time)
    if test=='recurrence_or_death':
     q.loc[q.OS.eq(1)&(diff>=0),ep]=1
    run(q,ep,c,test,C,out=models)
    if test=='recurrence_or_death':continue
    q['event']=np.where(q.REC==1,1,np.where(q.OS.eq(1)&np.isclose(q.OS_time,q[t]),2,0))
    for marker in ['L','MLI']:
     for high in [False,True]:
      g=q[(q[marker]>=src[marker].median())==high]
      rec,oth,risk=aj(g,365.25*3)
      comp.append(dict(cohort=c,scenario=test,score=marker,group='high' if high else 'low',n=len(g),rec=sum(g.event==1),competing=sum(g.event==2),at_risk_after3=risk,AJ_rec_3y=rec,AJ_death_first_3y=oth))
save(adj(pd.DataFrame(report),by=['cohort','scenario']),'clinical');save(timeline,'event_audit');save(adj(pd.DataFrame(models),by=['scenario','term']),'endpoint_models');save(comp,'competing_events')
pd.DataFrame(issues).to_csv(R/'checks/clinical_warnings.csv',index=False)
print('warnings',len(issues))

