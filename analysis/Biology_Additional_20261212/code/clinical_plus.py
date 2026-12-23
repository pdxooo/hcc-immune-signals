from base import *
import warnings
rows=[];counts=[];valid=[];errors=[];strat=[]
th=pd.read_csv(D/'inputs/Thorsson_LIHC.csv').set_index('TCGA Participant Barcode')
cdr=pd.read_excel(D/'inputs/TCGA_CDR.xlsx',sheet_name='TCGA-CDR').query("type=='LIHC'").set_index('bcr_patient_barcode')
j=json.loads((P/'01_raw_data/clinical.project-tcga-lihc.2026-06-16.json').read_text())
reg={}
for case in j:
 dx=[d for d in case.get('diagnoses',[]) if d.get('diagnosis_is_primary_disease')=='true']
 if not dx:continue
 risk={v for f in case.get('follow_ups',[]) for attr in f.get('other_clinical_attributes',[]) if attr.get('timepoint_category')=='Prior to Diagnosis' for v in attr.get('risk_factors',[])}-{'Unknown'}
 g=dx[0];rs=g.get('residual_disease')
 reg[case['submitter_id']]=dict(hbv=int('Hepatitis B Infection' in risk) if risk else np.nan,hcv=int('Hepatitis C Infection' in risk) if risk else np.nan,alcohol=int('Alcohol Consumption' in risk) if risk else np.nan,residual={'R0':0.,'R1':1.,'R2':1.}.get(rs,np.nan),vascular={'Yes':1,'No':0}.get(g.get('pathology_details',[{}])[0].get('vascular_invasion_present'),np.nan))
d=inp('TCGA');d.index=d.index.str[:12];d=d.join(pd.DataFrame(reg).T,validate='one_to_one')
d['LF_z']=z(th['Leukocyte Fraction'].reindex(d.index))
d['viral_any']=((d.hbv==1)|(d.hcv==1)).astype(float).where(d.hbv.notna())
d['grade_hi']=d.grade.isin(['G3','G4']).astype(float).where(d.grade.notna())
for ep in ['OS','PFI','DFI','DSS']:
 for old,new in [(ep,ep),(ep+'.time',ep+'_time')]:
  q=pd.to_numeric(cdr[old],errors='coerce').reindex(d.index)
  if new in d:assert np.allclose(q,d[new],equal_nan=True)
  else:d[new]=q
def run(g,c,ep,scenario,cov):
 sel=g.dropna(subset=C+cov+['L','M','MLI'])
 for label,extra in [('matched',[]),('adjusted',cov)] if cov else [('matched',[])]:
  for markers in [['L'],['M'],['MLI'],['L','M']]:
   tp=ep+'_time';dat=sel[C+extra+markers+[ep,tp]]
   meta=dict(cohort=c,endpoint=ep,scenario=scenario,analysis=label,additional=' '.join(extra),model='_'.join(markers),n=len(dat),events=int(dat[ep].sum()))
   with warnings.catch_warnings(record=True) as ww:
    warnings.simplefilter('always')
    fit=CoxPHFitter().fit(dat,tp,ep)
   for w in ww:errors.append(dict(**meta,message=str(w.message)))
   for v in markers:
    q=fit.summary.loc[v];rows.append(dict(**meta,term=v,HR=q['exp(coef)'],lo=q['exp(coef) lower 95%'],hi=q['exp(coef) upper 95%'],p=q.p))
s=sheet(4,1).query('model=="multivariable_stage_age_sex" & main_variable==term')
for ep in ['OS','PFI','DSS','DFI']:
 q=d[d[ep].isin([0,1])&d[ep+'_time'].gt(0)].dropna(subset=C)
 print(ep,len(q),int(q[ep].sum()),flush=True);run(q,'TCGA',ep,'full',[])
 if ep=='DSS':
  assert (q.OS>=q.DSS).all() and np.allclose(q.OS_time,q.DSS_time)
  for v in ['L','MLI']:
   for hi in [False,True]:
    sub=q[(q[v]>=d[v].median())==hi];surv=1.;dc=0.;od=0.;risk=len(sub)
    for t0,u in sub.groupby('DSS_time'):
     if t0>3*365.25:break
     dc+=surv*u.DSS.sum()/risk;od+=surv*(u.OS.sum()-u.DSS.sum())/risk;surv*=1-u.OS.sum()/risk;risk-=len(u)
    strat.append(dict(score=v,half='high' if hi else 'low',n=len(sub),dss_events_all=int(sub.DSS.sum()),other_death_all=int(sub.OS.sum()-sub.DSS.sum()),AJ_disease_death_3y=dc,AJ_other_death_3y=od,AJ_all_death_3y=dc+od,at_risk_after3=risk))
 if ep not in ['OS','PFI']:continue
 for code,cols in [('HBV_HCV',['hbv','hcv']),('HBV_HCV_alcohol',['hbv','hcv','alcohol']),('residual',['residual']),('LF',['LF_z']),('resection_pathology',['residual','vascular','grade_hi']),('virus_pathology',['hbv','hcv','residual','vascular'])]:
  run(q,'TCGA',ep,code,cols)
 run(q[q.residual.eq(0)],'TCGA',ep,'R0_only',[])
 for group,sub in [('viral_reported',q[q.viral_any.eq(1)]),('other_history',q[q.viral_any.eq(0)]),('unrecorded',q[q.viral_any.isna()])]:
  counts.append(dict(endpoint=ep,group=group,n=len(sub),events=int(sub[ep].sum()),hbv=int(sub.hbv.sum()) if group!='unrecorded' else None,hcv=int(sub.hcv.sum()) if group!='unrecorded' else None))
  run(sub,'TCGA',ep,group,[])
 for v in ['L','M','MLI']:
  x=q.dropna(subset=['viral_any']).copy();x['product']=x.viral_any*x[v]
  rr=CoxPHFitter().fit(x[C+[v,'viral_any','product',ep,ep+'_time']],ep+'_time',ep).summary.loc['product']
  valid.append(dict(endpoint=ep,marker=v,n=len(x),events=int(x[ep].sum()),interaction_HR=rr['exp(coef)'],lo=rr['exp(coef) lower 95%'],hi=rr['exp(coef) upper 95%'],p=rr.p))
for ep in ['OS','REC']:
 q=data('CHCC-HBV',ep).join(pd.read_csv(O/'data/processed/chcc_hbv_clinical.csv',index_col=0)[['purity_HE','death_without_recurrence']])
 q['purity_per10']=q.purity_HE*10;run(q,'CHCC-HBV',ep,'HE_purity',['purity_per10'])
 if ep=='REC':
  print('CHCC competing',q.death_without_recurrence.value_counts().to_dict(),int(sum((q.OS==1)&(q.REC==0))),flush=True)
  dump(q.groupby(['OS','REC','death_without_recurrence'],dropna=False).size().rename('n').reset_index(),'CHCC_event_check')
t=dump(adj(pd.DataFrame(rows),by=['scenario','analysis','cohort']),'clinical_plus')
dump(counts,'viral_group_n');dump(adj(pd.DataFrame(valid)),'viral_interaction');dump(strat,'TCGA_DSS_competing')
fs=t.query('cohort=="TCGA" and scenario=="full" and model==term').merge(s,on=['endpoint','term'],suffixes=('','_orig'));assert len(fs)==12
assert np.max(np.abs(fs.HR-fs.HR_orig))<1e-6
dump(fs[['endpoint','term','n','events','HR','HR_orig']],'CDR_reproduction')
print(t.query('endpoint=="OS" and term=="L" and (analysis=="adjusted" or scenario=="R0_only")')[['scenario','model','n','events','HR','lo','hi']].round(3).to_string(index=False));print('warnings',len(errors))
if errors:dump(errors,'clinical_warnings')
