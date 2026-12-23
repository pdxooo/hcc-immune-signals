"""Paired repeated-CV bootstrap comparisons. Run after prepare_inputs and verify_engine."""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import argparse,json,time,warnings
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy.stats import chi2
from scipy.stats import false_discovery_control
from cox_engine import fit_cox,concordance_counts,fit,cindex

OUT=Path(__file__).resolve().parents[1]
COHORTS=['TCGA','GSE14520','GSE76427','CHCC-HBV','LIRI-JP']
CLIN=['stage_II','stage_III_IV','age_10y','female']
BCLC=['BCLC_B','BCLC_C','age_10y','female']
def specs(d,mode):
 if mode=='core':return [('clinical',CLIN,{'base':[],'M':['M'],'Classes':['Immune-high','Lymphoid-dominant','Myeloid-dominant'],'L':['L'],'MLI':['MLI'],'L_M':['L','M']})]
 if mode=='bclc':return [('BCLC',BCLC,{'base':[],'L':['L'],'MLI':['MLI'],'L_M':['L','M']})] if 'BCLC_B' in d else []
 return [(b,CLIN+[b],{'base':[],'L':['L'],'MLI':['MLI']}) for b in ['CYT2_proxy','GEP18_proxy','Inflamed20_proxy'] if b in d]

def cv_run(xs,t,e,folds,counts):
 out=np.zeros(len(xs));failed=0
 for fold in folds:
  num=np.zeros(len(xs));den=np.zeros(len(xs))
  for k in range(5):
   train=counts*(fold!=k);test=counts*(fold==k)
   for j,x in enumerate(xs):
    if np.dot(train,e)<2 or test.sum()<2:failed+=1;continue
    b,center,status=fit_cox(x,t,e,train)
    if status!=0:failed+=1;continue
    a,z=concordance_counts(t,e,x@b,test);num[j]+=a;den[j]+=z
  out+=np.divide(num,den,out=np.full(len(xs),np.nan),where=den>0)
 return out/len(folds),failed

def main(mode,B):
 dest=OUT/'results'/mode;dest.mkdir(parents=True,exist_ok=True)
 summaries=[];diffs=[];associations=[];lrs=[];phs=[];fails=[];flows=[]
 for ci,cohort in enumerate(COHORTS):
  inp=pd.read_csv(OUT/'inputs'/f'{cohort}_analysis.csv',index_col=0)
  assert inp.immune_class.notna().all() and inp.immune_class.nunique()==4
  inp=inp.join(pd.get_dummies(inp.immune_class,dtype=float))
  for ep in ['OS','PFI','REC','RFS']:
   if ep not in inp:continue
   for fi,(family,base,models) in enumerate(specs(inp,mode)):
    cols=list(dict.fromkeys(base+['L','M','MLI']+['Immune-high','Lymphoid-dominant','Myeloid-dominant']))
    valid=inp[ep+'_time'].gt(0)&inp[ep].isin([0,1])
    d=inp.loc[valid,cols+[ep+'_time',ep]].dropna().sort_values(ep+'_time',ascending=False,kind='stable')
    n=len(d);e=d[ep].to_numpy(float);t=d[ep+'_time'].to_numpy(float)
    meta={'cohort':cohort,'endpoint':ep,'family':family,'n':n,'events':int(e.sum())}
    flows.append({**meta,'input_n':len(inp),'valid_endpoint_n':int(valid.sum()),'excluded_for_missing':int(valid.sum())-n})
    names=list(models);features=[base+models[m] for m in names];xs=[np.ascontiguousarray(d[c].to_numpy(float)) for c in features]
    seed=20261028+ci*1000+['OS','PFI','REC','RFS'].index(ep)*100+fi
    folds=[]
    for rep in range(5):
     f=np.zeros(n,dtype=np.int64)
     for k,(_,test) in enumerate(StratifiedKFold(5,shuffle=True,random_state=seed+rep).split(np.zeros(n),e)):f[test]=k
     folds.append(f)
    pd.DataFrame({'patient_id':d.index,**{f'fold_repeat_{i+1}':f for i,f in enumerate(folds)}}).to_csv(dest/f'{cohort}_{ep}_{family}_folds.csv',index=False)
    point,nfail=cv_run(xs,t,e,folds,np.ones(n))
    if nfail:raise RuntimeError((meta,'point CV fits failed',nfail))
    rng=np.random.default_rng(seed+50000);boots=np.full((B,len(xs)),np.nan);start=time.time()
    for b in range(B):
     w=np.bincount(rng.integers(n,size=n),minlength=n).astype(float)
     v,nfail=cv_run(xs,t,e,folds,w)
     if nfail:fails.append({**meta,'replicate':b,'failed_fits':nfail})
     else:boots[b]=v
     if (b+1)%100==0:print(cohort,ep,family,b+1,'/',B,'elapsed',round(time.time()-start,1),flush=True)
    np.savez_compressed(dest/f'{cohort}_{ep}_{family}_bootstrap.npz',scores=boots,models=np.array(names),point=point)
    fits={}
    for j,(name,c,x) in enumerate(zip(names,features,xs)):
     beta,center,status=fit(x,t,e)
     lo,hi=np.nanquantile(boots[:,j],[.025,.975])
     summaries.append({**meta,'model':name,'apparent_C_ridge':cindex(t,e,x@beta),'repeated_CV_C':point[j],'CV_boot_low':lo,'CV_boot_high':hi,'bootstrap_valid':int(np.isfinite(boots[:,j]).sum()),'ridge_alpha':1.,'seed':seed})
     q=d[c+[ep+'_time',ep]]
     with warnings.catch_warnings(record=True) as ww:
      warnings.simplefilter('always')
      try:
       cph=CoxPHFitter().fit(q,ep+'_time',ep);fits[name]=cph
       for term,row in cph.summary.iterrows():
        associations.append({**meta,'model':name,'term':term,'coef':row['coef'],'HR':row['exp(coef)'],'CI_low':row['exp(coef) lower 95%'],'CI_high':row['exp(coef) upper 95%'],'p':row['p'],'log_likelihood':cph.log_likelihood_})
       pht=proportional_hazard_test(cph,q,time_transform='rank').summary
       for term,row in pht.iterrows():phs.append({**meta,'model':name,'term':term,'rank_PH_p':row.p})
      except Exception as ex:fails.append({**meta,'model':name,'stage':'unpenalized_association','exception':str(ex)})
      for warn in ww:fails.append({**meta,'model':name,'stage':'unpenalized_association_warning','exception':str(warn.message)})
    pairs=[('L','base'),('MLI','base'),('MLI','L')]
    if 'L_M' in names:pairs+=[('L_M','base'),('L_M','L'),('L_M','MLI')]
    if mode=='core':pairs += [('M','base'),('Classes','base'),('Classes','L'),('Classes','L_M'),('Classes','MLI'),('M','L'),('L_M','M')]
    for a,b in pairs:
     ia,ib=names.index(a),names.index(b);dist=boots[:,ia]-boots[:,ib];lo,hi=np.nanquantile(dist,[.025,.975])
     diffs.append({**meta,'comparison':a+' minus '+b,'delta_CV_C':point[ia]-point[ib],'CI_low':lo,'CI_high':hi,'bootstrap_valid':int(np.isfinite(dist).sum()),'CI_scope':'patient bootstrap of refitted CV; fixed folds and cohort score reference'})
     if not set(features[ib])<set(features[ia]):continue
     if a in fits and b in fits:
      df=len(features[ia])-len(features[ib]);lr=2*(fits[a].log_likelihood_-fits[b].log_likelihood_)
      lrs.append({**meta,'comparison':a+' minus '+b,'LR':lr,'df':df,'p':chi2.sf(max(lr,0),df)})
    for fname,rows in [('performance',summaries),('comparisons',diffs),('associations',associations),('likelihood_ratios',lrs),('PH_diagnostics',phs),('failures',fails),('sample_flow',flows)]:pd.DataFrame(rows).to_csv(dest/(fname+'.csv'),index=False)
    print('DONE',meta,dict(zip(names,np.round(point,4))),flush=True)
 if lrs:
  q=pd.DataFrame(lrs);q['BH_q']=np.nan
  for _,ids in q.groupby(['family','comparison']).groups.items():q.loc[ids,'BH_q']=false_discovery_control(q.loc[ids,'p'].to_numpy(),method='bh')
  q.to_csv(dest/'likelihood_ratios.csv',index=False)
 (dest/'complete.json').write_text(json.dumps({'bootstrap':B,'repeats':5,'folds':5,'groups':len(flows),'n_comparisons':len(diffs),'failure_records':len(fails)},indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--mode',choices=['core','bclc','immune'],required=True);p.add_argument('--bootstrap',type=int,default=500);a=p.parse_args();main(a.mode,a.bootstrap)
