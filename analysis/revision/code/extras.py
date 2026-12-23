from base2 import *
import importlib.metadata as md
from zipfile import ZipFile
import hashlib
# Reuse the audited fixed-model estimators, evaluating TCGA as an apparent sample only.
s=(D/'code/locked.py').read_text(encoding='utf-8-sig')
s=s[s.index('spec=dict'):s.index("vf=dump(")]
s=s[:s.index(';s4=')]+'\nfits={};out=[];cal=[];diff=[];rng=np.random.default_rng(4726903);b=2000\nfor model,cols in spec.items():\n x=src[C+cols+["OS_time","OS"]];fits[model]=CoxPHFitter().fit(x,"OS_time","OS")\n'+s[s.index('def ratio'):]
s=s.replace("allc[1:]","['TCGA']").replace("assert np.allclose([auc[0],bs[0]],time_metrics(t0,e,lp,probs,h))","assert 0<=bs[0]<=1 and 0<=auc[0]<=1")
from lifelines import KaplanMeierFitter
from sksurv.metrics import concordance_index_censored
loc=globals().copy()
exec(s,loc)
for key,nm,orig in [('out','Performance','locked_external'),('cal','Slope','locked_slopes'),('diff','Contrast','locked_contrasts')]:
 df=pd.concat([pd.DataFrame(loc[key]),get(orig)],ignore_index=True)
 df=df[df.cohort.isin(F)];df['assessment']=np.where(df.cohort.eq('TCGA'),'apparent','external')
 write2(df,nm)
a=get('stage_sensitivity').query('cohort in @F and scenario in ["complete","imputed"]')
keys=['cohort','endpoint','model','term']
write2(a.query('scenario=="complete"').merge(a.query('scenario=="imputed"'),on=keys,suffixes=('_complete','_MI')),'Stage comparison')
new=rd('MLI SD')
write2([dict(score='MLI per SD',**pool(new))],'SD pooled')
raw=P/'01_raw_data'
arc=P/'release/jtm_handover_20261028/Data_and_code/Additional_file_11_Analysis_code.zip'
assert hashlib.md5(arc.read_bytes()).hexdigest()=='2fb7610406cdc8ad7b0edc2e53717dea'
print('archive', [k for k in ZipFile(arc).namelist() if any(t in k.lower() for t in ('requirements','readme','environment','lock','run_all'))][:10])
write2([dict(file=p.name,sha256=audit_file(p)) for p in [arc,raw/'TCGA-LIHC.star_fpkm.tsv.gz',raw/'gencode.v36.annotation.gtf.gene.probemap']+list((R/'inputs').glob('*.parquet'))+[R/'inputs'/(c+'_analysis.csv') for c in F]+[w/n for n in ['base2.py','stability.py','validate.py','context.py','plots.py','extras.py']]],'Files')
vers=[dict(package=x,version=md.version(x)) for x in ['numpy','pandas','scipy','lifelines','matplotlib','numba','scikit-survival','pyarrow','scikit-learn','pillow','llvmlite']]
write2([dict(package='Python',version=sys.version.split()[0])]+vers,'Environment')
print('versions',vers[:4])
print(rd('Contrast').query('comparison=="L_M minus MLI" and metric=="C"').round(4).to_string(index=False))

