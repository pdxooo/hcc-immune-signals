from pathlib import Path
import hashlib,json,zipfile,io,gzip,ast
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
OLD=ROOT/'original'
INP=OUT/'inputs';INP.mkdir(exist_ok=True)
FILES={'TCGA':'tcga_survival/tcga_survival_input.csv',
 'GSE14520':'external_validation/gse14520_survival_input.csv',
 'GSE76427':'external_validation/gse76427_survival_input.csv',
 'CHCC-HBV':'external_validation/chcc_hbv_survival_input.csv',
 'LIRI-JP':'external_validation/liri_jp_survival_input.csv'}
GENES={'CYT2_proxy':['GZMA','PRF1'],
 'Inflamed20_proxy':['CCL5','CD2','CD3D','CD48','CD52','CD53','CXCL9','CXCR4','FYB','GZMA','GZMB','GZMK','IGHG1','IGHG3','LAPTM5','LCP2','PTPRC','SLA','TRAC','TRBC2']}
GEP=['CCL5','CD27','CD274','CD276','CD8A','CMKLR1','CXCL9','CXCR6','HLA-DQA1','HLA-DRB1','HLA-E','IDO1','LAG3','NKG7','PDCD1LG2','PSMB10','STAT1','TIGIT']
manifest=[];audit=[];coverage=[]
def hashfile(p):
 return hashlib.sha256(p.read_bytes()).hexdigest()
def track(p,role):manifest.append({'path':str(p),'sha256':hashfile(p),'role':role})
def read_series(p):
 with gzip.open(p,'rt',encoding='utf8') as f:
  lines=[];on=False
  for l in f:
   if l.startswith('!series_matrix_table_end'):break
   if on:lines.append(l)
   if l.startswith('!series_matrix_table_begin'):on=True
 return pd.read_csv(io.StringIO(''.join(lines)),sep='\t',index_col=0)
def annotation(p):
 with gzip.open(p,'rt',encoding='utf8') as f:
  lines=[];on=False
  for l in f:
   if l.startswith('!platform_table_end'):break
   if on:lines.append(l)
   if l.startswith('!platform_table_begin'):on=True
 a=pd.read_csv(io.StringIO(''.join(lines)),sep='\t',dtype=str)
 a=a[a['Gene symbol'].notna() & ~a['Gene symbol'].str.contains('///',na=False)]
 return a.set_index('ID')['Gene symbol']
def geo_expr(cohort,ids):
 if cohort=='GSE14520':p=ROOT/'01_raw_data/GSE14520-GPL3921_series_matrix.txt.gz';plat='GPL3921'
 else:p=INP/'GSE76427_series_matrix.txt.gz';plat='GPL10558'
 ap=INP/(plat+'.annot.gz');track(p,'GEO expression');track(ap,'GEO annotation')
 v=read_series(p);a=annotation(ap)
 if cohort=='GSE76427' and np.nanmax(v.values)>100:v=np.log2(v.clip(lower=1))
 ix=v.index.intersection(a.index);v=v.loc[ix];v['symbol']=a.loc[ix]
 return v.groupby('symbol').mean().T.loc[ids]

def main():
 archive=ROOT/'downloads/Additional_file_12_Data_S1_S2.zip'
 track(archive,'final submission numerical archive')
 sets=pd.read_csv(OLD/'data/genesets/genes.txt',sep='\t')
 with zipfile.ZipFile(archive) as z:
  for cohort,rel in FILES.items():
   raw=z.read('Data_S2/results/'+rel);src=OLD/'results'/rel
   same=hashlib.sha256(raw).hexdigest()==hashfile(src)
   audit.append({'cohort':cohort,'check':'archive_vs_work_survival','passed':same,'max_abs_error':0 if same else np.nan})
   d=pd.read_csv(io.BytesIO(raw),index_col=0)
   assert d.index.is_unique
   identity_err=float(np.max(np.abs(d.MLI-(d.M-d.L))))
   audit.append({'cohort':cohort,'check':'MLI_equals_M_minus_L','passed':identity_err<2e-6,'max_abs_error':identity_err})
   assert identity_err<2e-6
   manifest.append({'path':str(archive)+'::Data_S2/results/'+rel,'sha256':hashlib.sha256(raw).hexdigest(),'role':'canonical patient input'})
   d['stage_II']=(d.stage_group=='II').astype(float).where(d.stage_group.notna())
   d['stage_III_IV']=(d.stage_group=='III-IV').astype(float).where(d.stage_group.notna())
   assert set(d.stage_group.dropna()).issubset({'I','II','III-IV'})
   d['age_10y']=pd.to_numeric(d.age)/10
   d['female']=d.sex.astype(str).str.upper().str.startswith('F').astype(float).where(d.sex.notna())
   if 'BCLC' in d:
    b=d.BCLC.astype('string').str.upper().str.strip()
    assert set(b.dropna()).issubset({'0','A','B','C'}),set(b.dropna())
    d['BCLC_B']=(b=='B').astype(float).where(b.notna());d['BCLC_C']=(b=='C').astype(float).where(b.notna())
   if cohort!='LIRI-JP':
    sig=pd.read_csv(io.BytesIO(z.read(f'Data_S2/results/translational/{cohort}_signature_scores.csv')),index_col=0)
    d['GEP18_proxy']=sig['GEP_Ayers2017']
    if cohort in ['GSE14520','GSE76427']:e=geo_expr(cohort,d.index)
    elif cohort=='TCGA':
     p=ROOT/'01_raw_data/TCGA.npz';track(p,'cached log2 expression; verified against final scores')
     a=np.load(p,allow_pickle=True);e=pd.DataFrame(a['values'].T,index=a['samples'],columns=a['genes']).loc[d.index]
    else:
     p=OLD/'data/processed/chcc_hbv_expr_tumor.parquet';track(p,'canonical log2 TPM');e=pd.read_parquet(p).loc[d.index]
    scname=cohort.replace('-','_')
    sc=pd.read_csv(io.BytesIO(z.read(f'Data_S2/results/immune_axes/{scname}_immune_scores.csv')),index_col=0)
    for pop,v in [('Cytotoxic lymphocytes','L_raw'),('Monocytic lineage','M_raw')]:
     gs=sets.loc[sets['Cell population']==pop,'HUGO symbols'];q=e[[x for x in gs if x in e]].mean(axis=1)
     err=float(np.max(abs(q-sc.loc[q.index,v])));audit.append({'cohort':cohort,'check':'expression_reproduces_'+v,'passed':err<1e-5,'max_abs_error':err})
     assert err<1e-5,(cohort,v,err)
    gs=[g for g in GEP if g in e];v=e[gs];q=((v-v.mean())/v.std(ddof=0)).mean(axis=1)
    err=float(np.max(abs(q-d.GEP18_proxy)));audit.append({'cohort':cohort,'check':'expression_reproduces_GEP_proxy','passed':err<1e-5,'max_abs_error':err});assert err<1e-5,(cohort,'GEP',err)
    coverage.append({'cohort':cohort,'signature':'GEP18_proxy','present':len(gs),'total':18,'missing':';'.join(g for g in GEP if g not in e),'rule':'canonical supplied mean gene z; NOT weighted clinical GEP'})
    for name,genes in GENES.items():
     mapped={g:(g if g in e else 'FYB1' if g=='FYB' and 'FYB1' in e else None) for g in genes}
     present=[v for v in mapped.values() if v is not None]
     assert len(present)>=.7*len(genes),(cohort,name,present)
     v=e[present]
     # CYT uses mean log expression. Inflamed uses mean gene z and is explicitly a proxy.
     q=v.mean(axis=1) if name=='CYT2_proxy' else ((v-v.mean())/v.std(ddof=0)).mean(axis=1)
     d[name]=(q-q.mean())/q.std(ddof=0)
     coverage.append({'cohort':cohort,'signature':name,'present':len(present),'total':len(genes),'missing':';'.join(g for g,v in mapped.items() if v is None),'rule':'mean log expression then cohort z' if name=='CYT2_proxy' else 'mean gene z then cohort z; NOT original class assignment','mapping':json.dumps(mapped)})
    e[[g for g in set(GEP+sum(GENES.values(),[])+['FYB1']) if g in e]].sort_index(axis=1).to_csv(INP/(cohort+'_benchmark_gene_expression.csv'))
   d.index.name='patient_id';d.to_csv(INP/(cohort+'_analysis.csv'))
   print(cohort,'prepared',d.shape,flush=True)
 pd.DataFrame(audit).to_csv(OUT/'input_checks.csv',index=False)
 pd.DataFrame(coverage).to_csv(OUT/'signature_coverage.csv',index=False)
 (OUT/'input_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
 (OUT/'signature_gene_sets.json').write_text(json.dumps({**GENES,'GEP18_proxy':GEP},indent=2),encoding='utf8')
if __name__=='__main__':main()
