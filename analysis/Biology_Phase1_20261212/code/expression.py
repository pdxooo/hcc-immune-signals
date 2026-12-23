from common import *
sys.path.append(str(V))
from prepare_inputs import geo_expr
check=[]
for c in F:
 d=inp(c);sc=axes(c).loc[d.index];assert d.index.is_unique and sc.index.is_unique
 if c=='TCGA':
  a=np.load(P/'01_raw_data/TCGA.npz',allow_pickle=True); x=pd.DataFrame(a['values'].T,index=a['samples'],columns=a['genes']).loc[d.index]
 elif c=='CHCC-HBV':x=pd.read_parquet(O/'data/processed/chcc_hbv_expr_tumor.parquet').loc[d.index]
 else:x=geo_expr(c,d.index)
 assert x.columns.is_unique and x.index.equals(d.index)
 markers={}
 for v,gs in [('L',Lset),('M',Mset)]:
  use=sorted(set(x)&gs);q=x[use].astype(float).mean(axis=1);rawerr=(q-sc[v+'_raw']).abs().max();normerr=(z(q)-d[v]).abs().max()
  print(c,len(x),x.shape[1],v,use,rawerr,normerr,flush=True)
  assert max(rawerr,normerr)<1e-4 and np.isfinite(q).all()
  markers[v]=q
  check.append(dict(cohort=c,n=len(d),score=v,available=len(use),missing=','.join(sorted(gs-set(use))),raw_max_error=rawerr,z_max_error=normerr,ssGSEA_rho=stats.spearmanr(d[v],sc[v+'_ss']).statistic))
 L,M=markers['L'],markers['M'];assert (abs(z(M)-z(L)-d.MLI)<1e-4).all()
 classes=np.where(L>=L.median(),np.where(M>=M.median(),'Immune-high','Lymphoid-dominant'),np.where(M>=M.median(),'Myeloid-dominant','Immune-low'))
 print('classification differences',sum(classes!=d.immune_class))
 assert (classes==d.immune_class).all()
 x=x.astype('float64')
 u=sorted(set(tam)&set(x));err=(z(z(x[u]).mean(axis=1))-d.TAM_module_z).abs().max()
 print('tam',len(u),err,flush=True);assert err<1e-4
 check.append(dict(cohort=c,n=len(d),score='TAM',available=len(u),missing=','.join(sorted(set(tam)-set(u))),z_max_error=err))
 if c=='TCGA':
  cor=pd.read_csv(O/'results/myeloid_module/genomewide_rho_with_axes.csv')
  assert len(cor)==10515 and set(cor.gene)<=set(x)
  xx=x[cor.gene].rank(); 
  for v in ['M','L']:
   y=xx.corrwith(d[v].rank()).to_numpy();print('rank check',v,np.max(abs(y-cor['rho_'+v])))
  x=x[sorted(set(cor.gene)|set(tam)|Lset|Mset|set(lit('09_translational.py','TCELL_CHECKPOINTS'))|{g for g in (sum(lit('09_translational.py','SIGS').values(),[])+lit('09_translational.py','MYELOID_TARGETS')+['STAB1']) if g in x})]
 x.to_parquet(R/'inputs'/(c+'.parquet'))
save(check,'expression_check')

