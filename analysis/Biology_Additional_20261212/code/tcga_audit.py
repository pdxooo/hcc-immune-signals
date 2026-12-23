from base import *
exec((D/'code/rebuild_TCGA.py').read_text(encoding='utf-8-sig').split("dump([dict(raw_gene_count")[0])
import scipy
label=pd.read_csv(O/'results/myeloid_module/genomewide_rho_with_axes.csv').set_index('gene')
lym=list(pd.read_csv(O/'results/myeloid_module/LYM_module_genes.csv').gene)
genes=Lset|Mset
full=set(x.median(axis=0).loc[lambda s:s>=1].index);print('>=1',len(full),'matches',full==set(label.index))
assert full==set(label.index)
q=set(label.index[(label.rho_M>=.60)&(label.rho_M_minus_rho_L>=.2)])|{'C1QA'}
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from itertools import product
df0=inp('TCGA')
checks=[]
def checkscore(g,nm,ref):
 q=x[sorted(g)].astype(float)
 f=z(z(q).mean(axis=1)) if nm in ['TAM','LYM'] else z(q.mean(axis=1))
 checks.append(dict(score=nm,n=len(f),genes=len(g),max_abs_error=abs(f-ref).max(),rho=f.corr(ref,method='spearman')))
checkscore(Lset,'L',df0.L);checkscore(Mset,'M',df0.M);checkscore(set(tam),'TAM',df0.TAM_module_z);checkscore(set(lym),'LYM',df0.LYM_module_z)
gx=x[sorted(full)].rank();gg=gx.corrwith(df0.M.rank());gl=gx.corrwith(df0.L.rank())
print('differences rho',abs(gg-label.rho_M).max(),abs(gl-label.rho_L).max())
gc=prev('module_grid');recs=[]
for r in gc.itertuples():
 use=list(label.index[(label.rho_M>=r.min_rho)&(label.rho_M_minus_rho_L>=r.min_gap)])
 fresh=set(gg.index[(gg>=r.min_rho)&((gg-gl)>=r.min_gap)])
 agree=set(use)==fresh
 if r.anchor not in use:use.append(r.anchor)
 rr=np.corrcoef(x[use].rank().to_numpy().T)
 tr=linkage(squareform(np.clip(1-abs(rr),0,1),checks=False),method='average')
 for level in np.arange(.7,.19,-.02):
  f=fcluster(tr,t=level,criterion='distance');u=set(np.array(use)[f==f[use.index(r.anchor)]])
  if len(u)<=60:break
 recs.append(dict(id=r.id,anchor=r.anchor,min_rho=r.min_rho,min_gap=r.min_gap,candidates_equal=agree,genes_equal=(u==set(r.genes.split())),n=len(u),missing=' '.join(sorted(set(r.genes.split())-u)),extra=' '.join(sorted(u-set(r.genes.split())))))
print(dump(checks,'TCGA_raw_scores').to_string(index=False))
print(dump(recs,'TCGA_raw_module_grid').groupby(['candidates_equal','genes_equal']).size())
features=set(lit('09_translational.py','TCELL_CHECKPOINTS')+lit('09_translational.py','MYELOID_TARGETS')+sum(lit('09_translational.py','SIGS').values(),[])+['STAB1'])
extra=set('C1QA C1QB ITM2B C1QC HLA-DMB MS4A6A CTSC TBXAS1 TMEM176B SYNGR2 ARHGDIB TMEM176A UCP2 CAPZB MAF TREM2 MSR1 SPP1 PCSK5 SLC11A1 VCAN SLC25A37 FLNA UPP1 BCL6 AQP9 TIMP1 VEGFA ADM MARCO FN1 IL1RN'.split())
compare=[]
for name,gs in [('common',set(t)),('10515',full),('axis',genes),('TAM',set(tam)),('LYM',set(lym)),('C1QA_and_candidates',q),('class_signatures',features),('published_panels',extra)]:
 h=sorted(gs&set(t)&set(x));err=(x[h]-t[h]).abs().max(axis=0)
 compare.append(dict(feature=name,compared=len(h),missing_from_cache=' '.join(sorted((gs&set(x))-set(t))),max_diff=err.max(),genes_gt_1e_5=(err>1e-5).sum()))
print(dump(compare,'TCGA_cache_audit').to_string(index=False))
x[sorted((full|extra|genes|features)&set(x))].astype('float64').to_parquet(D/'inputs/TCGA_source_subset.parquet')

