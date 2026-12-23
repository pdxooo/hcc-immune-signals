from base import *
from scipy.stats import spearmanr,hypergeom
import pyarrow.parquet as pp
from collections import defaultdict
a=pd.read_csv(O/'results/myeloid_module/genomewide_rho_with_axes.csv').set_index('gene')
eligible=set(a.query('rho_M>=.6 & rho_M_minus_rho_L>=.2').index)
assert len(eligible)==91 and 'C1QA' not in eligible and set(tam)<=eligible|{'C1QA'}
# Published C1QC and SPP1 TAM panels. https://doi.org/10.3389/fimmu.2021.694801
gene_sets={'C1QC_TAM':'C1QA C1QB ITM2B C1QC HLA-DMB MS4A6A CTSC TBXAS1 TMEM176B SYNGR2 ARHGDIB TMEM176A UCP2 CAPZB MAF TREM2 MSR1'.split(),'SPP1_TAM':'SPP1 PCSK5 SLC11A1 VCAN SLC25A37 FLNA UPP1 BCL6 AQP9 TIMP1 VEGFA ADM MARCO FN1 IL1RN'.split()}
N=10000; rng=np.random.default_rng(202612125)
x={};ref=[];setsout=[];profiles=[];univ=set(a.index)
for name,genes in gene_sets.items():
 overlap=set(tam)&set(genes);s=univ&set(genes)
 setsout.append(dict(panel=name,source='10.3389/fimmu.2021.694801',panel_size=len(genes),within_10515=len(s),overlap=len(overlap),members=' '.join(sorted(overlap)),Jaccard=len(overlap)/len(set(tam)|set(genes)),p=hypergeom.sf(len(overlap)-1,len(univ),len(s),45)))
dump(adj(pd.DataFrame(setsout)),'TAM_literature_overlap')
for c in F:
 file=R/'inputs'/(c+'.parquet');chosen=(eligible|set(tam)|set(sum(gene_sets.values(),[])))&set(pp.read_schema(file).names)
 X=pd.read_parquet(file,columns=sorted(chosen)).loc[inp(c).index];assert X.notna().all().all()
 x[c]=X
 for tag,genes in gene_sets.items():
  for mode in ['original','disjoint']:
   tt=sorted((set(tam) if mode=='original' else set(tam)-set(genes)-Mset-ann)&chosen)
   gg=sorted((set(genes) if mode=='original' else set(genes)-set(tam)-Mset-ann)&chosen)
   if mode=='disjoint':assert not set(tt)&set(gg)
   u=z(X[tt]).mean(axis=1);v=z(X[gg]).mean(axis=1)
   design=np.c_[np.ones(len(X)),inp(c)[['L','M']].rank()];both=np.c_[u.rank(),v.rank()]
   r=both-design@np.linalg.lstsq(design,both,rcond=None)[0]
   profiles.append(dict(cohort=c,panel=tag,mode=mode,module_n=len(tt),panel_n=len(gg),panel_used=' '.join(gg),rho=spearmanr(u,v).statistic,partial_rho_after_L_M=np.corrcoef(r.T)[0,1]))
dump(profiles,'TAM_signature_scores')
for mode in ['matched_45','disjoint_39']:
 # Fix original seed, axis overlaps and number of available genes on each platform. Preserve bins of TCGA rho_M in each random comparison.
 forbidden=Mset|Lset
 if mode=='disjoint_39':forbidden=forbidden|ann
 fixed=sorted(({'C1QA'}|((Mset|Lset)&set(tam))) if mode=='matched_45' else set())
 orig=set(tam) if mode=='matched_45' else set(tam)-forbidden
 poolgenes=sorted(eligible-forbidden-set(fixed));assert orig<=set(fixed)|set(poolgenes)
 strata=defaultdict(list);grp=pd.qcut(a.loc[poolgenes,'rho_M'],3,labels=False)
 for gn in poolgenes:strata[(int(grp[gn]),tuple(gn in x[c] for c in F))].append(gn)
 cols=sorted(set(poolgenes)|set(fixed));ids={n:i for i,n in enumerate(cols)}
 y0=np.array([ids[k] for k in sorted(orig)],int);samples=np.tile(np.array([ids[k] for k in fixed],int),(N,1))
 for key,gs in strata.items():
  count=len(set(gs)&orig)
  if not count:continue
  sample=np.asarray([ids[k] for k in gs])[np.argsort(rng.random((N,len(gs))),axis=1)[:,:count]]
  samples=np.concatenate([samples,sample],axis=1)
 assert samples.shape==(N,len(orig))
 for c in F:
  d=inp(c);X=x[c].reindex(columns=cols);available=~X.isna().all().to_numpy()
  n0=available[y0].sum();assert np.all(available[samples].sum(1)==n0)
  mat=X.rank().fillna(0).to_numpy();dd=np.c_[np.ones(len(d)),d[['L','M']].rank()];rs=mat-dd@np.linalg.lstsq(dd,mat,rcond=None)[0]
  sampled=samples[available[samples]].reshape(N,n0);obs=y0[available[y0]];ia,ib=np.triu_indices(n0,1)
  for typ,v in [('rho',mat),('partial_rho_after_L_M',rs)]:
   rr=np.zeros((len(cols),len(cols)));rr[np.ix_(available,available)]=np.corrcoef(v[:,available].T)
   val=np.median(rr[obs[ia],obs[ib]])
   if mode=='matched_45':
    g=prev('module_coherence').query('cohort==@c & id=="original"').iloc[0]
    assert abs(val-(g.within_rho if typ=='rho' else g.residual_rho_LM))<1e-7
   sims=np.concatenate([np.median(rr[chunk[:,ia],chunk[:,ib]],axis=1) for chunk in np.array_split(sampled,40)])
   ref.append(dict(cohort=c,mode=mode,statistic=typ,available=int(n0),observed=val,ref_median=np.median(sims),ref_P025=np.quantile(sims,.025),ref_P975=np.quantile(sims,.975),obs_minus_ref=val-np.median(sims),fraction_reference_ge_obs=np.mean(sims>=val),references=N,median_overlapping_genes=np.median(np.isin(sampled,obs).sum(1))))
zz=dump(ref,'TAM_matched_comparison');print(zz.query('statistic=="partial_rho_after_L_M"').iloc[:,:10].round(4).to_string(index=False))
print(get('TAM_literature_overlap').round(3).to_string(index=False))
print(get('TAM_signature_scores').query('mode=="disjoint"')[['cohort','panel','rho','partial_rho_after_L_M']].round(3).to_string(index=False))
