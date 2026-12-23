from common import *
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from itertools import product
from lifelines import CoxPHFitter
import pyarrow.parquet as pq
corr=pd.read_csv(O/'results/myeloid_module/genomewide_rho_with_axes.csv');universe=set(corr.gene)
x=pd.read_parquet(R/'inputs/TCGA.parquet',use_threads=False)
def select(a,b,anchor):
 q=corr[(corr.rho_M>=a)&(corr.rho_M_minus_rho_L>=b)]
 lis=q.nlargest(400,'rho_M').gene.tolist() if len(q)>400 else q.gene.tolist()
 if anchor not in lis:lis.append(anchor)
 xx=x[lis].rank().to_numpy();rr=np.corrcoef(xx.T);dd=np.clip(1-abs(rr),0,1)
 T=linkage(squareform(dd,checks=False),method='average')
 for t in np.arange(.70,.19,-.02):
  f=fcluster(T,t=t,criterion='distance'); genes=sorted(np.array(lis)[f==f[lis.index(anchor)]])
  if len(genes)<=60:return len(q),round(float(t),2),genes
 raise ValueError('no permitted cut')
rows=[];gene_sets={}
for a,b,anchor in product([.55,.60,.65],[.15,.20,.25],['C1QA','C1QB','C1QC','TYROBP']):
 n,t,g=select(a,b,anchor)
 if (a,b,anchor)==(.60,.20,'C1QA'):assert set(g)==set(tam) and n==91 and t==.4
 key=next((k for k,v in gene_sets.items() if v==g),f'M{len(gene_sets)+1:02}')
 gene_sets[key]=g;rows.append(dict(min_rho=a,min_gap=b,anchor=anchor,candidates=n,cut=t,id=key,size=len(g),shared=len(set(g)&set(tam)),Jaccard=len(set(g)&set(tam))/len(set(g)|set(tam)),genes=' '.join(g)))
grid=save(rows,'module_grid')
print(grid.groupby(['min_rho','min_gap']).agg({'size':['min','max'],'Jaccard':['min','max']}).round(3),flush=True)
freq=pd.Series([g for k in grid.id for g in gene_sets[k]]).value_counts().rename_axis('gene').reset_index(name='runs');freq['in_45']=freq.gene.isin(tam);save(freq,'module_frequency')
gene_sets['no_axis']=sorted(set(tam)-Mset-Lset);gene_sets['no_ann']=sorted(set(tam)-ann);gene_sets['no_either']=sorted(set(tam)-ann-Lset-Mset)
gene_sets['original']=sorted(tam)
gmt=B/'c8.all.v2024.1.Hs.symbols.gmt'
ref={s.split('\t')[0]:set(s.strip().split('\t')[2:]) for s in gmt.read_text().splitlines() if s.startswith('AIZARANI_LIVER') and 'KUPFFER' in s.split('\t')[0]}
assert len(ref)==5;over=[]
for k,genes in gene_sets.items():
 for nm,rs in ref.items():
  use=rs&universe;shared=use&set(genes);p=stats.hypergeom.sf(len(shared)-1,len(universe),len(use),len(genes))
  over.append(dict(id=k,signature=nm,size=len(genes),ref_n=len(rs),ref_in_universe=len(use),shared=len(shared),enrichment=len(shared)*len(universe)/len(use)/len(genes),p=p,overlap=' '.join(sorted(shared))))
save(adj(pd.DataFrame(over),by='id'),'module_signatures')
sigs=lit('09_translational.py','SIGS');targets=lit('09_translational.py','TCELL_CHECKPOINTS')+[k.replace('CLEVER1_STAB1','STAB1') for k in lit('09_translational.py','MYELOID_TARGETS')]
summary=[];surv=[];comp=[];common5=[];covered=set.union(*[set(v) for v in gene_sets.values()])|Lset|Mset|set(sum(sigs.values(),[]))|set(targets)
for c in F:
 path=R/'inputs'/(c+'.parquet'); cols=sorted(covered&set(pq.read_schema(path).names))
 e=pd.read_parquet(path,columns=cols,use_threads=False);d=inp(c);e=e.loc[d.index];assert e.index.equals(d.index)
 zz=z(e);ranks=e.rank().to_numpy();corrs=pd.DataFrame(np.corrcoef(ranks.T),index=cols,columns=cols)
 X=np.column_stack([np.ones(len(d)),d[['L','M']].rank()]);resid=ranks-X@np.linalg.lstsq(X,ranks,rcond=None)[0]
 partial=pd.DataFrame(np.corrcoef(resid.T),index=cols,columns=cols)
 for k,g in gene_sets.items():
  u=[v for v in g if v in e];score=z(zz[u].mean(axis=1))
  def med(m):return np.median(m.loc[u,u].values[np.triu_indices(len(u),1)]) if len(u)>1 else np.nan
  summary.append(dict(cohort=c,id=k,n_genes=len(u),module_size=len(g),within_rho=med(corrs),residual_rho_LM=med(partial),rho_score_original=stats.spearmanr(score,d.TAM_module_z)[0],rho_score_M=stats.spearmanr(score,d.M)[0]))
  for ep in ['OS',E[c]]:
   sub=data(c,ep);sub['score']=score;cov=C+['score']
   model=CoxPHFitter().fit(sub[cov+[ep+'_time',ep]],ep+'_time',ep);r=model.summary.loc['score']
   surv.append(dict(cohort=c,id=k,endpoint=ep,n=len(sub),events=int(sub[ep].sum()),HR=r['exp(coef)'],lo=r['exp(coef) lower 95%'],hi=r['exp(coef) upper 95%'],p=r.p))
 for label,g in list(sigs.items())+[(g,[g]) for g in targets]:
  sets=[('original',set(g)),('exclude_LM',set(g)-Mset-Lset),('exclude_LM_TAM',set(g)-Mset-Lset-set(tam))]
  for version,gg in sets:
   u=sorted(gg&set(e));inf=dict(cohort=c,feature=label,type='gene' if len(g)==1 else 'signature',version=version,available=len(u),excluded=' '.join(sorted(set(g)-gg)))
   if not u:comp.append(inf);continue
   val=zz[u].mean(axis=1);a=val[d.immune_class=='Myeloid-dominant'];b=val[d.immune_class=='Lymphoid-dominant'];test=stats.mannwhitneyu(a,b)
   kw=stats.kruskal(*[val[d.immune_class==i] for i in d.immune_class.unique()])
   comp.append(dict(**inf,delta_M_vs_L=2*test.statistic/len(a)/len(b)-1,p=test.pvalue,four_class_p=kw.pvalue,rho_MLI=stats.spearmanr(val,d.MLI)[0]))
 for marker,col in [('L_shared5',z(e[sorted(Lset-{'EOMES','FGFBP2'})].mean(axis=1))),('L_ss',axes(c).L_ss),('M_ss',axes(c).M_ss),('MLI_ss',axes(c).MLI_ss)]:
  for ep in ['OS',E[c]]:
   sub=data(c,ep);sub['score']=col
   rr=CoxPHFitter().fit(sub[C+['score',ep+'_time',ep]],ep+'_time',ep).summary.loc['score']
   common5.append(dict(cohort=c,endpoint=ep,score=marker,rank_rho=stats.spearmanr(col.loc[d.index],d[marker.split('_')[0]])[0],HR=rr['exp(coef)'],lo=rr['exp(coef) lower 95%'],hi=rr['exp(coef) upper 95%'],p=rr.p))
 print(c,'finished',flush=True)
save(summary,'module_coherence');save(adj(pd.DataFrame(surv),by=['cohort','endpoint']),'module_survival')
df=adj(pd.DataFrame(comp),by=['cohort','type','version']);save(adj(df,'four_class_p','four_class_q',['cohort','type','version']),'class_overlap')
save(common5,'scoring_sensitivity')
