from base2 import *
from itertools import combinations
import gzip
qf=O/'results/tcga_extras'
lym=pd.read_csv(O/'results/myeloid_module/LYM_module_genes.csv').gene.tolist()
sg='09_translational.py'
panels={'L':Lset,'M':Mset,'Mac45':set(tam),'Lym8':set(lym),'Annotation':ann,'T11':set(lit(sg,'TCELL_CHECKPOINTS')),'My21':set(k.replace('CLEVER1_STAB1','STAB1') for k in lit(sg,'MYELOID_TARGETS')),**{k:set(v) for k,v in lit(sg,'SIGS').items()}}
S=Lset|Mset|set(tam)|set(lym)|ann
rows=[];pair=[];contr=[];poold=[];tabs=[];key=[]
de=pd.read_csv(qf/'deg_myeloid_vs_lymphoid_dominant.csv')
for name,v in panels.items():print(name,len(v),sorted(S&v) if name not in ['Annotation','Mac45'] else '-')
gene={'myeloid':set(['AKR1B10','SPP1','CRP','CCL20','SPINK1'])}
signs={}
for k in ['myeloid','lymphoid']:
 x=pd.read_csv(qf/('enrichment_up_'+k+'.csv'))
 terms=['HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION','HALLMARK_ANGIOGENESIS','HALLMARK_KRAS_SIGNALING_UP'] if k=='myeloid' else ['KEGG_METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450','KEGG_PPAR_SIGNALING_PATHWAY','KEGG_PRIMARY_BILE_ACID_BIOSYNTHESIS']
 for term in terms:
  v=x.loc[x.Term==term,'Genes'].iloc[0]
  signs[term]=set(v.split(';'))
for c in F:
 x=expr(c);d=inp(c);g=set(x)
 for k,v in panels.items():
  rows.append(dict(cohort=c,panel=k,size=len(v),n=len(g&v),genes=' '.join(sorted(v)),missing=' '.join(sorted(v-g)),available=' '.join(sorted(v&g))))
 for i,j in combinations(panels,2):
  inter=panels[i]&panels[j];pair.append(dict(cohort=c,A=i,B=j,shared=len(inter),genes=' '.join(sorted(inter)),measurable=len(g&inter),measured_shared=' '.join(sorted(g&inter))))
 for k in ['L','M']:
  a=d[k];key.append(dict(cohort=c,axis=k,low=sum(a<a.median()),high=sum(a>=a.median()),ties=sum(a==a.median())))
 md=d.immune_class=='Myeloid-dominant';ld=d.immune_class=='Lymphoid-dominant'
 assert md.any() and ld.any()
 for name,genes in (lit(sg,'SIGS')|{'Mac45':tam}).items():
  for banned,label in [(Lset|Mset,'no L or M'),(S if name!='Mac45' else S-set(tam)|ann|Lset|Mset|set(lym),'strict')]:
   keep=sorted((set(genes)&g)-banned)
   if len(keep)==0:continue
   a=z(x[keep]).mean(axis=1)
   u=stats.mannwhitneyu(a[md],a[ld])
   contr.append(dict(cohort=c,feature=name,rule=label,n=len(keep),kept=' '.join(keep),removed=' '.join(sorted(set(genes)&banned)),unavailable=' '.join(sorted(set(genes)-g)),delta=2*u.statistic/md.sum()/ld.sum()-1,p=u.pvalue,rho_M=stats.spearmanr(a,d.M).statistic))
 for nm,gs in (signs|{i:{i} for i in gene['myeloid']}).items():
  for cut in ['available','no axes or modules']:
   inc=sorted((gs&g)-(set() if cut=='available' else Lset|Mset|set(tam)|set(lym)))
   if not inc:continue
   a=z(x[inc]).mean(axis=1);uu=stats.mannwhitneyu(a[md],a[ld])
   poold.append(dict(cohort=c,panel=nm,rule=cut,size=len(gs),n=len(inc),used=' '.join(inc),myeloid_n=md.sum(),lymphoid_n=ld.sum(),delta_mean=a[md].mean()-a[ld].mean(),cliff=2*uu.statistic/md.sum()/ld.sum()-1,p=uu.pvalue))
 use=de.loc[(de.direction!='NS')&de.gene.isin(g)].copy()
 diff=x[md][use.gene].mean()-x[ld][use.gene].mean()
 use['new_contrast']=diff.reindex(use.gene).to_numpy();use['same']=np.sign(use.new_contrast)==np.sign(use.diff_log2)
 for f,q in [('all',use),('no axes or modules',use.loc[~use.gene.isin(Lset|Mset|set(tam)|set(lym))])]:
  tabs.append(dict(cohort=c,rule=f,selected_TCGA=sum(de.direction!='NS'),n=len(q),concordant=q.same.sum(),fraction=q.same.mean(),rho=stats.spearmanr(q.diff_log2,q.new_contrast).statistic))
write2(rows,'Panels');write2(pair,'Overlap');print(write2(key,'Ties').to_string(index=False))
ct=write2(adj(pd.DataFrame(contr),by=['cohort','rule']),'Omit genes')
print(ct[ct.rule.eq('strict')&ct.feature.isin(['Myeloid_checkpoint_composite','Mac45'])][['cohort','feature','n','delta','q','rho_M']].round(3).to_string(index=False))
p=write2(adj(pd.DataFrame(poold),by=['cohort','rule']),'Pathway subsets')
print(p.query('rule=="available"').pivot(index='panel',columns='cohort',values='cliff').round(3))
print(write2(tabs,'Directions').round(3).to_string(index=False))
raw=P/'01_raw_data';mp=pd.read_csv(raw/'gencode.v36.annotation.gtf.gene.probemap',sep='\t');keys=dict(zip(mp.id,mp.gene))
xx={}
with gzip.open(raw/'TCGA-LIHC.star_fpkm.tsv.gz','rt') as fh:
 ids=fh.readline().strip().split('\t')[1:]
 for line in fh:
  k,v=line.split('\t',1)
  if keys.get(k) in Lset|Mset:xx[keys[k]]=np.fromstring(v,sep='\t',dtype='float32')
a=pd.DataFrame(xx,index=ids)
tissue=[]
for nm,v in [('L',Lset),('M',Mset)]:
 a1=a[sorted(v)].mean(axis=1);tt=a1[a.index.str[13:15]=='01'];nn=a1[a.index.str[13:15]=='11']
 tt.index=tt.index.str[:12];nn.index=nn.index.str[:12]
 pp=pd.concat([tt,nn],axis=1).dropna()
 tissue.append(dict(axis=nm,tumors=len(tt),adjacent=len(nn),pairs=len(pp),median_paired_difference=(pp.iloc[:,0]-pp.iloc[:,1]).median(),paired_Wilcoxon=stats.wilcoxon(pp.iloc[:,0],pp.iloc[:,1]).pvalue,unpaired_MWU=stats.mannwhitneyu(tt,nn).pvalue))
print(write2(tissue,'Paired'))

