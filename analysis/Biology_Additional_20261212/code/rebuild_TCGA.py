from base import *
import gzip
RAW=P/'01_raw_data'
pm=pd.read_csv(RAW/'gencode.v36.annotation.gtf.gene.probemap',sep='\t')
mapping=dict(zip(pm.id,pm.gene));rows={}
with gzip.open(RAW/'TCGA-LIHC.star_fpkm.tsv.gz','rt') as f:
 samples=f.readline().rstrip('\n').split('\t')[1:]
 for row in f:
  gid,x=row.rstrip('\n').split('\t',1);symbol=mapping.get(gid)
  if symbol is not None:rows[symbol]=np.fromstring(x,sep='\t')
u=pd.DataFrame(rows,index=samples).astype(np.float32);del rows
u.index.name='sample_id';x=u.loc[u.index.str[13:15]=='01'].copy()
x=x.loc[inp('TCGA').index];print('TCGA',x.shape,x.columns[:4],flush=True)
old=np.load(P/'01_raw_data/TCGA.npz',allow_pickle=True)
t=pd.DataFrame(old['values'].T,index=old['samples'],columns=old['genes']).loc[x.index]
print('common',len(set(t)&set(x)),'order',t.columns.equals(x.columns),'max',abs(x-t.reindex(columns=x.columns)).max().max(),flush=True)
print('zero in markers',x[sorted(Lset)].eq(0).sum().to_dict(),flush=True)
dump([dict(raw_gene_count=x.shape[1],cache_gene_count=t.shape[1],common=len(set(t)&set(x)),only_raw=len(set(x)-set(t)),only_cache=len(set(t)-set(x)),missing_axis_genes=len((Lset|Mset)-set(t)),rank_input_sequence_same=x.columns.equals(t.columns),max_diff_shared=abs(x[t.columns.intersection(x.columns)]-t[x.columns.intersection(t.columns)]).max().max())],'TCGA_gene_background')
sys.path.insert(0,str(D/'checks/deps'));import gseapy as gp
gene_sets={k:v['HUGO symbols'].tolist() for k,v in sets.groupby('Cell population')}
def calc(X):
 o=gp.ssgsea(data=X.T,gene_sets=gene_sets,outdir=None,sample_norm_method='rank',no_plot=True,threads=6,seed=0,min_size=1,verbose=False)
 return o.res2d.pivot(index='Name',columns='Term',values='ES').astype(float).reindex(X.index)
sc=axes('TCGA').loc[x.index]
es=calc(x);u=z(es['Cytotoxic lymphocytes']);v=z(es['Monocytic lineage'])
rows=[]
for tag in gene_sets:
 h='ssGSEA_'+tag.replace(' ','_');r=sc[h];calc0=es[tag]
 rows.append(dict(population=tag,rho=stats.spearmanr(calc0,r).statistic,ES_max_error=abs(calc0-r).max(),z_max_error=abs(z(calc0)-z(r)).max()))
print(dump(rows,'TCGA_ssgsea_source_order').round(7).to_string(index=False),flush=True)
es.to_csv(D/'inputs/TCGA_es_ordered.csv')


