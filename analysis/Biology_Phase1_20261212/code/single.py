from common import *
import gzip
sc=O/'results/scrna'
def aggregate(atl):
 d=pd.read_csv(sc/f'{atl}_myeloid_obs.csv',index_col=0);assert d.index.is_unique
 expected=[15892,4465][int(atl=='GSE151530')]; assert len(d)==expected
 d=d[(d.tissue=='Tumor')&(d.myeloid_state!='Doublet/ambient')].copy()
 groups=d.groupby(['patient_id','sample_id','myeloid_state'],sort=True)
 info=groups.size().rename('cells').reset_index();info['oldscore']=groups.TAM_module.mean().values;ng=len(info)
 G=groups.ngroup();a=np.zeros((len(tam)+1,ng),dtype='int64')
 if atl=='GSE149614':
  with gzip.open(S/'GSE149614_HCC.scRNAseq.S71915.count.txt.gz','rb') as f:
   h=f.readline().decode().strip().split('\t');assert len(set(h))==len(h);idx=pd.Index(h).get_indexer(d.index);assert min(idx)>=0
   present=[];genes=0
   for line in f:
    name,vals=line.split(b'\t',1);name=name.decode();genes+=1
    x=np.fromstring(vals,dtype=np.int32,sep='\t');assert len(x)==len(h) and x.min()>=0
    totals=np.bincount(G.to_numpy(),weights=x[idx],minlength=ng).astype(np.int64)
    a[-1]+=totals
    if name in tam:
     assert name not in present;present.append(name);a[tam.index(name)]=totals
    if genes%5000==0:print(atl,genes,flush=True)
 else:
  meta=pd.read_csv(S/'GSE151530_Info.txt.gz',sep='\t')
  bc=pd.read_csv(S/'GSE151530_barcodes.tsv.gz',header=None)[0];assert (meta.Cell==bc).all()
  ix=pd.Index(meta.S_ID+'_'+meta.Cell);assert ix.is_unique and d.index.isin(ix).all()
  meta.index=ix;assert (meta.loc[d.index,'Sample']==d.sample_id).all()
  g=G.reindex(ix,fill_value=-1).to_numpy();names=pd.read_csv(S/'GSE151530_genes.tsv.gz',sep='\t',header=None)[1]
  present=[x for x in tam if x in set(names)];mapping=pd.Index(tam).get_indexer(names);genes=len(names);nonzeros=0
  for part in pd.read_csv(S/'GSE151530_matrix.mtx.gz',sep=' ',header=None,skiprows=2,dtype=np.int32,chunksize=2000000):
   nonzeros+=len(part);i,j,v=part.to_numpy().T;cc=g[j-1];ok=cc>=0;rr=mapping[i[ok]-1];vv=v[ok];cc=cc[ok]
   a[-1]+=np.bincount(cc,weights=vv,minlength=ng).astype(np.int64)
   ok=rr>=0;np.add.at(a,(rr[ok],cc[ok]),vv[ok])
  assert nonzeros==95725575
 assert (a[-1]>0).all() and len(present)==45
 info['UMI']=a[-1];info['atlas']=atl
 for j,n in enumerate(tam):info[n]=a[j]
 print('matched',atl,len(d),genes,info.UMI.sum(),len(present),flush=True)
 info.to_csv(R/'inputs'/f'{atl}_raw_aggregate.csv',index=False)
 return info
if __name__=='__main__':
 for atl in ['GSE149614','GSE151530']:aggregate(atl)

