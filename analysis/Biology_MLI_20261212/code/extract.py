from base import *
summary=[]
for at in AT:
 d,m=prepare(at)
 print(at,len(d),d.patient_id.nunique(),d.sample_id.nunique(),d.groupby('patient_id').label.agg(lambda x:(x>0).sum()).describe(),flush=True)
 count=np.zeros((len(d),15),dtype=np.int64)
 if at==AT[0]:
  present=[];ng=0
  with gzip.open(S/'GSE149614_HCC.scRNAseq.S71915.count.txt.gz','rb') as f:
   h=f.readline().decode().strip().split('\t');ix=pd.Index(h).get_indexer(d.index);assert ix.min()>=0
   for line in f:
    name,x=line.split(b'\t',1);name=name.decode();ng+=1
    row=np.fromstring(x,dtype=np.int32,sep='\t')
    assert len(row)==len(h)
    y=row[ix];count[:,-1]+=y
    if name in genes:
     assert name not in present;present.append(name);count[:,genes.index(name)]=y
    if ng%10000==0: print(ng,'genes')
  assert sorted(present)==sorted(genes)
 else:
  names=pd.read_csv(S/'GSE151530_genes.tsv.gz',sep='\t',header=None)[1];ng=len(names)
  mapping=pd.Index(genes).get_indexer(names);ix=d.index.get_indexer(m.index)
  assert sorted(mapping[mapping>=0])==list(range(len(genes)))
  nz=0
  for part in pd.read_csv(S/'GSE151530_matrix.mtx.gz',sep=' ',header=None,skiprows=2,dtype=np.int32,chunksize=2000000):
   nz+=len(part);i,j,x=part.to_numpy().T;cc=ix[j-1];keep=cc>=0;rows=mapping[i[keep]-1];cols=cc[keep];values=x[keep]
   count[:,-1]+=np.bincount(cols,weights=values,minlength=len(d)).astype('i8')
   ok=rows>=0;np.add.at(count,(cols[ok],rows[ok]),values[ok])
  assert nz==95725575
 assert (count[:,-1]>0).all() and (count.sum(axis=0)>0).all()
 test=pd.DataFrame(count,index=d.index,columns=genes+['umi'])
 sub=pd.read_csv(O/'results/scrna'/f'{at}_myeloid_obs.csv',index_col=0)
 sub=sub[(sub.tissue=='Tumor') & (sub.myeloid_state!='Doublet/ambient')]
 prev=pd.read_csv(R/'inputs'/f'{at}_raw_aggregate.csv')
 for g in ['ADAP2','CSF1R','FPR3','umi']:
  ob=test.loc[sub.index,g].groupby(sub.sample_id).sum().sort_index()
  old=prev.groupby('sample_id')[g if g!='umi' else 'UMI'].sum().sort_index()
  assert ob.equals(old) or (list(ob.index)==list(old.index) and np.allclose(ob,old,atol=0,rtol=0)),g
 print('Independent raw checks passed',at,flush=True)
 np.savez_compressed(T/'local'/f'{at}.npz',genes=genes,a=count,pt=d.patient_id.astype(str).values.astype('U'),sm=d.sample_id.astype(str).values.astype('U'),label=d.label.to_numpy())
 summary.append(dict(atlas=at,genes_in_matrix=ng,cells=len(d),patients=d.patient_id.nunique(),samples=d.sample_id.nunique(),myeloid=(d.label==1).sum(),T_or_TNK=(d.label==2).sum(),B=(d.label==3).sum(),other=(d.label==0).sum(),L=7,M=7,original_label_check='pass',sample_umi_and_3_markers_vs_phase1='pass'))
dump(summary,'cell_check')

