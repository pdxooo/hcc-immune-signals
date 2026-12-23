from base import *
df=pd.read_excel(D/'inputs/Thorsson.xlsx',sheet_name='PanImmune_MS')
f=df.loc[df['TCGA Study']=='LIHC'].copy().set_index('TCGA Participant Barcode')
src=inp('TCGA');src.index=src.index.str[:12];assert src.index.is_unique and f.index.is_unique
d=src.join(f,rsuffix='_feature')
d['M012']=d[['Macrophages M0','Macrophages M1','Macrophages M2']].sum(axis=1,min_count=3)
diff=(d.Macrophages-d.M012-d.Monocytes).abs().dropna()
assert len(diff)==362 and diff.max()<1e-12
d['M012_scaled']=d.M012*d['Leukocyte Fraction'];d['aggregate_scaled']=d.Macrophages*d['Leukocyte Fraction']
d['CD8_scaled']=d['T Cells CD8']*d['Leukocyte Fraction']
tests=[];rng=np.random.default_rng(202612126);Brep=2000
def rankcorr(u,v):
 r=stats.rankdata(u,axis=-1);s=stats.rankdata(v,axis=-1)
 r-=r.mean(axis=-1,keepdims=True);s-=s.mean(axis=-1,keepdims=True)
 return (r*s).sum(axis=-1)/np.sqrt((r*r).sum(axis=-1)*(s*s).sum(axis=-1))
def pcorr(x,y,w):
 a=rankcorr(x,y);b=rankcorr(x,w);c=rankcorr(y,w)
 return (a-b*c)/np.sqrt((1-b**2)*(1-c**2))
for v,features in [('M',['Macrophages','M012','Monocytes','Macrophages M0','Macrophages M1','Macrophages M2','Leukocyte Fraction','Macrophage Regulation','M012_scaled','aggregate_scaled']),('L',['T Cells CD8','Leukocyte Fraction','Lymphocyte Infiltration Signature Score','CD8_scaled']),('MLI',['Macrophages','M012','Leukocyte Fraction','M012_scaled'])]:
 for ft in features:
  g=d[sorted(set([v,ft,'Leukocyte Fraction']))].dropna()
  xx=g[v].to_numpy();yy=g[ft].to_numpy();ww=g['Leukocyte Fraction'].to_numpy();n=len(g)
  for typ in (['marginal'] if ft=='Leukocyte Fraction' else ['marginal','partial_LF']):
   if typ=='marginal':
    est=rankcorr(xx,yy);assert abs(est-stats.spearmanr(xx,yy).statistic)<1e-9
   else:est=pcorr(xx,yy,ww)
   bs=[]
   for j in range(10):
    ix=rng.integers(n,size=(Brep//10,n))
    bs.extend(rankcorr(xx[ix],yy[ix]) if typ=='marginal' else pcorr(xx[ix],yy[ix],ww[ix]))
   lo,hi=np.quantile(bs,[.025,.975]);df0=n-2-int(typ!='marginal')
   tests.append(dict(axis=v,feature=ft,adjustment=typ,n=n,rho=est,lo=lo,hi=hi,p=2*stats.t.sf(abs(est)*np.sqrt(df0/(1-est**2)),df0)))
res=dump(adj(pd.DataFrame(tests),by='adjustment'),'immune_specificity')
print(res.query('axis=="M"').round(4).to_string(index=False))
new=res.query('adjustment=="marginal"').copy();new['thorsson_feature']='thorsson_'+new.feature.str.replace(' ','_')
old=prev('thorsson_reference');cmp=new.merge(old[['axis','thorsson_feature','spearman_rho']],on=['axis','thorsson_feature'])
assert len(cmp)>=8 and (cmp.rho-cmp.spearman_rho).abs().max()<1e-7
dump(cmp,'immune_published_check')
# Keep broad and narrow definitions on identical donors. Bootstraps share the same rows across the two correlations.
g=d[['M','Macrophages','M012','Monocytes','Leukocyte Fraction','M012_scaled','aggregate_scaled']].dropna();n=len(g);comp=[]
for l,r in [('M012','Macrophages'),('M012_scaled','Leukocyte Fraction'),('aggregate_scaled','Leukocyte Fraction')]:
 x=g.M.to_numpy();y=g[l].to_numpy();w=g[r].to_numpy();est=rankcorr(x,y)-rankcorr(x,w)
 b=[]
 for _ in range(10):
  ix=rng.integers(n,size=(Brep//10,n));b.extend(rankcorr(x[ix],y[ix])-rankcorr(x[ix],w[ix]))
 lo,hi=np.quantile(b,[.025,.975]);comp.append(dict(axis='M',n=n,difference=l+' minus '+r,rho_1=rankcorr(x,y),rho_2=rankcorr(x,w),delta=est,lo=lo,hi=hi))
print(dump(comp,'immune_paired_differences').round(4).to_string(index=False))
# Two additional public downloads are different releases, not a substitute for Table S1.
c=pd.read_csv(D/'inputs/CIBERSORT.tsv',sep='\t');c.index=c.SampleID.str.replace('.','-',regex=False).str[:16]
c=c[c.index.isin(inp('TCGA').index)];assert c.index.is_unique
c=c.join(inp('TCGA')[['L','M']]);c['M012']=c[['Macrophages.M0','Macrophages.M1','Macrophages.M2']].sum(axis=1);c['aggregate']=c.M012+c.Monocytes
alt=[]
for nm in ['M012','aggregate','Monocytes']:
 alt.append(dict(source='GDC_raw_aliquot',n=len(c),measure=nm,rho=c.M.corr(c[nm],method='spearman')))
dump(alt,'immune_aliquot_sensitivity')
(D/'checks/immune_identity.json').write_text(json.dumps(dict(n=len(diff),max_abs_error=diff.max(),comparison='Macrophages = Monocytes + Macrophages M0 + M1 + M2',reproduced=len(cmp)),indent=1))

