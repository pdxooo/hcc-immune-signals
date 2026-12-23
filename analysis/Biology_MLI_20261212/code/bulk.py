from patient import *
d=inp('TCGA');d.index=d.index.str[:12]
b=pd.read_csv(AA/'inputs'/'Thorsson_LIHC.csv',index_col='TCGA Participant Barcode')
df=d.join(b,rsuffix='_ref')
df['M012']=df[['Macrophages M0','Macrophages M1','Macrophages M2']].sum(axis=1,min_count=3)
assert d.index.is_unique and b.index.is_unique and np.allclose(d.M-d.L,d.MLI,atol=1e-6)
assert(len(df.M012.dropna())==362)
assert (df.Macrophages-df.Monocytes-df.M012).abs().max()<1e-9
res=[];conds=[]
def pcLF(v,y,lf):
 x=rankstd(v);w=rankstd(y);g=rankstd(lf)
 def dot(x,y):return (x*y).sum(axis=-1)
 l,m,b=pc(dot(x,w),dot(x,g),dot(w,g))
 return np.stack([-l,m,b,b+l,b-m,abs(b)-abs(l),abs(b)-abs(m)],axis=-1)
for k in ['Macrophages','M012','Lymphocytes','T Cells CD8','Leukocyte Fraction']:
 q=df[['L','M','MLI',k]].dropna();v=q[['L','M','MLI']].to_numpy().T;y=q[k].to_numpy()
 res.append(summary('TCGA','Thorsson',k,v,y))
 if k=='Leukocyte Fraction':continue
 q=df[['L','M','MLI',k,'Leukocyte Fraction']].dropna()
 r=q[['L','M','MLI']].to_numpy().T;y1=q[k].to_numpy();g=q['Leukocyte Fraction'].to_numpy()
 a=pcLF(r,y1,g);ring=np.random.default_rng(21009)
 boots=np.concatenate([pcLF(r[:,ix],y1[ix],g[ix]) for ix in [ring.integers(len(g),size=(250,len(g))) for _ in range(B//250)]])
 row=dict(reference=k,n=len(g))
 for j,col in enumerate(cols[:7]):
  row[col]=a[j];row[col+'_lo'],row[col+'_hi']=np.quantile(boots[:,j],[.025,.975])
 conds.append(row)
dump(res,'TCGA_expression');dump(conds,'TCGA_LF_adjusted')
for u in [res,conds]:print(pd.DataFrame(u)[['reference','n']+cols[:3]+['delta_abs_L','delta_abs_L_lo','delta_abs_L_hi']].round(3).to_string(index=False))
# Read all planned outcome comparisons without refitting or selecting positive results.
a=pd.read_csv(A/'core/comparisons.csv').rename(columns={'delta_CV_C':'estimate','CI_low':'lo','CI_high':'hi'})
a=a[a.comparison.isin(['MLI minus L','L_M minus L'])].copy();a['design']='within-cohort CV'
b=pd.read_csv(AA/'results'/'locked_contrasts.csv');b=b[(b.metric=='C')&b.comparison.isin(['MLI minus L','L_M minus L'])].copy();b['endpoint']='OS';b['design']='fixed TCGA original'
allr=pd.concat([a,b])[['cohort','endpoint','design','comparison','estimate','lo','hi']]
assert len(allr)==26;dump(allr,'clinical_comparisons')

