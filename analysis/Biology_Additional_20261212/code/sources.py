from base import *
# First-party public downloads used. No protected clinical repository or credentials needed here.
import urllib.request
urls={'CIBERSORT.tsv':'https://api.gdc.cancer.gov/data/b3df502e-3594-46ef-9f94-d041a20a0b9a','TCGA_CDR.xlsx':'https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81','Thorsson.xlsx':'https://ars.els-cdn.com/content/image/1-s2.0-S1074761318301213-mmc2.xlsx'}
for sub in ['inputs','checks','results']:(D/sub).mkdir(exist_ok=True)
listing=[]
for name,url in urls.items():
 p=D/'inputs'/name
 if not p.is_file():urllib.request.urlretrieve(url,p)
 listing.append(dict(file=name,source=url,sha256=audit_file(p)))
f=D/'inputs/Thorsson_LIHC.csv'
if not f.exists():
 u=pd.read_excel(D/'inputs/Thorsson.xlsx',sheet_name='PanImmune_MS')
 u[u['TCGA Study']=='LIHC'].to_csv(f,index=False)
for p in [P/'01_raw_data'/n for n in ['TCGA-LIHC.star_fpkm.tsv.gz','gencode.v36.annotation.gtf.gene.probemap','clinical.project-tcga-lihc.2026-06-16.json']]+[R/'inputs'/f'{c}_analysis.csv' for c in allc]+[R/'inputs'/f'{c}.parquet' for c in F]+[O/'data/processed/chcc_hbv_expr_tumor.parquet',O/'data/processed/chcc_hbv_clinical.csv',P/'01_raw_data/TCGA.npz',O/'results/myeloid_module/genomewide_rho_with_axes.csv',O/'data/genesets/genes.txt',O/'results/myeloid_module/TAM_module_genes.csv']+[O/'results/immune_axes'/(c.replace('-','_')+'_'+s+'.csv') for c in allc for s in ['module_scores','immune_scores']]:
 listing.append(dict(file=p.name,source=p.relative_to(P).as_posix(),sha256=audit_file(p)))
pd.DataFrame(listing).to_csv(D/'checks/source_manifest.csv',index=False,encoding='utf-8-sig')
print('manifest',len(listing))

