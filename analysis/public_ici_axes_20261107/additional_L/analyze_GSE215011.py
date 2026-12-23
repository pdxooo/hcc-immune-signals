from pathlib import Path
import sys,json,hashlib
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
PARENT=ROOT.parent
sys.path.insert(0,str(PARENT))
from score_axes import score_axes
from analyze_public_ici import response_stats

OLD=PARENT.parent/'supervisor_three_checks_20261021'
markers=json.loads((PARENT/'fixed_marker_sets.json').read_text())
path=OLD/'sources/GSE215011_gene_description_human_samples.txt.gz'
raw=pd.read_csv(path,sep='\t').set_index('gene_name')
meta=pd.read_csv(OLD/'GSE215011_sample_metadata_checked.csv')
meta['patient']=meta.title.str.split(', ').str[-1]
meta['response']=meta['group'].map({'Responder':'R','Nonresponder':'NR'})
assert len(meta)==10 and meta.patient.is_unique and meta.GSM.is_unique
assert meta.response.value_counts().to_dict()=={'R':5,'NR':5}
assert set(meta.tissue)=={'tumor'}
genes=markers['L']+markers['M']
coverage=[dict(gene=g,rows=int((raw.index==g).sum())) for g in genes]
assert all(x['rows']==1 for x in coverage)
expr=raw.loc[genes,meta.patient].astype(float).T
assert np.isfinite(expr.to_numpy()).all() and (expr.to_numpy()>=0).all()
expr.index=meta.GSM.to_list()
expr.index.name='sample_id'
expr.to_csv(ROOT/'GSE215011_marker_FPKM.csv')
scores,audit=score_axes(np.log2(expr+1),markers)
joined=meta.set_index('GSM').join(scores)
joined.index.name='sample_id'
joined.to_csv(ROOT/'GSE215011_patient_scores.csv')
r=response_stats(joined.L,joined.response,np.random.default_rng(20261108))
assert np.isclose(roc_auc_score(joined.response.eq('R'),joined.L),r['auc_higher_in_R'])
r.update(cohort='GSE215011',score='L',timing='Pretreatment per original article Methods',
    regimen='Nivolumab',sampling='5 responders and 5 nonresponders selected by response; not an unselected cohort')
previous=pd.read_csv(PARENT/'results/response_associations_all9.csv')
all_l=pd.concat([previous[previous.score=='L'].drop(columns='q_BH_all9'),pd.DataFrame([r])],ignore_index=True)
all_l['q_BH_all4_L_tests']=multipletests(all_l.p_exact_two_sided,method='fdr_bh')[1]
r['q_BH_all4_L_tests']=float(all_l.iloc[-1].q_BH_all4_L_tests)
r['q_BH_10_continuous_tests']=float(multipletests(np.r_[previous.p_exact_two_sided,r['p_exact_two_sided']],method='fdr_bh')[1][-1])
all_l.to_csv(ROOT/'L_all_four_cohorts.csv',index=False)
pd.DataFrame([r]).to_csv(ROOT/'GSE215011_L_result.csv',index=False)
(ROOT/'scoring_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf8')
paper=OLD/'sources/GSE215011_paper.xml'
tree=ET.parse(paper)
evidence=[''.join(x.itertext()) for x in tree.findall('.//p') if 'For the HCC immunotherapy patient cohorts' in ''.join(x.itertext())]
assert len(evidence)==1 and 'pretreatment HCC patients' in evidence[0]
(ROOT/'primary_source_timing.txt').write_text(evidence[0],encoding='utf8')
manifest=[dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in
    [path,paper,OLD/'sources/GSE215011_family.soft',OLD/'GSE215011_sample_metadata_checked.csv',PARENT/'score_axes.py',PARENT/'fixed_marker_sets.json']]
(ROOT/'input_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(5,5),layout='constrained')
rng=np.random.default_rng(20261108)
for x,(label,color) in enumerate([('NR','#727B89'),('R','#238B8E')]):
    sub=joined[joined.response==label]
    ax.scatter(x+rng.uniform(-.09,.09,len(sub)),sub.L,s=55,color=color)
    ax.plot([x-.17,x+.17],[sub.L.mean()]*2,color=color,lw=2)
ax.set_xticks([0,1],['Nonresponders (5)','Responders (5)'])
ax.set_xlim(-.5,1.5);ax.set_ylabel('Fixed lymphoid axis L (cohort z-score)')
ax.set_title(f'GSE215011 | Pretreatment tumors\nAUC={r["auc_higher_in_R"]:.3f}; exact P={r["p_exact_two_sided"]:.3f}')
fig.savefig(ROOT/'GSE215011_L.png',dpi=200);fig.savefig(ROOT/'GSE215011_L.pdf')
plt.close(fig)
before=json.loads((PARENT/'protected_documents_before.json').read_text())
assert all(hashlib.sha256(Path(f).read_bytes()).hexdigest()==h for f,h in before.items())
print(json.dumps(r,indent=2))
print('Constant genes:',[(a['axis'],a['constant_genes']) for a in audit])
