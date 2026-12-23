"""Exploratory pretreatment-only application of frozen L/M/MLI rules.

No manuscript edits. Clinical labels come verbatim from source Table S7.
GENCODE35 merged exon lengths convert public STAR counts to TPM.
"""
from pathlib import Path
import gzip, re, json, sys, hashlib, shutil
import numpy as np
import pandas as pd
from pypdf import PdfReader
from scipy.stats import mannwhitneyu, spearmanr, rankdata
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
SRC=ROOT/'sources'; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
OLD=ROOT.parent/'public_ici_axes_20261107'
sys.path.insert(0,str(OLD))
from score_axes import score_axes
MARKERS=json.loads((OLD/'fixed_marker_sets.json').read_text())
GENES=MARKERS['L']+MARKERS['M']
SEED=20261107

def annotation():
    dest=OUT/'gencode35_complete_gene_lengths.csv'
    if dest.exists(): return pd.read_csv(dest).set_index('gene_id')
    exons={}; names={}
    with gzip.open(SRC/'gencode.v35.chr_patch_hapl_scaff.annotation.gtf.gz','rt') as f:
        for line in f:
            if line.startswith('#'):continue
            a=line.rstrip().split('\t')
            if a[2]!='exon':continue
            gene=re.search(r'gene_id "([^"]+)"',a[8]).group(1)
            name=re.search(r'gene_name "([^"]+)"',a[8]).group(1)
            names[gene]=name
            exons.setdefault(gene,[]).append((int(a[3]),int(a[4])))
    rows=[]
    for gene,intervals in exons.items():
        length=0; start=end=-1
        for lo,hi in sorted(intervals):
            if lo>end+1:
                if start>=0:length+=end-start+1
                start,end=lo,hi
            else:end=max(end,hi)
        length+=end-start+1
        rows.append((gene,names[gene],length))
    d=pd.DataFrame(rows,columns=['gene_id','gene_symbol','exon_union_length'])
    d.to_csv(dest,index=False)
    return d.set_index('gene_id')

def clinical():
    pdf=PdfReader(SRC/'GSE302495_supp1.pdf')
    rows=[]
    for page in [33,34]:
        for line in pdf.pages[page].extract_text().splitlines():
            m=re.match(r'(HCC\d{3}-\d{3})\s+(CR|PR|SD|PD)\s+(-?[\d.]+)\s+(Non-responder|Responder)\s+(Yes|No)\s+(Not evaluable|Yes|No|-)',line)
            if m:
                sid,recist,change,group,surgery,mpr=m.groups()
                rows.append(dict(patient_id=sid,RECIST=recist,tumor_change_pct=float(change),
                    study_group=group,surgery=surgery,MPR=mpr,source_pdf_page=page+1))
    d=pd.DataFrame(rows).set_index('patient_id')
    assert len(d)==43 and d.index.is_unique
    assert (d.study_group=='Responder').sum()==15
    assert (d.RECIST=='PR').sum()==9
    d.to_csv(OUT/'GSE302495_clinical_table_S7_all43.csv')
    return d

def sample_metadata():
    soft=(SRC/'GSE302495_family.soft').read_text(encoding='utf8')
    rows=[]
    for s in soft.split('^SAMPLE = ')[1:]:
        gsm=s.splitlines()[0]
        title=re.search(r'^!Sample_title = (.+)',s,re.M).group(1)
        stage=re.search(r'!Sample_characteristics_ch1 = Stage: (.+)',s).group(1)
        rows.append(dict(GSM=gsm,sample_id=title,stage=stage,
            patient_id='_'.join(title.split('_')[:2]).replace('_','-')))
    d=pd.DataFrame(rows).set_index('sample_id')
    assert len(d)==70
    d.to_csv(OUT/'GSE302495_sample_metadata_all70.csv')
    return d

def bootstrap_auc(x,y):
    rng=np.random.default_rng(SEED)
    pos=x[y==1];neg=x[y==0]; vals=[]
    for _ in range(10000):
        a=rng.choice(pos,len(pos),replace=True);b=rng.choice(neg,len(neg),replace=True)
        vals.append(((a[:,None]>b).sum()+.5*(a[:,None]==b).sum())/(len(a)*len(b)))
    return np.quantile(vals,[.025,.975])

def statistics(d):
    rows=[]
    for endpoint in ['RECIST_response','study_response']:
        y=d[endpoint].to_numpy(int)
        for axis in ['L','M','MLI']:
            x=d[axis].to_numpy(float);a=x[y==1];b=x[y==0]
            test=mannwhitneyu(a,b,alternative='two-sided',method='exact')
            auc=test.statistic/(len(a)*len(b));lo,hi=bootstrap_auc(x,y)
            model=sm.Logit(y,sm.add_constant(x)).fit(disp=False)
            ci=model.conf_int()[1]
            rows.append(dict(cohort='GSE302495',endpoint=endpoint,score=axis,n=len(y),n_response=int(y.sum()),
                mean_R=float(a.mean()),mean_NR=float(b.mean()),difference_R_minus_NR=float(a.mean()-b.mean()),
                auc_higher_score=auc,auc_CI_low=lo,auc_CI_high=hi,
                auc_expected_direction=1-auc if axis=='MLI' else auc,
                MW_two_sided_exact_P=test.pvalue,logistic_OR=np.exp(model.params[1]),
                OR_CI_low=np.exp(ci[0]),OR_CI_high=np.exp(ci[1]),logistic_Wald_P=model.pvalues[1]))
    out=pd.DataFrame(rows)
    out['BH_Q_within_endpoint']=out.groupby('endpoint')['MW_two_sided_exact_P'].transform(lambda x:multipletests(x,method='fdr_bh')[1])
    out.to_csv(OUT/'GSE302495_response_results.csv',index=False)
    cor=[]
    for axis in ['L','M','MLI']:
        r,p=spearmanr(d[axis],d.tumor_change_pct)
        cor.append(dict(score=axis,n=len(d),rho=r,P=p))
    cor=pd.DataFrame(cor);cor['BH_Q']=multipletests(cor.P,method='fdr_bh')[1]
    cor.to_csv(OUT/'GSE302495_tumor_size_correlations.csv',index=False)
    classes=[]
    for endpoint in ['RECIST_response','study_response']:
        for group,g in d.groupby('immune_class'):
            classes.append(dict(endpoint=endpoint,immune_class=group,n=len(g),responders=int(g[endpoint].sum()),response_rate=g[endpoint].mean()))
    pd.DataFrame(classes).to_csv(OUT/'GSE302495_four_classes.csv',index=False)
    # Small cells: permutation global Pearson statistic with fixed observed margins.
    cat=pd.Categorical(d.immune_class); codes=cat.codes; sizes=np.bincount(codes)
    perm=[];rng=np.random.default_rng(SEED)
    for endpoint in ['RECIST_response','study_response']:
        y=d[endpoint].to_numpy(int);n1=y.sum();expect=sizes*n1/len(y)
        def chi(z):
            obs=np.bincount(codes,weights=z,minlength=len(sizes))
            return np.sum((obs-expect)**2/expect+(obs-expect)**2/(sizes-expect))
        observed=chi(y); nperm=99999
        exceed=sum(chi(rng.permutation(y))>=observed-1e-12 for _ in range(nperm))
        perm.append(dict(endpoint=endpoint,P_global_permutation=(exceed+1)/(nperm+1),n_permutations=nperm,statistic=observed))
    pd.DataFrame(perm).to_csv(OUT/'GSE302495_four_classes_global.csv',index=False)
    return out

def main():
    ann=annotation(); clin=clinical();meta=sample_metadata()
    counts=pd.read_csv(SRC/'GSE302495_counts.txt.gz',sep='\t',index_col=0)
    assert counts.index.is_unique and counts.columns.is_unique
    assert np.isfinite(counts.to_numpy()).all() and (counts.to_numpy()>=0).all()
    assert set(counts.columns)==set(meta.index)
    pre=meta[meta.stage=='pre-treatment'].copy()
    assert len(pre)==38 and pre.patient_id.is_unique
    c=counts[pre.index]
    missing=c.index.difference(ann.index)
    assert len(missing)==0,missing.tolist()[:10]
    lengths=ann.loc[c.index,'exon_union_length']
    rate=c.div(lengths,axis=0)
    tpm=rate.div(rate.sum(axis=0),axis=1)*1e6
    assert np.allclose(tpm.sum(),1e6)
    symbols=ann.loc[c.index,'gene_symbol']
    coverage=[];marker={}
    for g in GENES:
        ids=symbols[symbols==g].index
        assert len(ids)==1,(g,ids.tolist())
        marker[g]=tpm.loc[ids[0]]
        coverage.append(dict(gene=g,gene_id=ids[0],length_bp=int(lengths.loc[ids[0]]),
            n_nonzero=int((c.loc[ids[0]]>0).sum()),n=38))
    pd.DataFrame(coverage).to_csv(OUT/'GSE302495_marker_coverage.csv',index=False)
    expression=pd.DataFrame(marker)
    expression.to_csv(OUT/'GSE302495_marker_TPM.csv')
    c.to_csv(OUT/'GSE302495_pretreatment_gene_counts.csv.gz')
    scores,audit=score_axes(np.log2(expression+1),MARKERS)
    (OUT/'GSE302495_scoring_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf8')
    d=pre.join(scores,validate='one_to_one').join(clin,on='patient_id',validate='one_to_one')
    assert d.RECIST.notna().all()
    d['RECIST_response']=d.RECIST.isin(['CR','PR']).astype(int)
    d['study_response']=(d.study_group=='Responder').astype(int)
    assert d.study_response.sum()==12
    d.to_csv(OUT/'GSE302495_patient_scores_and_outcomes.csv')
    out=statistics(d)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
    fig,axs=plt.subplots(1,3,figsize=(10.4,4.0))
    rng=np.random.default_rng(SEED)
    for ax,score in zip(axs,['L','M','MLI']):
        for label,col in [(0,'#909BA3'),(1,'#2F7889')]:
            vals=d.loc[d.RECIST_response==label,score]
            ax.scatter(label+rng.uniform(-.13,.13,len(vals)),vals,c=col,s=28,alpha=.85)
            ax.plot([label-.2,label+.2],[vals.median()]*2,c='black',lw=2)
        z=out[(out.endpoint=='RECIST_response')&(out.score==score)].iloc[0]
        ax.set_title(f'{score}: AUC {z.auc_higher_score:.2f}; P={z.MW_two_sided_exact_P:.3f}')
        ax.set_xticks([0,1],[f'SD/PD (n={(d.RECIST_response==0).sum()})',f'CR/PR (n={d.RECIST_response.sum()})'])
        ax.set_ylabel('Standardized score' if score!='MLI' else 'MLI (M − L)')
        ax.spines[['top','right']].set_visible(False)
    fig.suptitle('GSE302495: pretreatment tumors, nivolumab + ipilimumab',y=1.02)
    fig.tight_layout();fig.savefig(OUT/'GSE302495_response.png',dpi=220,bbox_inches='tight');fig.savefig(OUT/'GSE302495_response.svg',bbox_inches='tight')
    manifest=[]
    for path in [*SRC.glob('GSE302495*'),SRC/'gencode.v35.chr_patch_hapl_scaff.annotation.gtf.gz',OLD/'score_axes.py',OLD/'fixed_marker_sets.json',ROOT/'analysis_plan.md',Path(__file__)]:
        manifest.append(dict(path=str(path),bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    (ROOT/'analysis_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
    print(out.to_string(index=False));print('RECIST',d.RECIST.value_counts().to_dict());print('Four classes',d.immune_class.value_counts().to_dict())

if __name__=='__main__':main()
