"""Exploratory response associations, frozen 14-gene axes; no manuscript writes."""
from pathlib import Path
import hashlib
import itertools
import json
import math
import platform
import sys
import importlib.metadata

import numpy as np
import pandas as pd
from scipy.stats import rankdata, mannwhitneyu
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from score_axes import score_axes

ROOT = Path(__file__).resolve().parent
SRC = ROOT / 'sources'
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
OLD = ROOT.parent / 'supervisor_three_checks_20261021'
MARKERS = json.loads((ROOT / 'fixed_marker_sets.json').read_text())
GENES = MARKERS['L'] + MARKERS['M']
SEED = 20261107
manifest = []
coverage = []
audits = {}


def record(path, purpose):
    manifest.append(dict(path=str(path), purpose=purpose, bytes=path.stat().st_size,
                         sha256=hashlib.sha256(path.read_bytes()).hexdigest()))


def select_markers(frame, cohort):
    # Do not resolve ambiguous marker mappings using their outcome association.
    for gene in GENES:
        n = int((frame.index == gene).sum())
        coverage.append(dict(cohort=cohort, gene=gene, matched_rows=n))
        assert n == 1, (cohort, gene, n)
    f = frame.loc[GENES].astype(float).T
    assert f.index.is_unique and f.columns.is_unique
    assert np.isfinite(f.to_numpy()).all() and (f.to_numpy() >= 0).all()
    return f


def build_279750():
    meta = pd.read_csv(OLD / 'GSE279750_sample_metadata_checked.csv')
    print('GSE279750 metadata columns:', meta.columns.tolist(), flush=True)
    columns, rows = {}, []
    for path in sorted((OLD / 'sources').glob('GSM85796*.xlsx')):
        gsm, specimen = path.stem.split('_', 1)
        raw = pd.read_excel(path, usecols=[0, 1]).set_index('gene_id')
        columns[gsm] = select_markers(raw, 'GSE279750').iloc[0]
        # Label is explicitly supplied by GEO, independently checked below.
        response = 'NR' if specimen.startswith('NR') else 'R'
        rows.append(dict(sample_id=gsm, patient=specimen.removesuffix('.R'),
                         response=response, response_detail='GEO author-defined ' + response,
                         timing='Not resolved from retrieved metadata',
                         regimen='Anti-PD-L1 therapy; full regimen not resolved',
                         label_source='GEO sample title and checked metadata'))
        record(path, 'GSE279750 author-supplied FPKM')
    assert len(columns) == 10
    # Cross-check source titles rather than relying solely on file names.
    soft = (OLD / 'sources' / 'GSE279750_family.soft').read_text(encoding='utf8')
    for row in rows:
        section = soft.split('^SAMPLE = ' + row['sample_id'])[1].split('^SAMPLE = ')[0]
        title = next(x.split(' = ', 1)[1] for x in section.splitlines() if x.startswith('!Sample_title ='))
        expected = 'NR' if ('non' in title.lower() or title.startswith('NR')) else 'R'
        assert expected == row['response'], (title, row)
        row['source_title'] = title
    record(OLD / 'sources' / 'GSE279750_family.soft', 'GSE279750 sample identities and units')
    return pd.DataFrame(columns).T, pd.DataFrame(rows).set_index('sample_id')


def build_202069():
    path = SRC / 'GSE202069_gene_tpm_expression.txt.gz'
    whole = pd.read_csv(path, sep='\t', index_col=0)
    clinical = pd.read_excel(SRC / 'HEP_H916_download', sheet_name='Table S1', header=1)
    clinical = clinical[clinical['PD1.therapy'] == 'Yes'].copy()
    assert len(clinical) == 17 and clinical.Label.is_unique
    assert clinical['RECIST.Response'].value_counts().to_dict() == {'Non-responders': 9, 'Responders': 8}
    meta = pd.DataFrame(json.loads((SRC / 'GSE202069_sample_metadata.json').read_text()))
    included = meta[meta.title.isin(clinical.Label)].copy()
    assert len(included) == 17 and included.title.is_unique
    assert set(included.tissue.str.lower()) == {'tumor'}
    assert set(included['treatment']) == {'PD1'}
    clin = clinical.set_index('Label').loc[included.title].copy()
    clin.index = included.GSM.to_list()
    clin.index.name = 'sample_id'
    clin.to_csv(OUT / 'GSE202069_source_clinical_17.csv')
    expression = select_markers(whole[included.title], 'GSE202069')
    expression.index = included.GSM.to_list()
    rows = pd.DataFrame(dict(sample_id=included.GSM.to_list(), patient=included.title.to_list(),
        response=clin['RECIST.Response'].map({'Responders':'R','Non-responders':'NR'}).to_list(),
        response_detail=clin['RECIST.Response'].to_list(),
        timing='Biopsy/resection; timing relative to anti-PD-1 not explicitly resolved',
        regimen='Camrelizumab; concomitant therapies not fully resolved',
        label_source='Original Hepatology Supplementary Table S1; RECIST 1.1 R=CR/PR, NR=SD/PD'))
    record(path, 'GSE202069 TPM')
    record(SRC / 'HEP_H916_download', 'Original clinical table S1 (xlsx)')
    record(SRC / 'HEP_H917_download', 'Original supplementary methods (pdf)')
    return expression, rows.set_index('sample_id')


def build_235863():
    path = SRC / 'GSE235863_bulk_rna_seq_tpm.txt.gz'
    whole = pd.read_csv(path, sep='\t').set_index('geneName').drop(columns='geneID')
    meta = pd.DataFrame(json.loads((SRC / 'GSE235863_sample_metadata.json').read_text()))
    meta = meta[meta['library type'] == 'Bulk RNA-seq'].copy()
    assert len(meta) == 15 and meta.patient.is_unique
    assert set(meta.patient) == set(whole.columns)
    assert meta.title.str.lower().str.contains('post-treatment', regex=False).all()
    assert set(meta.tissue) == {'liver tumor'}
    expression = select_markers(whole[meta.patient], 'GSE235863')
    expression.index = meta.GSM.to_list()
    details = meta.response.to_list()
    rows = pd.DataFrame(dict(sample_id=meta.GSM.to_list(), patient=meta.patient.to_list(),
        response=[{'SD':'NR','PD':'NR','PR':'R','CR':'R'}[d.split(',')[0].strip()] for d in details],
        response_detail=details, timing='Post-treatment tumor (explicit GEO sample title)',
        regimen=meta.treatment.to_list(), source_title=meta.title.to_list(),
        label_source='GEO bulk sample characteristics: CR/PR=R; SD/PD=NR'))
    assert rows.response.value_counts().to_dict() == {'R':11,'NR':4}
    record(path, 'GSE235863 TPM; post-treatment bulk only')
    return expression, rows.set_index('sample_id')


def auc_value(r, nr):
    differences = r[:, None] - nr[None, :]
    return float(((differences > 0) + .5 * (differences == 0)).mean())


def response_stats(values, labels, rng):
    values = np.asarray(values, dtype=float)
    positive = np.asarray(labels) == 'R'
    r, nr = values[positive], values[~positive]
    n1, n0 = len(r), len(nr)
    auc = auc_value(r, nr)
    ranks = rankdata(values, method='average')
    rank_origin = n1 * (n1 + 1) / 2
    null_u = np.array([ranks[list(c)].sum() - rank_origin
                       for c in itertools.combinations(range(len(values)), n1)])
    assert len(null_u) == math.comb(len(values), n1)
    null_auc = null_u / (n1 * n0)
    p = float(np.mean(np.abs(null_auc - .5) >= abs(auc - .5) - 1e-12))
    # Independent exact Mann-Whitney cross-check when there are no tied ranks.
    if len(np.unique(values)) == len(values):
        expected = mannwhitneyu(r, nr, alternative='two-sided', method='exact').pvalue
        assert np.isclose(p, expected, atol=1e-12), (p, expected)
    assert np.isclose(auc + auc_value(nr, r), 1)
    rb = r[rng.integers(0, n1, size=(5000, n1))]
    nb = nr[rng.integers(0, n0, size=(5000, n0))]
    diff = rb[:, :, None] - nb[:, None, :]
    boot = ((diff > 0) + .5 * (diff == 0)).mean(axis=(1, 2))
    ci = np.quantile(boot, [.025, .975])
    mean_diff = rb.mean(axis=1) - nb.mean(axis=1)
    md_ci = np.quantile(mean_diff, [.025, .975])
    return dict(n=n1+n0, responders=n1, nonresponders=n0,
        auc_higher_in_R=auc, auc_ci_low=ci[0], auc_ci_high=ci[1],
        mean_R=float(r.mean()), mean_NR=float(nr.mean()),
        mean_R_minus_NR=float(r.mean()-nr.mean()),
        difference_ci_low=md_ci[0], difference_ci_high=md_ci[1],
        p_exact_two_sided=p, permutations=len(null_u),
        bootstrap_replicates=5000, tied_scores=len(values)-len(np.unique(values)))


def main():
    all_scores, tests = [], []
    rng = np.random.default_rng(SEED)
    for cohort, builder in [('GSE279750',build_279750), ('GSE202069',build_202069),
                             ('GSE235863',build_235863)]:
        expression, labels = builder()
        assert expression.index.tolist() == labels.index.tolist()
        assert labels.patient.is_unique and labels.response.notna().all()
        expression.index.name = 'sample_id'
        expression.to_csv(OUT / f'{cohort}_14genes_abundance.csv')
        log_expression = np.log2(expression + 1)
        log_expression.to_csv(OUT / f'{cohort}_14genes_log2.csv')
        scores, audit = score_axes(log_expression, MARKERS)
        for axis in ['L','M']:
            assert abs(scores[axis].mean()) < 1e-12
            assert abs(scores[axis].std(ddof=0)-1) < 1e-12
        assert np.allclose(scores.MLI, scores.M - scores.L)
        combined = labels.join(scores)
        combined.insert(0, 'cohort', cohort)
        combined.to_csv(OUT / f'{cohort}_patient_scores.csv')
        all_scores.append(combined.reset_index())
        audits[cohort] = audit
        for axis in ['L','M','MLI']:
            result = response_stats(scores[axis], labels.response, rng)
            result.update(cohort=cohort, score=axis)
            tests.append(result)
        print(cohort, len(scores), 'patients completed', flush=True)
    results = pd.DataFrame(tests)
    results['q_BH_all9'] = multipletests(results.p_exact_two_sided, method='fdr_bh')[1]
    results.to_csv(OUT / 'response_associations_all9.csv', index=False)
    combined = pd.concat(all_scores, ignore_index=True)
    combined.to_csv(OUT / 'all_patient_scores.csv', index=False)
    pd.DataFrame(coverage).to_csv(OUT / 'marker_coverage.csv', index=False)
    (OUT / 'scoring_audit.json').write_text(json.dumps(audits, indent=2), encoding='utf8')
    (OUT / 'input_files_sha256.json').write_text(json.dumps(manifest, indent=2), encoding='utf8')
    versions = {name:importlib.metadata.version(name) for name in
                ['pandas','numpy','scipy','statsmodels','matplotlib','openpyxl']}
    versions.update(python=sys.version, platform=platform.platform(), seed=SEED)
    (OUT / 'environment.json').write_text(json.dumps(versions, indent=2), encoding='utf8')
    make_plots(combined, results)
    print(results[['cohort','score','auc_higher_in_R','auc_ci_low','auc_ci_high',
                   'mean_R_minus_NR','p_exact_two_sided','q_BH_all9']].to_string(index=False))


def make_plots(data, results):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
        'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig, axes = plt.subplots(3,3,figsize=(11,10), layout='constrained')
    rng = np.random.default_rng(SEED+1)
    cohorts = ['GSE279750','GSE202069','GSE235863']
    for row, cohort in enumerate(cohorts):
        subset = data[data.cohort==cohort]
        for col, score in enumerate(['L','M','MLI']):
            ax=axes[row,col]
            for pos,(label,color) in enumerate([('NR','#727B89'),('R','#238B8E')]):
                y=subset.loc[subset.response==label,score].to_numpy()
                ax.scatter(pos+rng.uniform(-.11,.11,len(y)),y,c=color,s=38,alpha=.9)
                ax.plot([pos-.18,pos+.18],[y.mean()]*2,color=color,lw=2.5)
            t=results[(results.cohort==cohort)&(results.score==score)].iloc[0]
            ax.set_xticks([0,1],[f'NR (n={t.nonresponders})',f'R (n={t.responders})'])
            ax.set_xlim(-.5,1.5)
            ax.axhline(0,color='#cccccc',lw=.7,zorder=0)
            ax.set_title(f'{score} | AUC={t.auc_higher_in_R:.2f}\np={t.p_exact_two_sided:.3f}; q={t.q_BH_all9:.3f}')
            if col==0:
                label='Post-treatment' if cohort=='GSE235863' else 'Sampling time unresolved'
                ax.set_ylabel(f'{cohort}\n{label}\nScore')
    fig.suptitle('Fixed L / M / MLI: response associations in public HCC cohorts\n'
                 'Dots: patients; bars: means. AUC > 0.5 means higher scores in responders.',fontsize=12)
    fig.savefig(OUT/'response_scores.png',dpi=200)
    fig.savefig(OUT/'response_scores.pdf')
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    colors={'L':'#238B8E','M':'#C38938','MLI':'#7567A5'}
    for i,r in results.reset_index(drop=True).iterrows():
        ax.errorbar(r.auc_higher_in_R,8-i,
            xerr=[[r.auc_higher_in_R-r.auc_ci_low],[r.auc_ci_high-r.auc_higher_in_R]],
            fmt='o',color=colors[r.score],capsize=3)
    ax.set_yticks(range(8,-1,-1),[f'{r.cohort}  {r.score}' for r in results.itertuples()])
    ax.set_xlim(0,1); ax.axvline(.5,color='#777777',ls='--',lw=1)
    ax.set_xlabel('AUC: higher score in responders (bootstrap 95% interval)')
    ax.set_title('Exploratory associations; no treatment-benefit comparator\nGSE235863: post-treatment tissue')
    fig.savefig(OUT/'auc_forest.png',dpi=200);fig.savefig(OUT/'auc_forest.pdf')
    plt.close(fig)


if __name__=='__main__':
    main()
