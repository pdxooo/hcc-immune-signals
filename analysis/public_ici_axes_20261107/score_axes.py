"""Frozen L/M/MLI scoring only; no treatment outcome analysis has been run.

Input is samples x HGNC gene symbols on a documented log2 expression scale.
For TPM, preprocessing must explicitly use log2(TPM+1), not log2(raw counts+1).
The reference cohort is supplied before restricting by clinical endpoint.
"""
import numpy as np
import pandas as pd


def score_axes(expression, marker_sets):
    if not expression.index.is_unique or not expression.columns.is_unique:
        raise ValueError('Sample identifiers and gene symbols must be unique.')
    output = pd.DataFrame(index=expression.index)
    audit = []
    for axis in ('L', 'M'):
        members = marker_sets[axis]
        available = [g for g in members if g in expression.columns]
        missing = [g for g in members if g not in expression.columns]
        # Full coverage is required for this new RNA-seq analysis. Missing genes
        # require a documented review, not silent substitution or zero filling.
        if missing:
            raise ValueError(f'{axis}: missing frozen markers: {missing}')
        values = expression[available].astype(float)
        if not np.isfinite(values.to_numpy()).all():
            raise ValueError(f'{axis}: non-finite expression values')
        raw = values.mean(axis=1)
        sd = raw.std(ddof=0)
        if not sd > 0:
            raise ValueError(f'{axis}: zero-variance axis')
        output[axis + '_raw'] = raw
        output[axis] = (raw - raw.mean()) / sd
        audit.append(dict(axis=axis, markers=available, n=len(raw),
                          mean=float(raw.mean()), sd_ddof0=float(sd),
                          median=float(raw.median()),
                          constant_genes=values.columns[values.std(ddof=0) == 0].tolist()))
    output['MLI'] = output.M - output.L
    high_l = output.L_raw >= output.L_raw.median()
    high_m = output.M_raw >= output.M_raw.median()
    output['immune_class'] = np.select(
        [high_l & ~high_m, high_m & ~high_l, high_l & high_m],
        ['Lymphoid-dominant', 'Myeloid-dominant', 'Immune-high'],
        default='Immune-low')
    output.index.name = 'sample_id'
    return output, audit
