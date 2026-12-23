# Immune gene expression and overall survival in hepatocellular carcinoma

**Higher lymphoid gene expression is associated with overall survival in hepatocellular carcinoma cohorts**

This repository accompanies the revised study. The primary analysis estimates the association between lymphoid expression and overall survival. It also examines myeloid expression, recurrence definitions, macrophage-associated gene expression, and the performance of models fitted in TCGA.

[Zenodo version 2.0.0](https://doi.org/10.5281/zenodo.25549347) · [Original version 1.0.0](https://doi.org/10.5281/zenodo.23551489) · [Figure and table map](MAP.md) · [Reanalysis instructions](REPRODUCE.md)

## Start with the aggregate results

Run these commands from the repository root using Python 3.13.5. The first command uses only the standard library. It checks the release files, recalculates selected summary statistics and checks the high-level dimensions of the workbooks.

```sh
python verify.py
python -m pip install -r environment/requirements.lock
python prepare.py
python figures/figure2.py
python figures/figure4.py
python figures/supplement.py
```

`prepare.py` verifies and unpacks the two public version 1 archives. For offline use, place the original two ZIP files from either Zenodo version in `downloads/` before running it. The figure scripts write to `output/`. The figure scripts use Arial. Font substitution or different rendering libraries may affect layout.

Figures 2 and 4 can be rebuilt with these archives and the included source tables. Figures S9, S10 and S12 use aggregate exports. Figure S11 also needs count summaries derived from the public single-cell matrices. See [Reanalysis instructions](REPRODUCE.md) for that step. The rendered figures are available in the Zenodo figure archive.

## What the release contains

- `analysis/` contains statistical and data-processing scripts from both rounds of revision. The first-release processing and plotting scripts are preserved in the original code ZIP and recovered by `prepare.py`.
- `figures/` contains the portable plotting entry points. Use them for the revised panels.
- `sources/` includes aggregate figure inputs, six extracted sheets from Tables S4 and S5, marker definitions and the original run checksums.
- `tables/` contains the complete supplementary workbooks S10–S12, including their guides.
- `environment/` contains the pinned revision environment and the key analysis package versions. Versions for the exploratory response analysis are recorded separately.
- `CHECKSUMS.sha256` covers the release files. The Zenodo entry identifies the Git commit and the versioned code archive.

Each cohort uses the same marker definitions. L and M are standardized within each cohort, and MLI is the difference z(M) − z(L). Survival models report effects per standard deviation of L or M and per unit of MLI. The fixed-coefficient analyses and refitted cross-validation estimates answer different questions. The latter retain the original cohort scaling and class thresholds.

## Attribution and reuse

The creators of this archive are Xinhao Li, Xuanlin Meng, Ruoyu Jiang, Jiaping Yang, Jinqian Li, Fangyu Cao, Huchen Qin, Yijie Xiao, Mingjuan Sun and Lianghua Wang.

Cite the version-specific DOI for the files used. The authors' contributions to this archive follow the [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/) of the Zenodo record. Source studies, databases, marker sets and third-party software retain their respective terms. Obtain primary expression matrices and clinical records from their original repositories. The repository does not distribute data access credentials or new individual clinical records.
