# From public cohorts to figures and tables

The numbering in the original code predates the revised manuscript. In the original code archive, scripts are under `scripts/`. The original supporting data archive contains the panel tables under `Data_S1/figure_source_data/` and intermediate outputs under `Data_S2/results/`. The original archive name includes the numbers 11 or 12. They are separate from the current Tables S11 and S12.

| Item | Source data | Computation and display |
| --- | --- | --- |
| Figure 1 | TCGA-LIHC, GSE14520, GSE76427, CHCC-HBV | Original Figure 1, immune_axes and fig1_architecture.py. The conditional test in panel E is in revision/fig1e_conditional_test.py in the version 1 code. |
| Figure 2 | Overall survival and recurrence in the four cohorts | Original Figure 5 provided the starting point. Use figures/figure2.py with the three external survival tables in the original archive and sources/figure2.json plus endpoint_models.csv. Panels A–C show Kaplan–Meier curves. D uses RMST, E uses the OS meta-analysis, F uses three event definitions in GSE14520, G uses landmark windows and H uses paired model contrasts. See Tables S5, S10 and S12. |
| Figure 3 | Bulk transcriptomes, TCGA-LIHC driver and pathway data | Original Figure 2, fig2_module.py, myeloid_module and tcga_extras. The common macrophage module carries the historical TAM label in the original inputs. |
| Figure 4 | GSE149614 and GSE151530 | Original Figure 6. Use figures/figure4.py with scrna and scrna_extras. It checks the aggregate data for panels D, E, G and H. The H data contain 25 records and ten pairs after filtering. The archived LIANA output retains pairs meeting both rank filters. The unfiltered total from the 500-permutation run is unavailable. |
| Figure 5 | Four bulk cohorts | Original Figure 7, fig7_translational.py and translational. Panels B and H use the original composite. The gene exclusions are reported in Table S12, Omit genes. |
| Figures S1–S6 | Cohort and marker coverage, survival definitions, drivers, cell states and interactions | Same numbers in the original supplement. Use figS_all.py and the source tables indexed by panel. |
| Figure S7 | TCGA survival and model evaluation | Original Figure 4 and fig4_prognosis.py. |
| Figure S8 | TCGA genomics and pathway associations | Original Figure 3 and fig3_genomics.py. |
| Figure S9 | Patient flow for adjusted OS | figures/supplement.py uses Followup.csv, years = 3, from Table S12. Counts refer to the baseline analysis set. |
| Figure S10 | External decision curves | figures/supplement.py uses Benefit.csv. Table S12 also provides paired changes and intervals. |
| Figure S11 | Two single-cell atlases | Biology_MLI_20261212/code/extract.py and patient.py build count summaries and correlations. figures/supplement.py checks the correlations against sources/single_cell.csv. Table S11 provides the composition results. |
| Figure S12 | TCGA resampling and cross-platform coexpression | revision/code/stability.py. figures/supplement.py uses Inclusion.csv and Coexpression.csv. |
| Tables S1–S9 | Cohorts, modules, models, genomics, cell states and interactions | Original table-generation scripts and workbooks accompanying the paper. The six summary inputs required by the additional analyses are included as S4-1, S4-4, S5-1, S5-3, S5-4 and S5-5 in sources. |
| Table S10 | Survival endpoints, model coefficients, missing stage and external performance | Phase1 and Additional scripts. The ReadMe sheet defines the outcomes, model settings and worksheet labels. |
| Table S11 | Marker specificity, module membership, patient-level comparisons and exploratory response | Phase1, Additional, MLI and exploratory response scripts. The ReadMe sheet identifies the comparisons and statistical units. |
| Table S12 | Follow-up, uncertainty, overlap, expression contrasts and stability | revision/code/validate.py, context.py, stability.py and extras.py. The Contents sheet identifies all 24 data and provenance sheets. |

The clinical cohorts use UCSC Xena, GDC, cBioPortal, GEO, NODE accession OEP000321 and the open tier of ICGC release 28 for LIRI-JP. Details of cohort assembly, matched records, end points, mapping and source references are in the corresponding Methods and Supplementary Methods S1–S3.
