# CovaMSA

*CovaMSA: Complementing abundance-based metabolite set analysis with phenotype-associated covariance patterns*

Covariance-aware metabolite set analysis (CovaMSA) tests whether metabolite variability and covariation differ between two groups within a predefined set. It prioritizes members by the relative decrease in squared Bures distance when each metabolite is omitted. This repository provides the [CovaMSA reference implementation](code/covamsa_reference.py), Global Test, ORA and prepared inputs for three clinical cohorts. The [permutation simulations](#reproduce-figure-s2-and-tables-s14-and-s15) reproduce Figure S2 and Tables S14 and S15.

## Reproduce Tables S10, S12 and S13

Run these commands from the repository root with Python 3.10 or later. All three analyses use bundled data and run without R or the supplementary workbook.

```bash
python -m pip install -r requirements.txt
python run_analysis.py --table-s10
python run_analysis.py --table-s12
python run_analysis.py --table-s13
```

The three analyses write seven CSV files to `results/`. Add `--output DIR` to each analysis command to use a different directory. Tables S12 and S13 use the [archived Table S3 results](reference/cohort_pathway_tests.csv) for selection. The reader maps the original covariance columns to `CovaMSA_distance`, `CovaMSA_p` and `CovaMSA_q` in memory, leaving the archive unchanged.

**Numerical precision.** On macOS (Apple silicon, Python 3.12), NumPy 1.26.4 and SciPy 1.13.1 reproduced all three tables at the displayed precision and matched the stored values in Table S13 exactly. For Tables S10 and S12, NumPy 2.3.5 also matched the stored values before rounding. These two analyses require only NumPy. Numerical libraries can affect the last digits of distances and member scores.

Run `python -m unittest discover -s tests -v` to rerun all three analyses in temporary directories and check the permutation calculations, member rankings and reported results.

## Reproduce Table S10

Run `python run_analysis.py --table-s10` to reproduce the T2DM analysis in Material S5. The command writes all 40 sets and both permutation counts to `results/Table_S10.csv` in worksheet order. For a quick check, `python run_analysis.py --table-s10 --permutations 999` writes only the first ten columns to `results/Table_S10_999.csv`. The ordinary `--cohort T2DM` command below uses a different randomization scheme.

The [Table S10 calculation](code/table_s10.py) applies CovaMSA to natural log abundances and to pooled z-scores of those log abundances. It merges duplicate records on the log scale and computes each compound's pooled mean and sample SD across all 300 participants. Both scales use reciprocal degrees from the full 40-set family and a ridge of 0.0001.

Keep the input sample order within each group. Sets in ascending KEGG ID order receive NumPy PCG64 seeds 0–39. For each set, the program stacks 100 cases above 200 controls, permutes the 300 row indices and assigns the first 100 to the case group. Both scales use the same assignments. The first 999 draws of the 99,999-draw sequence give the primary result. The permutation p value is (1 + number of distances at least as large as observed) / (1 + number of draws). BH adjustment is applied separately across 40 sets for each scale and permutation count. Classification uses unrounded q values.

| Permutations | Both scales significant | Log only | Pooled z only | Neither | Different status between scales |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 999 | 25 | 6 | 4 | 5 | 10 |
| 99,999 | 25 | 6 | 3 | 6 | 9 |

Only histidine metabolism (hsa00340) changes classification between runs. Its pooled-z q increases from 0.0814 to 0.10319. The CSV preserves the unrounded squared distances and extended q values. Display squared distances to four decimals and extended p and q values to five decimals to match the workbook. Last digits of distances may vary across numerical libraries.

Run `python -m unittest discover -s tests -p "test_table_s10.py" -v` to compare batched permutation scores with the reference calculation, check the archived log-scale results and verify both permutation counts.

## Reproduce Table S12

Run `python run_analysis.py --table-s12` without `--cohort`, `--seed` or `--permutations`. The [Table S12 calculation](code/table_s12.py) selects the 36 set–contrast combinations with BH q < 0.10 for both Global Test and CovaMSA from the [archived Table S3 results](reference/cohort_pathway_tests.csv). It recomputes member rankings from the cohort data for the same 36 comparisons in both analyses, without rerunning permutations.

| Analysis | Global Test input | CovaMSA input | Comparisons with different leading members |
| --- | --- | --- | ---: |
| Primary | Pooled z-scores of log abundances for CRC and METH and of reported concentrations for T2DM | Log abundances weighted by reciprocal degree across all tested sets in the cohort | 21/36 (58.3%) |
| Standardized | Pooled z-scores of log abundances | The same z-scores with all weights set to one | 23/36 (63.9%) |

For each comparison, the program computes z-scores using the mean and sample SD across both groups. Global Test ranks members by their share of the score numerator. CovaMSA ranks them by the relative decrease in squared Bures distance when each member is omitted, keeping the remaining weights and the ridge of 0.0001 fixed. Only the score shares must sum to 100%.

Of the 21 comparisons in which the methods ranked different members first in the primary analysis, 18 also had different leading members in the standardized analysis.

The command writes three files to `results/`. Use `--output DIR` to change the destination.

| File | Contents |
| --- | --- |
| `Table_S12.csv` | Leading members and scores for all 36 comparisons under both settings |
| `Table_S12_summary.csv` | Counts and fractions of comparisons with different leading members (row 39) |
| `Table_S12_BCAA.csv` | Scores, ranks and CovaMSA weights for all seven members of the T2DM branched-chain amino acid degradation set (`hsa00280`) |

The CSVs retain unrounded values. Display score shares, distance reductions and summary fractions as percentages with one decimal place to match Table S12.

Run `python -m unittest discover -s tests -p "test_table_s12.py" -v` to check Table S12 in a temporary directory.

## Reproduce Table S13

Run `python run_analysis.py --table-s13` without `--seed` or `--permutations`. The [CRC sensitivity analysis](code/table_s13.py) uses NumPy and SciPy. One run produces all three panels in worksheet order, with one column per reported value.

| File | Rows | Contents |
| --- | ---: | --- |
| `results/Table_S13_A.csv` | 4 | Archived Table S3 CovaMSA q values, fresh q values and significance after exclusion at 99,999 permutations |
| `results/Table_S13_B.csv` | 8 | Leading members, Global Test score shares and CovaMSA distance reductions for both samples |
| `results/Table_S13_C.csv` | 252 | All 42 sets for C/H, P/H and C/P, with Full and Unique ID on adjacent rows |

**Sample selection.** Full uses all 234 records in [CRC.csv](data/CRC.csv) (66 C, 92 H, 76 P). Unique ID excludes both records for each of ten repeated patient IDs, leaving 214 records (62 C, 76 H, 76 P). The code stores only the 20 excluded row positions in `REPEATED_ID_ROWS`. It checks the bundled CSV checksum after normalizing line endings to protect the row order.

To audit the exclusions, open `CRC raw data for SUR analysis_ updated with patient ID.xlsx` in the [ST000284 archive](https://www.metabolomicsworkbench.org/studydownload/ST000284.zip). Count occurrences of each patient ID in column B of Sheet1. Number data rows from 1, excluding the header, and select every row whose ID occurs twice.

**Analysis.** The [Table S3 archive](reference/cohort_pathway_tests.csv) fixes the four CRC comparisons with CovaMSA q < 0.10 for panels A and B and supplies the first q column of A. All other results are computed from the measurements. Panel B recomputes the Table S12 member scores separately for each sample, even when a comparison loses significance. The standardized CovaMSA ranking uses pooled log z-scores and equal weights. The jointly annotated feature `C01089` is reported as Malonic acid/3HBA.

Both samples use the same 42 sets, without clinical covariate adjustment. ORA applies two-sided Welch tests to all 113 log features, screens at BH q < 0.05 and uses one-sided Fisher tests with a background of 94 mapped compounds.

For each sample and contrast, NumPy PCG64 restarts at seed 20261119 and permutes group labels in source row order. Global Test on pooled log z-scores and CovaMSA on inverse-degree-weighted logs (ridge 0.0001) share each draw across all sets. The first 999 and 9,999 draws of the 99,999-draw run give the shorter results. Permutation p values use (1 + exceedances) / (1 + draws). BH adjustment is separate for each method, sample, contrast and permutation count. The fresh 999-draw results can differ from the archived Table S3 values.

**Check the output.** At each permutation count, four CovaMSA comparisons pass q < 0.10 in Full and three in Unique ID. At 99,999 draws, C/P glutathione metabolism (`map00480`) changes from q = 0.01911 to 0.13083. In panel B, the standardized CovaMSA leader for C/H butanoate metabolism (`map00650`) changes from acetoacetic acid to gamma-aminobutyric acid.

The CSVs preserve unrounded calculations. To match Table S13, display archived q values to four decimals, fresh p and q values to five, squared distances to eight, and panel B fractions as percentages with one decimal place.

Run `python -m unittest discover -s tests -p "test_table_s13.py" -v` to check the calculations and regenerate all three panels in a temporary directory.

## Reproduce Figure S2 and Tables S14 and S15

Run from the repository root with Python 3.10 or later. The [simulator](code/permutation_simulations.py) generates all new data locally. It needs no cohort files, R installation, supplementary workbook or previous simulation outputs.

```bash
python -m pip install -r requirements.txt
python run_analysis.py --calibration --workers 4 --cache-dir .run-calibration
```

The combined run shares simulations between the two tables and plots Figure S2 from the same 14 rows used for Table S14A. It generates 165,000 independent datasets with 1,999 label permutations each. The default is up to four worker processes. With six workers on the test Mac, the full simulation took about 16 minutes. Runtime depends on hardware and numerical libraries. The optional cache saves blocks of 50 datasets. Repeat the command to resume, or omit `--cache-dir` to compute from scratch. A change to the simulator or NumPy version starts a new cache.

| Single command option | Output in `results/` | Workbook range including column headers |
| --- | --- | --- |
| `--figure-s2` | `FigureS2.pdf` (editable vector graphics and text) | S14A, columns A–B, E–H and J |
| `--table-s14` | `Table_S14A.csv` with 14 rows | Table S14, A4:L18 |
| | `Table_S14B.csv` with 16 rows | Table S14, A22:L38 |
| `--table-s15` | `Table_S15A.csv` with 16 rows | Table S15, A5:N21 |
| | `Table_S15B.csv` with 32 rows | Table S15, A24:N56 |
| | `Table_S15C.csv` with 22 rows | Table S15, A61:N83 |

Replace `--calibration` with one of the options above to run a subset. Use `--output DIR` for a different destination. Omit `--cohort`, `--seed` and `--permutations` for these fixed designs. The CSVs follow worksheet order. Rates, interval limits on rates and the relative change in S14A column K are proportions (e.g., 0.0514 means 5.14%). Differences marked `pp` are percentage points. The [plot](code/figure_s2.py) uses ReportLab with Arial when available and falls back to Liberation Sans or Helvetica.

**Simulation design.** The six metabolites have unit weights. Each group covariance uses the sample denominator and a diagonal ridge of 0.0001. The statistic is the squared Bures distance. The original procedure permutes intact profiles. The sensitivity analysis also subtracts each original group's mean before relabeling. Both procedures recompute covariances within reassigned groups. A replicate rejects when (1 + exceedances) / 2,000 < 0.05, i.e., at most 98 permutations equal or exceed the observed statistic. Group centering gives identical residuals across paired shifts and is used only for this comparison. Under equal covariance, a mean shift can still violate exchangeability and change the permutation distribution.

| PCG64 seed | Data and use |
| --- | --- |
| 20270102 | S14A and Figure S2. For each of 60/60 and 100/200 cases/controls, 5,000 samples share observations and label assignments across seven shifts from 0 to 2 SD. |
| 20270103 | First Gaussian check at 0 and 0.8 SD, 20,000 samples per design. These null samples also calibrate matched Gaussian power. |
| 20270104 | Second Gaussian check, 10,000 per design, plus the additional sizes, variance and correlation alternatives, heavy-tailed, skewed and mixed distributions in S15. |
| 20270105 | S15B. Each of 2,000 paired bootstrap draws resamples null and alternative datasets separately and re-estimates the matched thresholds. |
| 20270106 | S15C. Independent repeat of the right-skewed null with 5,000 samples per design. |

Seeds, condition indices, replicate indices and separate streams for data and permutations fix the draws independently of worker count. The [table code](code/table_s14_s15.py) averages the within-replicate permutation 95th percentiles for Figure S2B. S14B uses four historical counts from Table S2 cells D3, D4, D8 and D9 (97, 55, 90 and 55 out of 2,000). Their original seed is unavailable. The code stores these inputs in `S2_REFERENCE` and recalculates their rates, Wilson intervals and comparisons. S15A pools only the two independent checks for each main design.

For matched power, the code assigns fractional weight to ties at the boundary to achieve 5% rejection in independent null samples (20,000 Gaussian or 5,000 non-Gaussian). In S15B, for 60/60, a 0.8 SD shift and a 50% correlation weight, original and centered power are 35.70% and 49.43%. Matching the false-positive rates gives 48.38% and 49.13%, a difference of 0.75 pp (95% paired bootstrap interval −0.30 to 1.63 pp).

**Verify the results.** With Python 3.12, NumPy 2.3.5 and ReportLab 4.4.10 on macOS, the five CSVs matched the workbook to within 6 × 10⁻¹⁵ and the vector drawing matched Figure S2 with Arial. The first command runs short tests against the reference implementation. If you have the supplementary workbook, the second command checks all 100 rows and five headers (1,406 cells) after computation. It checks text exactly and numbers to an absolute tolerance of 1e-10, reporting the first differing cell. Adjust the read-only workbook path as needed.

```bash
python -m unittest discover -s tests -p "test_calibration.py" -v
python run_analysis.py --calibration --cache-dir .run-calibration --check-workbook ../ACA/Supporting_Tables.xlsx
```

## Run the cohort analyses

Use Python 3.10 or later and R 4.0 or later. The analysis uses NumPy and base R. OpenPyXL is used by the workbook preparation script.

```bash
python -m pip install -r requirements.txt
python run_analysis.py --permutations 49
python run_analysis.py --permutations 999 --output results
```

The 49-permutation run is a quick check. Use `--cohort CRC`, `--cohort METH`, or `--cohort T2DM` to run one cohort. If Rscript is outside your PATH, pass `--rscript "/path/to/Rscript"`. Files are written by contrast as `{cohort}_{case}_vs_{reference}.csv`. Each includes KEGG set IDs, member counts, the CovaMSA squared Bures distance, the Global Test statistic, ORA hit and background counts, and method-specific p and BH q values.

## Cohorts

| CSV | Specimen and groups | Feature records | Tested metabolite sets | Sources |
| --- | --- | ---: | ---: | --- |
| [CRC.csv](data/CRC.csv) | Serum. 66 CRC cases (C), 76 participants with polyps (P), and 92 healthy controls (H) | 113 | 42 per contrast | [ST000284](https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST000284) · [Data DOI](https://doi.org/10.21228/M8FG61) · [Zhu et al.](https://doi.org/10.1021/pr500494u) |
| [METH.csv](data/METH.csv) | Saliva. 170 methamphetamine users (M) and 50 controls (H) | 229 | 6 | [MTBLS7807](https://www.ebi.ac.uk/metabolights/MTBLS7807) · [Wang et al., Supplementary Table 2](https://doi.org/10.1128/msystems.00991-23) |
| [T2DM.csv](data/T2DM.csv) | Serum. 100 participants with T2DM (D) and 200 healthy controls (H) | 146 | 40 | [ST003390](https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST003390) · [Data DOI](https://doi.org/10.21228/M81V7G) · [Ma et al.](https://doi.org/10.1038/s41597-025-04652-2) |

Rows are samples, and the first column, `Group`, gives the cohort label. The other columns are feature records in the units of the source analysis matrices. Original sample identifiers and clinical covariates are omitted. [feature_map.csv](data/feature_map.csv) maps features to KEGG Compound IDs. Empty mappings can participate in feature screening but do not enter the tested sets. [pathway_memberships.csv](data/pathway_memberships.csv) records the KEGG-derived metabolite sets and full-family degree weights.

To regenerate the CSVs from the prepared study workbooks, run `python code/prepare_data.py PATH_TO_WORKBOOKS --output PATH_TO_OUTPUT`. The input directory should contain `CRC_data.xlsx` (Sheet1), `MTBLS7807-Supplementary table.xlsx` (table2, published as `msystems.00991-23-s0003.xlsx`), and `YLab_T2DM_FinalData_KEGG_pathways_metabolism_only.xlsx` (Data). The script uses the bundled METH feature mapping and preserves the workbook sample order.

These matrices are derived from the cited datasets. Cite the original data and studies when reusing the matrices. Data permissions are separate from permissions for the analysis code. Consult the [Metabolomics Workbench terms](https://www.metabolomicsworkbench.org/about/termsofuse.php) and [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/) before publicly redistributing sample-level data.

## Core methods

- [CovaMSA](code/covamsa_reference.py) centers the abundance columns within each group, weights each metabolite by the reciprocal of the number of tested sets containing it, and compares the two regularized sample covariance matrices with the squared Bures distance. The cohort runner uses natural logs, including a CRC floor of 1e-12. Duplicate T2DM records are averaged on the log scale for CovaMSA. Whole sample profiles are permuted across groups with fixed group sizes. Valid inference requires exchangeability under the permutation null.
- [Global Test](code/global_test.R) uses the intercept-only binomial score from [Goeman et al.](https://doi.org/10.1093/bioinformatics/btg382) and the shared-permutation implementation checked against the numerical score in Bioconductor `globaltest` 5.67.0. It uses pooled sample-SD autoscaling of the log intensities in CRC and METH and of the reported concentrations in T2DM. Duplicate T2DM records are represented by their geometric mean. The 999-permutation METH Global Test uses the archived seed and workbook order.
- [ORA](code/ora.R) screens feature records using two-sided Welch tests with BH q < 0.05, maps the selected features to unique compounds, and evaluates enrichment with the upper hypergeometric tail, equivalent to a one-sided Fisher exact test. It screens log abundances in CRC and METH and reported concentrations in T2DM. All 146 T2DM records are screened before mapping hits to unique compounds. The CRC and T2DM backgrounds contain 94 and 141 mapped compounds in the tested sets, respectively. For METH, screening all 229 records recovers the archived 28 mapped hits. The historical METH output uses a 91-compound effective detected background. The bundled map verifies 90 identities, and the documented total of 91 is used for the enrichment denominator. The ORA function accepts an explicit background for other applications.

[Archived cohort results](reference/cohort_pathway_tests.csv) are preserved for comparison. The cohort runner performs fresh permutations with a specified seed. It provides a reproducible reference calculation, with Monte Carlo p and q values that can differ from the archived runs.

The bundled workflow was checked across all five contrasts and 172 metabolite set tests using 999 permutations. ORA p and q values in all five contrasts and Global Test p and q values for METH agree with the archived values at their reported precision.

The primary T2DM input keeps the reported fumarate concentrations. The manuscript's chromatogram and injection-order audit addresses sensitivity to quantification. This cohort workflow covers the primary metabolite set tests. The manuscript and supplementary materials describe the clinical adjustments, raw chromatogram audit, simulation designs and external-cohort comparisons.
