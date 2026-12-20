# Final MATLAB / Python comparison report

Date: 2026-12-19. MATLAB R2024b/SPM12 and JuSpace v2.1 were compared with the Python implementation.

All **48 configurations** completed: eight computing options × three methods × T1 adjustment off/on. Each used all 71 maps (44 PET, 27 cellular/mitochondrial), the 119-region Neuromorphometrics atlas, 29 images per group, and 1,000 permutations. Equal-sized filename-sorted groups were used throughout; corresponding rows were treated as artificial pairs for software testing, with user authorization. These pairings are not a study-design recommendation.

Python independently extracted regional values. All 71 spatial-null matrices were converted losslessly to NPZ. Subject-permutation tests replayed MATLAB's recorded random draws. Comparisons used absolute tolerance 1e-10 plus relative tolerance 1e-9 and identical nonfinite masks; exact p-values were additionally checked bit-for-bit.

## Findings

- **Observed coefficients agreed in all 48 configurations**, maximum difference 2.4744095661333176e-14.
- **40 configurations matched every checked stage**, including exact p-values: all 32 Spearman/Pearson configurations and all eight subject-permutation regression configurations.
- **Eight spatial-regression configurations retain differences** (designs 3, 4, 7, and 8, T1 off/on). Maximum exact p-value difference: 0.06593406593406592.
- 3,274 stage checks cover regional extraction, study transformations, observed statistics, null distributions, p-values, BH FDR, table headers/order, and applicable NIfTI output.

## Why spatial-regression p-values differ

With all 71 maps selected together, symmetric spatial-null regression matrices have rank 61 for 72 columns including the intercept; T1 adjustment gives rank 62 for 73 columns. Their coefficients are not uniquely identified. Observed regressions are full rank and their coefficients agree.

The initial Python minimum-norm solver was replaced by the basic pivoted-QR convention used by MATLAB's rectangular backslash. This reduced the first unadjusted mean-map case's maximum p-value discrepancy from 0.50949 to 0.04895. Remaining differences reflect rounding-sensitive pivot choices: on ten identical standardized matrices and responses, MATLAB and SciPy selected different active pivot sequences in four cases. Different non-unique null betas change their individual p-values and FDR.

These eight cases are explicitly reported as DIFFERENCE. No maps were dropped and no MATLAB coefficients or p-values were substituted into Python results. The application reports rank deficiency and stores null-regression ranks. Exact numerical identity is not claimed for these configurations.

## Report files

- [Summary CSV](summary.csv): one row per configuration.
- [Summary JSON](summary.json): machine-readable aggregate results.
- [Stage checks](stage_checks.json): all detailed numerical checks and their maximum differences.

This publication contains aggregate software-validation results only. Participant images, individual research outputs, local paths, audit runners, and MATLAB fixtures are excluded. The standalone CLI was also tested on a complete 71-map configuration and reproduced the audited Python coefficients and p-values exactly. The development suite passed 117 tests; the clean distribution keeps standalone Python tests and omits the MATLAB comparison fixtures.

## Per-configuration results

| Configuration | Status | Max coefficient difference | Max exact p difference |
|---|---|---:|---:|
| design1_metric1_T10 | MATCH | 2.77556e-16 | 0 |
| design1_metric1_T11 | MATCH | 3.33067e-16 | 0 |
| design1_metric2_T10 | MATCH | 3.88578e-16 | 0 |
| design1_metric2_T11 | MATCH | 4.44089e-16 | 0 |
| design1_metric3_T10 | MATCH | 1.04361e-14 | 0 |
| design1_metric3_T11 | MATCH | 1.37668e-14 | 0 |
| design2_metric1_T10 | MATCH | 2.22045e-16 | 0 |
| design2_metric1_T11 | MATCH | 3.33067e-16 | 0 |
| design2_metric2_T10 | MATCH | 3.33067e-16 | 0 |
| design2_metric2_T11 | MATCH | 3.33067e-16 | 0 |
| design2_metric3_T10 | MATCH | 1.64313e-14 | 0 |
| design2_metric3_T11 | MATCH | 1.02141e-14 | 0 |
| design3_metric1_T10 | MATCH | 2.22045e-16 | 0 |
| design3_metric1_T11 | MATCH | 6.66134e-16 | 0 |
| design3_metric2_T10 | MATCH | 1.33227e-15 | 0 |
| design3_metric2_T11 | MATCH | 1.11022e-15 | 0 |
| design3_metric3_T10 | DIFFERENCE | 1.21014e-14 | 0.048951 |
| design3_metric3_T11 | DIFFERENCE | 9.32587e-15 | 0.04995 |
| design4_metric1_T10 | MATCH | 1.11022e-15 | 0 |
| design4_metric1_T11 | MATCH | 1.44329e-15 | 0 |
| design4_metric2_T10 | MATCH | 3.55271e-15 | 0 |
| design4_metric2_T11 | MATCH | 3.66374e-15 | 0 |
| design4_metric3_T10 | DIFFERENCE | 2.35367e-14 | 0.0599401 |
| design4_metric3_T11 | DIFFERENCE | 2.47441e-14 | 0.0659341 |
| design5_metric1_T10 | MATCH | 5.55112e-17 | 0 |
| design5_metric1_T11 | MATCH | 1.11022e-16 | 0 |
| design5_metric2_T10 | MATCH | 1.249e-16 | 0 |
| design5_metric2_T11 | MATCH | 1.38778e-16 | 0 |
| design5_metric3_T10 | MATCH | 3.41394e-15 | 0 |
| design5_metric3_T11 | MATCH | 5.27356e-15 | 0 |
| design6_metric1_T10 | MATCH | 9.71445e-17 | 0 |
| design6_metric1_T11 | MATCH | 9.71445e-17 | 0 |
| design6_metric2_T10 | MATCH | 7.28584e-17 | 0 |
| design6_metric2_T11 | MATCH | 8.32667e-17 | 0 |
| design6_metric3_T10 | MATCH | 2.4078e-15 | 0 |
| design6_metric3_T11 | MATCH | 3.66894e-15 | 0 |
| design7_metric1_T10 | MATCH | 6.41848e-17 | 0 |
| design7_metric1_T11 | MATCH | 5.72459e-17 | 0 |
| design7_metric2_T10 | MATCH | 7.28584e-17 | 0 |
| design7_metric2_T11 | MATCH | 8.67362e-17 | 0 |
| design7_metric3_T10 | DIFFERENCE | 1.19349e-15 | 0.038961 |
| design7_metric3_T11 | DIFFERENCE | 1.06859e-15 | 0.035964 |
| design8_metric1_T10 | MATCH | 3.33067e-16 | 0 |
| design8_metric1_T11 | MATCH | 4.44089e-16 | 0 |
| design8_metric2_T10 | MATCH | 3.88578e-16 | 0 |
| design8_metric2_T11 | MATCH | 8.88178e-16 | 0 |
| design8_metric3_T10 | DIFFERENCE | 7.77156e-15 | 0.0579421 |
| design8_metric3_T11 | DIFFERENCE | 6.43929e-15 | 0.043956 |

Metric 1 = Spearman, 2 = Pearson, 3 = multiple regression. T10 = adjustment off; T11 = adjustment on. Computing-option numbers are listed in [CLI documentation](../CLI.md).
