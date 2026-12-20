# JuSpace v2.1 compatibility

The requested target is the current upstream `JuSpace_v2.1` branch at commit `99c08a889b292d1f28a89aa12df25663243f16c8`. The port deliberately retains its numerical behavior rather than silently correcting statistical issues. Numerical compatibility does not mean every upstream defect is endorsed.

## Preserved conventions

- Sample standard deviations use N−1 normalization. Between-group effect size uses the square root of the average of the two variances, not sample-size-weighted pooled variance.
- Spearman/Pearson use the same common region mask across all selected data images and templates. Spearman partial correlations rank each variable before regressing out ranked T1 probabilities.
- Correlations are Fisher-z transformed; designs 5–8 aggregate individual coefficients by their mean. Displayed raw correlations use the median when results are aggregated.
- Regression standardizes response and predictors, includes an intercept and optional T1 predictor, and reports standardized template coefficients.
- Observed regression excludes missing regions separately for each response; subject/spatial permutation regression uses a common mask across all responses, exactly as the two MATLAB permutation routines do.
- Atlas sampling uses nearest-neighbor voxel-center mapping. The original atlas-resampling cache is retained: within each extraction list, equal-sized images reuse the resampled atlas even if their affines differ. Inputs should therefore be consistently registered. Custom atlases are not normalized or registered automatically.
- NaN voxels are removed before regional means. Current v2.1 additionally excludes zero-valued PET/cell voxels. Input images and T1 retain zeros. Negative values are not additionally filtered by the current MATLAB extraction routine; the bundled templates already carry upstream's background fixes.
- Subject permutations retain the original fixed group composition and fixed paired-swap count. Empirical two-sided p-values use the plus-one correction.
- Subject permutations consume the extra initial `randperm(N2)` call found in the source. The denominator follows MATLAB `length(r_all)` (the largest matrix dimension).
- Spatial nulls use the original first-axis half-brain reflection, regional mode projection, marginal-maximum coordinate helper, distance/difference correlation, and iterative smoothing/rescaling. The non-positive-autocorrelation symmetric branch intentionally permutes region indices rather than PET intensities, as upstream does.
- Spatial correlation inference compares **raw null r** with **observed Fisher z**. For design 8 it averages raw null correlations. For design 7 the original aggregate result is compared to the first individual null row. These potentially consequential conventions are preserved at the user's explicit request.
- Correlation inference uses all rows present in an existing null cache, even when fewer permutations are requested. Regression consumes the requested count. Results record the actual spatial cache counts.
- The BH loop includes missing tests in family size and follows MATLAB's scalar `min` behavior. This can yield an adjusted value of 1 for a missing p-value.
- Plot palettes follow the original LCH-to-sRGB function. Box quartiles use MATLAB's percentile convention. Rank scatterplots use tied ranks, the original 0.1-spaced fit grid, and 95% confidence bands. **Correction to the initial port:** the positional `.95` in legacy `glmval` is a confidence level, not alpha; the initial 5% band was wrong and has been fixed against MATLAB output.
- Template catalogues use case-sensitive filename order, verified against SPM. Fresh selections follow catalogue order (PET before cellular maps); imported analyses retain their saved template order. Result rows are image-major, with templates varying inside each image, matching `reshape_res`. MATLAB export uses a row vector for `p_exact` and column vector for BH-adjusted values.

## Differences and limits

- Qt recreates the three-tab layout, controls, navigation, plots, and tables; operating-system fonts, dialog appearance, and rendering are not pixel-identical to MATLAB. Image ordering controls, cancellation, explicit random seeds, and additional figure formats are Python conveniences.
- NumPy's random generator does not reproduce MATLAB `randperm` sequences. Original cached null maps reproduce deterministic cached inference; newly generated null maps and subject permutations are distributionally equivalent implementations, not identical random draws. Python seeds make repeated Python runs reproducible.
- Linear algebra and floating-point reduction order can differ at machine precision. Perfect correlations can produce infinite Fisher z as upstream does; plots omit non-finite coefficients and label that omission.
- **Rank-deficient spatial-null regressions can differ materially.** The all-map configuration can have symmetric null matrices with rank 61 for 72 regression columns (rank 62/73 with T1). Python permutation regression now uses MATLAB's basic pivoted-QR convention instead of minimum-norm least squares. However, rounding-sensitive pivot choices can select different independent predictors, so non-unique individual null betas and their exact p-values/FDR still differ. The app reports this condition and saves the null-regression ranks. Observed full-rank coefficients and all correlation/subject-permutation p-values matched in that audit. This limitation affects spatial multiple regression with rank-deficient predictor sets, not just random seed selection.
- Invalid or undersized designs, unreadable inputs, constant regressions, insufficient regions, and unsupported spatial atlas layouts fail with actionable errors rather than silently returning partially initialized arrays. Spatial null generation expects finite zero-background atlas labels and at least two regions in the first half, as needed by the original algorithm.
- All bundled null matrices are NPZ, converted bit-for-bit from the pinned original MAT matrices. Analysis has no MAT null-map fallback. Generated nulls are cached by file contents, extracted values, inherited null matrix, and seed; the largest available compatible matrix is reused/extended. Original caches are only reused for matching atlas/template content.
- Generated NIfTI values, geometry, and float32 intent are preserved, but files are not binary-identical to SPM output. Figures, CSV timestamp names, MAT compression, and serialization differ. Python MAT files contain `Results` plus portable JSON settings, not serialized MATLAB UI/function handles. Original numeric MATLAB `Results` structs can be loaded; MATLAB v7.3/HDF5 files are not currently supported.
- Standard Python runtime use has been tested on Windows. Linux/macOS packaging and display behavior have not been tested here.


See [the final comparison report](docs/validation/REPORT.md) for the aggregate validation results.
