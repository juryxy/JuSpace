import numpy as np
import pytest
from scipy import stats
from juspace.core import (Options, study_data, correlate, compute, fdr_bh,
                          subject_permutations, CancelledError)


@pytest.fixture
def arrays():
    rng = np.random.default_rng(42)
    return rng.normal(size=(6, 30)), rng.normal(size=(6, 30)), rng.normal(size=(3, 30))


@pytest.mark.parametrize('design', range(1, 9))
@pytest.mark.parametrize('metric', [1, 2, 3])
def test_all_designs_and_metrics(arrays, design, metric):
    a, b, pet = arrays
    result = compute(a, b, pet, Options(design, metric, 11))
    expected_rows = len(a) if design == 4 else 1
    assert result['res'].shape == (expected_rows, len(pet))
    assert np.isfinite(result['res']).all()
    assert result['data'].shape[1] == 30


def test_design_formulas(arrays):
    a, b, _ = arrays
    np.testing.assert_allclose(study_data(a, b, 1)[0], (a.mean(0)-b.mean(0))/np.sqrt((a.var(0, ddof=1)+b.var(0, ddof=1))/2))
    np.testing.assert_allclose(study_data(a, b, 2)[0], (a-b).mean(0)/(a-b).std(0, ddof=1))
    np.testing.assert_allclose(study_data(a, b, 3)[0], a.mean(0))
    np.testing.assert_array_equal(study_data(a, b, 4), a)
    np.testing.assert_allclose(study_data(a, b, 5), (a-b.mean(0))/b.std(0, ddof=1))
    np.testing.assert_array_equal(study_data(a, b, 6), a-b)
    np.testing.assert_allclose(study_data(a, b, 7)[0], (a[0]-a[1:].mean(0))/a[1:].std(0, ddof=1))
    np.testing.assert_array_equal(study_data(a, b, 8), a)


@pytest.mark.parametrize('metric', [1, 2])
@pytest.mark.parametrize('partial', [False, True])
def test_correlations_against_independent_pairwise_calculation(arrays, metric, partial):
    a, _, pet = arrays
    a[0, 0] = np.nan
    pet[1, 3] = np.nan
    t1 = np.linspace(-1, 1, 30)[None, :] if partial else None
    _, result = correlate(a, pet, metric, t1)
    mask = ~np.isnan(np.vstack([a, pet])).any(0)
    for i in range(len(a)):
        for j in range(len(pet)):
            x, y = a[i, mask], pet[j, mask]
            c = t1[0, mask] if partial else None
            if metric == 1:
                x, y = stats.rankdata(x), stats.rankdata(y)
                c = stats.rankdata(c) if partial else None
            if partial:
                x = x - (stats.linregress(c, x).intercept+stats.linregress(c, x).slope*c)
                y = y - (stats.linregress(c, y).intercept+stats.linregress(c, y).slope*c)
            np.testing.assert_allclose(result['corrOrig'][i, j], stats.pearsonr(x, y).statistic, atol=1e-14)


def test_standardized_beta_with_confound():
    rng = np.random.default_rng(9)
    predictors = rng.normal(size=(3, 100))
    y = 2*predictors[0]-3*predictors[1]+.7*predictors[2]+rng.normal(size=100)*.1
    beta, detail = correlate(y, predictors[:2], 3, predictors[2:])
    expected = np.linalg.lstsq(np.column_stack([np.ones(100), predictors.T]), y, rcond=None)[0][1:3]
    expected = expected*predictors[:2].std(1, ddof=1)/y.std(ddof=1)
    np.testing.assert_allclose(beta[0], expected, atol=1e-14)
    assert detail['rsquare'][0, 0] > .99


@pytest.mark.parametrize('design', [1, 2, 5, 6])
def test_permutations_reproducible(arrays, design):
    a, b, pet = arrays
    opts = Options(design, 1, 19)
    result = compute(a, b, pet, opts)
    p, null = subject_permutations(result, opts, np.random.default_rng(4))
    p2, null2 = subject_permutations(result, opts, np.random.default_rng(4))
    np.testing.assert_array_equal(null, null2)
    np.testing.assert_array_equal(p, p2)
    assert np.all((p >= .05) & (p <= 1))
    with pytest.raises(CancelledError):
        subject_permutations(result, opts, np.random.default_rng(4), cancel=lambda: True)


def test_fdr_and_missing_matlab_convention():
    np.testing.assert_allclose(fdr_bh([.01, .04, .03, .002]), [.02, .04, .04, .008])
    np.testing.assert_allclose(fdr_bh([.01, np.nan, .1]), [.03, 1, .15])


def test_invalid_pairs_and_degenerate_regression(arrays):
    a, b, pet = arrays
    with pytest.raises(ValueError, match='same number'):
        study_data(a, b[:2], 6)
    with pytest.raises(ValueError, match='constant'):
        correlate(np.ones(30), pet, 3)
def test_rank_deficient_null_regression_returns_basic_solution():
    from juspace.core import permutation_correlate
    rng = np.random.default_rng(413)
    predictors = rng.normal(size=(2, 40))
    duplicated = np.vstack([predictors, predictors[0]])
    response = (predictors[0]*2-predictors[1]+rng.normal(size=40)*.1)[None, :]
    beta, details = permutation_correlate(response, duplicated, 3)
    assert details['regression_rank'] == 3
    assert details['regression_columns'] == 4
    # MATLAB backslash zeros a redundant predictor; minimum-norm least
    # squares would divide its coefficient between the duplicate columns.
    assert np.count_nonzero(beta[0, [0, 2]]) == 1
    assert details['rsquare'][0, 0] > .99
