"""Array-level translation of JuSpace v2.1 compute_DomainGauges.m.

Rows are images, columns are atlas regions. Sample SD uses MATLAB's N-1
normalization. Correlations use a common complete-region mask across all
input images and templates, as in the original implementation.
"""
from dataclasses import dataclass
import numpy as np
from scipy import stats, linalg

DESIGNS = [
    'Select an option', '1) Effect size between groups',
    '2) Effect size within group', '3) Mean from set 1',
    '4) Set 1 each image', '5) Individual z-scores for set 1 relative to set 2',
    '6) pair-wise difference set 1 relative to set 2',
    '7) Leave-one-out from set 1',
    '8) Set 1 each compares against null distribution',
]
DESCRIPTIONS = [
    'Description of the selected spatial correlation approach',
    "Computes and uses Cohen's d effect size per region for set 1 versus set 2",
    "Computes pre-post Cohen's d effect size per region. Sets must have the same number of images in matching order.",
    'Uses mean per region from set 1',
    'Tests each image from set 1 against a null distribution',
    'Converts each image in set 1 to z-scores relative to images in set 2',
    'Computes pair-wise differences for set 1 versus set 2. Sets must have the same number of images in matching order.',
    'Converts each image in set 1 to z-scores relative to all other images in set 1',
    'Tests the distribution of spatial correlations of all images from set 1 against a null distribution',
]
METRICS = ['Spearman', 'Pearson', 'Multiple Linear Regression']


@dataclass(frozen=True)
class Options:
    design: int
    metric: int
    permutations: int = 1000
    adjust_t1: bool = False
    seed: int = 0

    def __post_init__(self):
        if self.design not in range(1, 9):
            raise ValueError('Select a study design.')
        if self.metric not in (1, 2, 3):
            raise ValueError('Select an analysis type.')
        if self.permutations < 1:
            raise ValueError('Number of permutations must be positive.')

    @property
    def vector(self):
        subject = self.design in (1, 2, 5, 6)
        return [self.design, self.metric, int(subject), int(self.adjust_t1), int(not subject)]


def matrix(x):
    return np.atleast_2d(np.asarray(x, dtype=float))


def sample_sd(x, axis=0):
    return np.std(x, axis=axis, ddof=1 if x.shape[axis] > 1 else 0)


def study_data(d1, d2, design):
    d1 = matrix(d1)
    if not d1.size:
        raise ValueError('Select at least one image in set 1.')
    d2 = matrix(d2) if d2 is not None else np.empty((0, d1.shape[1]))
    if design in (1, 2, 5, 6) and (not d2.size or d1.shape[1] != d2.shape[1]):
        raise ValueError('This design requires set 2 with matching atlas regions.')
    if design in (2, 6) and d1.shape != d2.shape:
        raise ValueError('Paired designs require the same number of images in both sets.')
    if design == 7 and len(d1) < 3:
        raise ValueError('Leave-one-out z-scores require at least three images.')
    if design == 1 and (len(d1) < 2 or len(d2) < 2):
        raise ValueError('Between-group effect sizes require at least two images per set.')
    if design == 2 and len(d1) < 2:
        raise ValueError('Within-group effect sizes require at least two pairs.')
    if design == 5 and len(d2) < 2:
        raise ValueError('Reference z-scores require at least two images in set 2.')
    if design in (5, 6, 8) and len(d1) < 2:
        raise ValueError('This group-level design requires at least two images in set 1.')
    with np.errstate(divide='ignore', invalid='ignore'):
        if design == 1:
            data = (d1.mean(0) - d2.mean(0)) / np.sqrt((sample_sd(d1)**2 + sample_sd(d2)**2)/2)
        elif design == 2:
            delta = d1 - d2
            data = delta.mean(0)/sample_sd(delta)
        elif design == 3:
            data = d1.mean(0)
        elif design in (4, 8):
            data = d1.copy()
        elif design == 5:
            data = (d1-d2.mean(0))/sample_sd(d2)
        elif design == 6:
            data = d1-d2
        elif design == 7:
            data = np.array([(row-np.delete(d1, i, 0).mean(0))/sample_sd(np.delete(d1, i, 0))
                             for i, row in enumerate(d1)])
        else:
            raise ValueError('Unknown study design.')
    return matrix(data)


def fisher(r):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.arctanh(np.clip(r, -1, 1))


def correlate(data, pet, metric, t1=None):
    data, pet = matrix(data), matrix(pet)
    cov = matrix(t1) if t1 is not None else np.empty((0, data.shape[1]))
    if not pet.size or data.shape[1] != pet.shape[1] or cov.shape[1] != data.shape[1]:
        raise ValueError('Data, templates, and T1 must have the same region count.')
    k, m = len(data), len(pet)
    if metric != 3:
        combined = np.vstack([data, pet, cov]).T
        combined = combined[~np.isnan(combined).any(1)]
        if len(combined) < 3 + len(cov):
            raise ValueError('Too few shared non-missing atlas regions for correlation.')
        if metric == 1:
            combined = stats.rankdata(combined, axis=0)
        values = combined[:, :k+m]
        if len(cov):
            confounds = np.column_stack([np.ones(len(combined)), combined[:, k+m:]])
            values = values-confounds @ np.linalg.lstsq(confounds, values, rcond=None)[0]
        values = values-values.mean(0)
        with np.errstate(divide='ignore', invalid='ignore'):
            values = values/np.linalg.norm(values, axis=0)
        r = np.clip(values[:, :k].T @ values[:, k:], -1, 1)
        res_ind = fisher(r)
        df = len(combined)-2-len(cov)
        with np.errstate(divide='ignore', invalid='ignore'):
            p = 2*stats.t.sf(np.abs(r)*np.sqrt(df/(1-r*r)), df)
        result = {'corrOrig': r, 'res_ind': res_ind, 'n_regions': len(combined)}
        if metric == 2:
            result['p_ind'] = p
        return res_ind, result
    betas, pvals, r2, individual = [], [], [], []
    for row in data:
        combined = np.vstack([row, pet, cov]).T
        combined = combined[~np.isnan(combined).any(1)]
        if len(combined) <= m+len(cov)+1:
            raise ValueError('Too few atlas regions for the selected regression predictors.')
        if not np.isfinite(combined).all():
            raise ValueError('Regression contains infinite values, usually caused by zero regional variance.')
        sd = sample_sd(combined)
        if (sd == 0).any():
            raise ValueError('Regression contains a constant response or predictor.')
        z = (combined-combined.mean(0))/sd
        y = z[:, 0]
        x = np.column_stack([np.ones(len(z)), z[:, 1:]])
        beta = np.linalg.lstsq(x, y, rcond=None)[0]
        residual = y-x @ beta
        rank = np.linalg.matrix_rank(x)
        df = len(y)-rank
        sse = residual @ residual
        sst = (y-y.mean()) @ (y-y.mean())
        rsquared = 1-sse/sst
        with np.errstate(divide='ignore', invalid='ignore'):
            se = np.sqrt(np.diag(np.linalg.pinv(x.T @ x))*sse/df)
            t = beta/se
            p = 2*stats.t.sf(np.abs(t), df)
            f = ((sst-sse)/(rank-1))/(sse/df)
        betas.append(beta[1:m+1])
        pvals.append(p[1:m+1])
        r2.append(rsquared)
        individual.append({'p_ftest_full': stats.f.sf(f, rank-1, df), 'f_ftest_full': f, 't_all': t})
    result = {'res_ind': np.array(betas), 'p_ind': np.array(pvals),
              'rsquare': np.array(r2)[:, None], 'ind': individual}
    return result['res_ind'], result


def compute(d1, d2, pet, options, t1=None):
    data = study_data(d1, d2, options.design)
    individual, details = correlate(data, pet, options.metric, t1 if options.adjust_t1 else None)
    res = individual if options.design <= 4 else individual.mean(0, keepdims=True)
    if options.design >= 5 and len(individual) > 1:
        half = stats.t.ppf(.975, len(individual)-1)*sample_sd(individual)/np.sqrt(len(individual))
        details['ci95'] = np.vstack([res[0]-half, res[0]+half])
    return {'res': res, 'stats': details, 'data': data, 'data_set1': matrix(d1),
            'data_set2': matrix(d2) if d2 is not None else np.empty((0, data.shape[1])),
            'data_PET': matrix(pet), 'T1': matrix(t1) if t1 is not None else np.empty((0, data.shape[1]))}


def fdr_bh(p):
    """v2.1 BH loop, including NaNs in family size and MATLAB min semantics."""
    p = np.asarray(p, float)
    flat = p.ravel()
    order = np.argsort(flat)
    adjusted = np.empty(flat.shape)
    running = 1.
    for i in range(len(order)-1, -1, -1):
        running = np.fmin(running, len(order)*flat[order[i]]/(i+1))
        adjusted[order[i]] = running
    return adjusted.reshape(p.shape)


class CancelledError(Exception):
    pass


def check_cancel(cancel):
    if cancel is not None and cancel():
        raise CancelledError('Analysis cancelled.')


def permutation_correlate(data, pet, metric, t1=None):
    """Both MATLAB permutation routines fit all responses on one shared mask.

Observed regression uses a per-response mask; null regression does not.
"""
    if metric != 3:
        return correlate(data, pet, metric, t1)
    blocks = [matrix(data), matrix(pet)]
    if t1 is not None:
        blocks.append(matrix(t1))
    combined = np.vstack(blocks).T
    combined = combined[~np.isnan(combined).any(1)]
    if not np.isfinite(combined).all():
        raise ValueError('Regression contains infinite values, usually caused by zero regional variance.')
    sd = sample_sd(combined)
    if (sd == 0).any():
        raise ValueError('Regression contains a constant response or predictor.')
    z = (combined-combined.mean(0))/sd
    responses = len(matrix(data))
    y = z[:, :responses]
    x = np.column_stack([np.ones(len(z)), z[:, responses:]])
    # MATLAB's rectangular backslash returns a basic pivoted-QR solution
    # for deficient rank, whereas numpy.linalg.lstsq returns a minimum-norm
    # solution. These differ for symmetric spatial nulls with many maps.
    q, r, pivot = linalg.qr(x, mode='economic', pivoting=True)
    tolerance = max(x.shape)*np.finfo(float).eps*abs(r[0, 0])
    rank = int(np.sum(np.abs(np.diag(r)) > tolerance))
    beta = np.zeros((x.shape[1], responses))
    beta[pivot[:rank]] = linalg.solve_triangular(r[:rank, :rank], q[:, :rank].T @ y)
    residual = y-x @ beta
    r2 = 1-np.sum(residual**2,axis=0)/np.sum((y-y.mean(0))**2,axis=0)
    values = beta[1:len(matrix(pet))+1].T
    return values, {'res_ind':values, 'rsquare':r2[:,None],
                    'regression_rank':rank, 'regression_columns':x.shape[1]}


def subject_permutations(result, options, rng, progress=lambda s: None, cancel=None):
    """Original fixed-composition ('orthogonal') label swaps, not free shuffles."""
    d1, d2, pet = result['data_set1'], result['data_set2'], result['data_PET']
    n, n2 = len(d1), len(d2)
    keep = int(np.floor(n*n/(n+n2)+.5))  # MATLAB round, not bankers' rounding
    swap = n-keep
    t1 = result['T1'] if options.adjust_t1 else None
    distribution = np.empty((options.permutations, *result['res'].shape))
    for i in range(options.permutations):
        check_cancel(cancel)
        rng.permutation(n2)  # Upstream consumes this draw before either branch.
        if options.design in (2, 6):
            flags = np.r_[np.ones(n//2), np.full(n//2+1, 2)][rng.permutation(n)]
            a, b = np.where(flags[:, None] == 1, d1, d2), np.where(flags[:, None] == 1, d2, d1)
        else:
            a_order, b_order = rng.permutation(n), rng.permutation(n2)
            a = np.vstack([d1[a_order[:keep]], d2[b_order[:swap]]])
            b = np.vstack([d1[a_order[keep:]], d2[b_order[swap:]]])
        d = study_data(a, b, options.design)
        values, _ = permutation_correlate(d, pet, options.metric, t1)
        distribution[i] = values if options.design in (1, 2) else values.mean(0, keepdims=True)
        if i % 25 == 0:
            progress(f'Subject permutations: {i+1}/{options.permutations}')
    # MATLAB length(r_all) is its largest dimension (not always Nperm).
    denominator = max(len(distribution), len(pet))+1
    p = (np.sum(np.abs(distribution) >= np.abs(result['res']), axis=0)+1)/denominator
    return p, distribution
