"""Translation of v2.1 spatial null generation and inference.

Deliberately preserves the upstream raw-r versus Fisher-z comparison and
index-valued non-positive-autocorrelation branch. See COMPATIBILITY.md.
"""
from pathlib import Path
import hashlib
import numpy as np
from scipy.spatial.distance import cdist
from .core import correlate, permutation_correlate, check_cancel
from .imaging import load_volume, atlas_labels
from .null_storage import read_null_npz, write_null_npz, array_digest


def center_of_mass_my(mask):
    # This upstream helper uses marginal maxima, not a geometric centroid.
    nx, ny, nz = mask.shape
    if ny < nx:
        raise ValueError('v2.1 spatial null generation requires atlas Y dimension >= X dimension.')
    plane = mask.sum(2)
    x = np.argmax(plane.mean(1))+1
    y = np.argmax(plane.mean(0))+1
    n = mask[:, :nx, :].sum(1)
    gg = max(1, int(np.floor(nz/4+.5)))
    z = np.argmax(n.max(0)[gg-1:])+1+gg
    return [x, y, z]


def spatial_correlation(dist, values):
    differences = np.abs(values[:, None]-values[None, :]).ravel()
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.corrcoef(dist.ravel(), differences)[0, 1]


def symmetry_projection(atlas_data, labels, half_labels):
    half = atlas_data.shape[0]//2
    index = np.full(atlas_data.shape, -1, dtype=int)
    for i, label in enumerate(half_labels):
        index[:half][atlas_data[:half] == label] = i
    projected = np.concatenate([index[:half], index[::-1][half:]], axis=0)
    # Counts let us reproduce mode(nonzero values) without allocating a brain
    # for each permutation. Ties are resolved by the smallest actual value.
    return np.array([np.bincount(projected[(atlas_data == label) & (projected >= 0)],
                                  minlength=len(half_labels)) for label in labels])


def project_mode(values, counts):
    out = np.full(len(counts), np.nan)
    for i, row in enumerate(counts):
        valid = (row > 0) & (values != 0) & ~np.isnan(values)
        if valid.any():
            unique, inverse = np.unique(values[valid], return_inverse=True)
            weights = np.bincount(inverse, weights=row[valid])
            out[i] = unique[np.argmax(weights)]
    return out


def generate_spatial_null_maps(atlas, data, n, rng, progress=lambda s: None, cancel=None, symmetric=True):
    image = load_volume(atlas)
    volume = image.get_fdata()
    labels = atlas_labels(image)
    if len(data) != len(labels):
        raise ValueError('Spatial null map region count does not match atlas.')
    if np.any(labels < 0) or np.isnan(volume).any():
        raise ValueError('v2.1 spatial null generation requires finite atlas labels with zero background.')
    coordinates = np.array([center_of_mass_my(volume == label) for label in labels])
    if symmetric:
        half_labels = np.unique(volume[:volume.shape[0]//2])
        half_labels = half_labels[half_labels != 0]
        indices = np.searchsorted(labels, half_labels)
        values = np.asarray(data)[indices]
        coordinates = coordinates[indices]
        projection = symmetry_projection(volume, labels, half_labels)
    else:
        values = np.asarray(data)
    if len(values) < 2:
        raise ValueError('Spatial null generation needs at least two regions in the first atlas half.')
    dist = cdist(coordinates, coordinates)
    target = spatial_correlation(dist, values)
    out = np.empty((n, len(labels)))
    dist_squared = dist**2
    # Kernels are reused across permutations, preserving the original loop.
    kernels = {}
    for j in range(n):
        check_cancel(cancel)
        if target > 0:
            permuted = values[rng.permutation(len(values))]
            smoothed = permuted.copy()
            rho = spatial_correlation(dist, smoothed)
            variance, iteration = 1, 1
            while rho < target and iteration < 1000:
                check_cancel(cancel)
                variance += 1
                if variance not in kernels:
                    kernel = np.exp(-dist_squared/(2*variance))
                    kernels[variance] = kernel/kernel.sum(1, keepdims=True)
                smoothed = kernels[variance] @ permuted
                rho = spatial_correlation(dist, smoothed)
                iteration += 1
            with np.errstate(divide='ignore', invalid='ignore'):
                scaled = (smoothed-smoothed.min())*(permuted.max()-permuted.min())/np.ptp(smoothed)+permuted.min()
        elif symmetric:
            # Source uses randperm indices here, not permuted PET values.
            scaled = (rng.permutation(len(data))+1)[:len(values)].astype(float)
        else:
            scaled = values[rng.permutation(len(values))]
        out[j] = project_mode(scaled, projection) if symmetric else scaled
        if j % 10 == 0:
            progress(f'Generating symmetric spatial nulls: {j+1}/{n}')
    return out


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def null_maps(atlas, template, values, n, rng, data_root, cache_root, seed,
              progress=lambda s: None, cancel=None):
    atlas = Path(atlas)
    bundled_atlas = Path(data_root)/'atlas'/atlas.name
    source = Path(data_root)/'nullMaps'/atlas.stem/(Path(template).stem+'.npz')
    bundled_template = next((p for p in (Path(data_root)/'PETatlas'/Path(template).name,
                                        Path(data_root)/'CELLatlas'/Path(template).name) if p.exists()), None)
    existing = np.empty((0, len(values)))
    if (source.exists() and bundled_atlas.exists() and bundled_template is not None
            and file_hash(atlas) == file_hash(bundled_atlas)
            and file_hash(template) == file_hash(bundled_template)):
        progress(f'Loading NumPy null maps: {Path(template).stem}')
        existing = read_null_npz(source)
        if existing.shape[1] != len(values):
            raise ValueError(f'Original null-map region count mismatch: {source}')
    # Upstream correlations use ALL cached rows, even if Nperm is smaller;
    # regression consumes only the first Nperm rows.
    # Include the inherited matrix and extracted values to prevent stale cache
    # reuse after source maps or extraction conventions change. Counts are not
    # in the key: MATLAB reuses/extends the largest available matrix.
    key = hashlib.sha256((file_hash(atlas)+file_hash(template)+str(seed)+array_digest(existing)+array_digest(values)).encode()).hexdigest()
    destination = Path(cache_root)/(key+'.npz')
    if destination.exists():
        cached = read_null_npz(destination)
        if cached.shape[1] != len(values):
            raise ValueError(f'Cached null-map region count mismatch: {destination}')
        if len(cached) > len(existing):
            existing = cached
    if len(existing) >= n:
        return existing
    generated = generate_spatial_null_maps(atlas, values, n-len(existing), rng, progress, cancel)
    maps = np.vstack([existing, generated])
    destination.parent.mkdir(parents=True, exist_ok=True)
    write_null_npz(destination, maps)
    return maps


def spatial_permutations(result, options, atlas, templates, data_root, cache_root,
                         rng, progress=lambda s: None, cancel=None):
    maps = []
    for i, template in enumerate(templates):
        check_cancel(cancel)
        progress(f'Spatial nulls for template {i+1}/{len(templates)}: {Path(template).name}')
        maps.append(null_maps(atlas, template, result['data_PET'][i], options.permutations,
                              rng, data_root, cache_root, options.seed, progress, cancel))
    t1 = result['T1'] if options.adjust_t1 else None
    data = result['data']
    distributions = []
    if options.metric < 3:
        for i, null in enumerate(maps):
            check_cancel(cancel)
            progress(f'Correlating spatial nulls: {i+1}/{len(maps)}')
            _, details = correlate(data, null, options.metric, t1)
            r = details['corrOrig']
            if options.design == 8:
                r = r.mean(0, keepdims=True)
            distributions.append(r)
    else:
        all_beta = []
        all_r2 = []
        ranks = []
        warned = False
        for j in range(options.permutations):
            check_cancel(cancel)
            beta, details = permutation_correlate(data, np.array([m[j] for m in maps]), 3, t1)
            ranks.append(details['regression_rank'])
            if details['regression_rank'] < details['regression_columns'] and not warned:
                progress('Warning: spatial-null regression is rank-deficient. Individual beta p-values can differ '
                         'between MATLAB and Python because QR pivot choices are sensitive to rounding.')
                warned = True
            all_r2.append(details['rsquare'].ravel())
            all_beta.append(beta.mean(0, keepdims=True) if options.design == 8 else beta)
            if j % 25 == 0:
                progress(f'Spatial regressions: {j+1}/{options.permutations}')
        all_beta = np.array(all_beta)
        distributions = [all_beta[:, :, i].T for i in range(len(maps))]
        r2 = np.array(all_r2)
        result['stats']['null_regression_ranks'] = np.asarray(ranks)
        # Preserve upstream full-model statistic, although GUI discards it.
        count = len(result['res'])
        result['stats']['p_exact_f'] = 1-(np.sum(result['stats']['rsquare'].ravel()[:count] >= r2[:, :count], axis=0)+1)/(max(r2.shape)+1)
    p = np.empty(result['res'].shape)
    for i in range(p.shape[0]):
        for j in range(p.shape[1]):
            null = distributions[j][i]
            observed = result['res'][i, j]
            # MATLAB if(vector) is true only when every element is true.
            p[i, j] = np.nan if np.isnan(observed) or np.isnan(null).all() else (
                (np.sum(np.abs(null) >= abs(observed))+1)/(len(null)+1))
    result['spatial_null_counts'] = [len(m) for m in maps]
    return p, distributions
