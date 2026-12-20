"""Lossless, one-time conversion of upstream null maps to native NumPy files.

MAT support is confined to this installer/migration module. Analysis only
opens NPZ files and does not need the original MATLAB null-map files.
"""
import hashlib
import json
from pathlib import Path
import numpy as np


def array_digest(values):
    values = np.asarray(values)
    prefix = json.dumps([values.dtype.str, list(values.shape)]).encode()
    return hashlib.sha256(prefix+values.tobytes(order='C')).hexdigest()


def read_null_npz(path, expected_source_sha=None):
    with np.load(path, allow_pickle=False) as archive:
        values = archive['data_permuted']
        if values.ndim != 2 or values.dtype.kind not in 'fiu':
            raise ValueError(f'Invalid null-map matrix: {path}')
        if 'array_sha256' in archive and str(archive['array_sha256']) != array_digest(values):
            raise ValueError(f'Null-map data checksum mismatch: {path}')
        if expected_source_sha is not None:
            if 'source_git_sha' not in archive or str(archive['source_git_sha']) != expected_source_sha:
                raise ValueError(f'Null-map source version mismatch: {path}')
        return values


def write_null_npz(path, values, **metadata):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.npz.part')
    values = np.asarray(values)
    with temporary.open('wb') as file:
        np.savez_compressed(file, data_permuted=values, array_sha256=array_digest(values), **metadata)
    restored = read_null_npz(temporary)
    if array_digest(restored) != array_digest(values):
        raise ValueError(f'Null-map write verification failed: {path}')
    temporary.replace(path)


def convert_mat(source, destination=None, expected_source_sha=None, remove_source=False):
    from scipy.io import loadmat
    source = Path(source)
    destination = Path(destination) if destination is not None else source.with_suffix('.npz')
    if source.resolve() == destination.resolve():
        raise ValueError('Source and destination must be different files.')
    content = source.read_bytes()
    source_sha = hashlib.sha1(f'blob {len(content)}\0'.encode()+content).hexdigest()
    if expected_source_sha is not None and source_sha != expected_source_sha:
        raise ValueError(f'Upstream checksum mismatch: {source}')
    values = loadmat(source)['data_permuted']
    if values.ndim != 2 or values.dtype.kind not in 'fiu':
        raise ValueError(f'Invalid MATLAB null maps: {source}')
    write_null_npz(destination, values, source_git_sha=source_sha, conversion_format='juspace-null-npz-1')
    restored = read_null_npz(destination, source_sha)
    if array_digest(restored) != array_digest(values):
        raise ValueError('Conversion changed null-map values, dtype, or row/column order.')
    report = {'source': source.name, 'destination': destination.name, 'shape': list(values.shape),
              'dtype': str(values.dtype), 'source_git_sha': source_sha,
              'array_sha256': array_digest(values), 'bitwise_equal': True}
    if remove_source:
        source.unlink()
    return report
