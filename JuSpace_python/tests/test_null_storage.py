import json
from pathlib import Path
import numpy as np
import pytest
from scipy.io import savemat
from juspace.null_storage import convert_mat, read_null_npz, write_null_npz, array_digest
from juspace.spatial import null_maps
from juspace.analysis import DATA_ROOT, PROJECT_ROOT


def test_conversion_is_bitwise_and_removes_source_only_after_verification(tmp_path):
    values = np.array([[0., -0., np.nan, np.inf], [1., -2., 3., 4.]], dtype=np.float64)
    source = tmp_path/'source.mat'
    savemat(source, {'data_permuted': values})
    report = convert_mat(source, remove_source=True)
    assert not source.exists()
    restored = read_null_npz(source.with_suffix('.npz'), report['source_git_sha'])
    assert array_digest(restored) == array_digest(values)
    assert report['bitwise_equal']


def test_bad_source_hash_preserves_source(tmp_path):
    source = tmp_path/'source.mat'
    savemat(source, {'data_permuted': np.ones((3,4))})
    with pytest.raises(ValueError, match='checksum'):
        convert_mat(source, expected_source_sha='wrong', remove_source=True)
    assert source.exists() and not source.with_suffix('.npz').exists()


def test_npz_cache_reused_and_extended_without_matlab(monkeypatch,tmp_path):
    root = tmp_path/'data'
    (root/'atlas').mkdir(parents=True)
    (root/'PETatlas').mkdir()
    atlas = root/'atlas/a.nii'; atlas.write_bytes(b'atlas content')
    template = root/'PETatlas/t.nii'; template.write_bytes(b'template content')
    original = np.arange(12.).reshape(3,4)
    write_null_npz(root/'nullMaps/a/t.npz', original)
    calls = []
    def generate(atlas,values,n,*args,**kwargs):
        calls.append(n)
        return np.full((n,4), 99.)
    monkeypatch.setattr('juspace.spatial.generate_spatial_null_maps',generate)
    import scipy.io
    monkeypatch.setattr(scipy.io,'loadmat',lambda *args,**kwargs: pytest.fail('Analysis tried reading a MAT null file'))
    def request(n):
        return null_maps(atlas,template,np.arange(4.),n,np.random.default_rng(0),root,tmp_path/'cache',0)
    np.testing.assert_array_equal(request(2),original)
    extended = request(5)
    np.testing.assert_array_equal(extended[:3],original)
    assert calls == [2]
    np.testing.assert_array_equal(request(1),extended)
    assert calls == [2]


@pytest.mark.skipif(not (DATA_ROOT/'nullMaps').exists(),reason='Bundle not installed')
def test_installed_bundle_contains_only_verified_npz():
    entries = json.loads((PROJECT_ROOT/'assets-manifest.json').read_text())
    nulls = [entry for entry in entries if entry['path'].startswith('nullMaps/')]
    assert len(nulls) == 71
    for entry in nulls:
        old = DATA_ROOT/entry['path']
        assert not old.exists()
        values = read_null_npz(old.with_suffix('.npz'), entry['sha'])
        assert values.shape == (1000,119)
