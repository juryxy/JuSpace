import numpy as np
import nibabel as nib
from juspace.core import Options, compute
from juspace.spatial import generate_spatial_null_maps, project_mode, spatial_permutations, center_of_mass_my, spatial_correlation
from scipy.spatial.distance import cdist


def test_mode_merges_equal_values_and_ignores_zero():
    counts = np.array([[2, 2, 3], [3, 3, 0]])
    np.testing.assert_array_equal(project_mode(np.array([1., 1., 2.]), counts), [1, 1])
    np.testing.assert_array_equal(project_mode(np.array([0., 4., 2.]), counts), [2, 4])


def test_nonpositive_branch_preserves_index_values(tmp_path):
    atlas = np.zeros((4, 4, 4))
    atlas[:2, :2] = 1
    atlas[:2, 2:] = 2
    atlas[2:, :2] = 3
    atlas[2:, 2:] = 4
    path = tmp_path/'atlas.nii'
    nib.save(nib.Nifti1Image(atlas, np.eye(4)), path)
    # Constant values -> NaN autocorrelation -> index-valued source branch.
    maps = generate_spatial_null_maps(path, np.full(4, 99.), 7, np.random.default_rng(3))
    assert np.isin(maps, [1, 2, 3, 4]).all()
    np.testing.assert_array_equal(maps[:, 0], maps[:, 2])
    np.testing.assert_array_equal(maps[:, 1], maps[:, 3])


def test_spatial_uses_raw_null_and_all_cached_rows(monkeypatch, tmp_path):
    rng = np.random.default_rng(5)
    a, pet = rng.normal(size=(3, 20)), rng.normal(size=(2, 20))
    maps = [rng.normal(size=(11, 20)), rng.normal(size=(11, 20))]
    def fake_null(atlas, template, *args, **kwargs):
        return maps[int(template)]
    monkeypatch.setattr('juspace.spatial.null_maps', fake_null)
    opts = Options(8, 2, 3)
    result = compute(a, None, pet, opts)
    p, dist = spatial_permutations(result, opts, 'atlas', ['0', '1'], tmp_path, tmp_path, rng)
    for j in range(2):
        expected = np.mean([[np.corrcoef(row, null)[0, 1] for null in maps[j]] for row in a], axis=0)
        np.testing.assert_allclose(dist[j][0], expected)
        assert p[0, j] == (np.sum(abs(expected) >= abs(result['res'][0, j]))+1)/12


def test_positive_autocorrelation_smoothing_and_symmetry(tmp_path):
    volume = np.zeros((6, 6, 8))
    for x in range(3):
        for y in range(3):
            volume[x, y*2:(y+1)*2, 1:7] = x*3+y+1
    volume[3:] = np.where(volume[:3][::-1] > 0, volume[:3][::-1]+9, 0)
    path = tmp_path/'atlas.nii'
    nib.save(nib.Nifti1Image(volume, np.eye(4)), path)
    values = np.tile(np.arange(1., 10.), 2)
    coords = np.array([center_of_mass_my(volume == label) for label in range(1, 10)])
    distance = cdist(coords, coords)
    target = spatial_correlation(distance, values[:9])
    assert target > 0
    maps = generate_spatial_null_maps(path, values, 5, np.random.default_rng(42))
    assert maps.shape == (5, 18)
    assert np.isfinite(maps).all()
    np.testing.assert_array_equal(maps[:, :9], maps[:, 9:])
    np.testing.assert_allclose(maps.min(1), 1)
    np.testing.assert_allclose(maps.max(1), 9)
    assert all(spatial_correlation(distance, row[:9]) >= target-1e-12 for row in maps)
