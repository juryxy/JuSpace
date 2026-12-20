import nibabel as nib
import numpy as np
from juspace.imaging import mean_time_course, sample_atlas, load_volume, save_regional_image, expand_volumes


def save(path, array, affine=None):
    nib.save(nib.Nifti1Image(np.asarray(array, dtype=np.float64), np.eye(4) if affine is None else affine), path)
    return str(path)


def test_atlas_resampling_uses_affine_and_nearest_neighbour():
    a = nib.Nifti1Image(np.arange(27, dtype=float).reshape(3, 3, 3), np.eye(4))
    affine = np.eye(4)
    affine[0, 3] = 1
    b = nib.Nifti1Image(np.zeros((3, 3, 3)), affine)
    result = sample_atlas(a, b)
    np.testing.assert_array_equal(result[:2], a.get_fdata()[1:])
    assert np.all(result[2] == 0)


def test_regional_missing_and_pet_zero_exclusion(tmp_path):
    atlas = save(tmp_path/'atlas.nii', np.array([1, 1, 1, 2, 2, 2, 0, 0]).reshape(2, 2, 2))
    image = save(tmp_path/'image.nii', np.array([0, 4, np.nan, 2, 4, 6, 100, 100]).reshape(2, 2, 2))
    np.testing.assert_allclose(mean_time_course([image], atlas), [[2, 4]])
    np.testing.assert_allclose(mean_time_course([image], atlas, pet=True), [[4, 4]])
    target = tmp_path/'result.nii'
    save_regional_image(atlas, [1, 2], [4, -2], target)
    values = nib.load(target).get_fdata().ravel()
    np.testing.assert_allclose(values, [4, 4, 4, -2, -2, -2, 0, 0], atol=1e-6)


def test_four_dimensional_volume_selection(tmp_path):
    path = save(tmp_path/'image.nii', np.stack([np.ones((2, 2, 2)), np.full((2, 2, 2), 5)], axis=-1))
    assert expand_volumes([path]) == [path+',1', path+',2']
    np.testing.assert_array_equal(load_volume(path+',2').get_fdata(), 5)


def test_same_size_affine_reuse_is_preserved(tmp_path):
    atlas = save(tmp_path/'atlas.nii', np.array([1, 1, 1, 1, 2, 2, 2, 2]).reshape(2, 2, 2))
    first = save(tmp_path/'a.nii', np.arange(8).reshape(2, 2, 2))
    affine = np.eye(4)
    affine[0, 3] = 1
    second = save(tmp_path/'b.nii', np.arange(8).reshape(2, 2, 2), affine)
    values = mean_time_course([first, second], atlas)
    np.testing.assert_array_equal(values[0], values[1])
