"""NIfTI/Analyze loading and nearest-neighbour atlas sampling."""
from pathlib import Path
import numpy as np
import nibabel as nib
from .core import check_cancel


def load_volume(path):
    path = str(path)
    volume = None
    if ',' in path and path.rsplit(',', 1)[1].isdigit():
        path, index = path.rsplit(',', 1)
        volume = int(index)-1
    image = nib.load(path)
    if len(image.shape) == 4:
        if volume is None:
            if image.shape[3] != 1:
                raise ValueError(f'Select a volume using filename,1 for 4D data: {path}')
            volume = 0
        if not 0 <= volume < image.shape[3]:
            raise ValueError(f'Volume index out of range: {path},{volume+1}')
        image = nib.Nifti1Image(np.asarray(image.dataobj[..., volume]), image.affine)
    if len(image.shape) != 3:
        raise ValueError(f'Expected a 3D image: {path}')
    return image


def expand_volumes(paths):
    expanded = []
    for path in paths:
        image = nib.load(path)
        expanded.extend([f'{path},{i+1}' for i in range(image.shape[3])] if len(image.shape) == 4 else [path])
    return expanded


def atlas_labels(image):
    labels = np.unique(image.get_fdata())
    return labels[np.isfinite(labels) & (labels != 0)]


def sample_atlas(atlas, target):
    """SPM voxel-center mapping, order zero; outside atlas support is zero."""
    transform = np.linalg.inv(atlas.affine) @ target.affine
    coords = np.indices(target.shape, dtype=float).reshape(3, -1)
    coords = transform[:3, :3] @ coords + transform[:3, 3, None]
    # SPM SLICE_0 rounds first, then bounds-checks the integer indices.
    # The .05 tolerance belongs to SPM's trilinear sampler, not order zero.
    shape = np.array(atlas.shape)[:, None]
    indices = np.floor(coords+.5).astype(np.int64)
    valid = ((indices >= 0) & (indices < shape)).all(0)
    sampled = np.zeros(coords.shape[1])
    sampled[valid] = atlas.get_fdata()[tuple(indices[:, valid])]
    return sampled.reshape(target.shape)


def mean_time_course(paths, atlas, labels=None, pet=False, progress=lambda s: None, cancel=None):
    atlas = load_volume(atlas) if isinstance(atlas, (str, Path)) else atlas
    labels = atlas_labels(atlas) if labels is None else labels
    out = np.empty((len(paths), len(labels)))
    roi = None
    previous_shape = None
    for i, path in enumerate(paths):
        check_cancel(cancel)
        progress(f'Extracting regions: {Path(str(path)).name} ({i+1}/{len(paths)})')
        image = load_volume(path)
        # v2.1 reuses the first resampled atlas while dimensions stay equal.
        if roi is None or image.shape != previous_shape:
            roi = sample_atlas(atlas, image)
            previous_shape = image.shape
        values = image.get_fdata().ravel()
        roi_flat = np.sign(roi.ravel())*np.floor(np.abs(roi.ravel())+.5)
        for j, label in enumerate(labels):
            rounded = np.sign(label)*np.floor(abs(label)+.5)
            region = values[roi_flat == rounded]
            region = region[~np.isnan(region)]
            if pet:
                region = region[region != 0]
            out[i, j] = region.mean() if len(region) else np.nan
    return out


def save_regional_image(atlas, labels, values, path):
    atlas = load_volume(atlas) if isinstance(atlas, (str, Path)) else atlas
    regions = atlas.get_fdata()
    out = np.zeros(atlas.shape, np.float64)
    for label, value in zip(labels, np.asarray(values).ravel(), strict=True):
        out[regions == label] = value
    header = atlas.header.copy()
    header.set_data_dtype(np.float32)
    # SPM writes float32 raw values divided by pinfo(1)=.001, then records
    # that scale in the header. Set it after construction (NiBabel clears
    # inherited scaling in its image constructor).
    image = nib.Nifti1Image((out/.001).astype(np.float32), atlas.affine, header)
    image.header.set_slope_inter(.001, 0)
    nib.save(image, str(path))
