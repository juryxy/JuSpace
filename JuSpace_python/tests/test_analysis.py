from dataclasses import asdict
from pathlib import Path
import numpy as np
import nibabel as nib
import pytest
from juspace.analysis import DATA_ROOT, run_analysis, load_analysis, save_settings
from juspace.core import Options


@pytest.mark.skipif(not (DATA_ROOT/'PETatlas').exists(), reason='Original asset bundle not installed')
def test_full_image_analysis_mat_csv_nifti_and_settings_roundtrip(tmp_path):
    settings = {'atlas': str(DATA_ROOT/'atlas/m_labels_Neuromorphometrics.nii'),
                'set1': [str(DATA_ROOT/'PETatlas/CBF_ASL_MRI.nii')], 'set2': [],
                'templates': [str(DATA_ROOT/'PETatlas/5HT1a_WAY_HC36.nii')],
                'output_dir': str(tmp_path), 'name': 'integration',
                'analysis': asdict(Options(3, 1, 5, True))}
    result = run_analysis(settings)
    path = Path(result['saved_path'])
    restored_settings, restored = load_analysis(path)
    assert restored_settings == settings
    for key in ('res', 'p_exact', 'p_exact_fdr_BH', 'data', 'data_PET', 'T1'):
        np.testing.assert_array_equal(restored[key], result[key])
    assert Path(str(path)[:-4]+'.csv').exists()
    assert Path(str(path)[:-4]+'.json').exists()
    derived = nib.load(str(path)[:-4]+'.nii')
    assert derived.shape == nib.load(settings['atlas']).shape
    assert result['spatial_null_counts'] == [1000]
    saved_settings, no_result = load_analysis(str(path)[:-4]+'.json')
    assert no_result is None and saved_settings == settings


def test_invalid_settings_fail_before_output(tmp_path):
    with pytest.raises(ValueError, match='at least one PET'):
        run_analysis({'analysis': asdict(Options(3, 1)), 'atlas': '', 'set1': [], 'templates': []})
    assert not list(tmp_path.iterdir())
