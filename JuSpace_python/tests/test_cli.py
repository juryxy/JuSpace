import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pytest
from juspace.api import image_paths, analyze
from juspace.analysis import DATA_ROOT, load_analysis
from juspace.cli import main


def test_headless_help():
    code = "import sys; from juspace.cli import main\ntry: main(['run','--help'])\nexcept SystemExit as e: assert e.code == 0\nassert 'PySide6' not in sys.modules"
    run = subprocess.run([sys.executable,'-c',code],capture_output=True,text=True)
    assert run.returncode == 0, run.stderr
    assert '--permutations' in run.stdout


def test_invalid_cli_and_conflicting_config(capsys):
    assert main(['run']) == 1
    assert 'Provide --set1' in capsys.readouterr().err
    assert main(['run','--config','missing.json','--design','2']) == 1
    assert 'cannot be combined' in capsys.readouterr().err


def test_image_paths_preserves_explicit_order_and_sorts_directories(tmp_path):
    paths=[tmp_path/name for name in ['z.nii','B.nii','a.nii']]
    for path in paths: path.touch()
    (tmp_path/'ignore.txt').touch()
    assert image_paths(paths,expand_4d=False) == list(map(str,paths))
    assert image_paths(tmp_path,expand_4d=False) == [str(paths[i]) for i in [1,2,0]]
    assert image_paths(str(paths[0])+',2') == [str(paths[0])+',2']
    with pytest.raises(ValueError,match='No images matched'): image_paths(tmp_path/'absent*.nii')


@pytest.mark.skipif(not (DATA_ROOT/'PETatlas').exists(),reason='Assets unavailable')
def test_cli_and_callable_run_same_pipeline(tmp_path,capsys):
    image=str(DATA_ROOT/'PETatlas/CBF_ASL_MRI.nii')
    template=str(DATA_ROOT/'PETatlas/5HT1a_WAY_HC36.nii')
    result=analyze(image,templates=[template],design=3,metric='pearson',
                   permutations=5,output_dir=tmp_path/'api',name='api',progress=None)
    assert main(['run','--set1',image,'--templates',template,'--metric','pearson',
                 '--permutations','5','--output-dir',str(tmp_path/'cli'),'--quiet'])==0
    payload=json.loads(capsys.readouterr().out)
    _,loaded=load_analysis(payload['saved_path'])
    for key in ('res','p_exact','p_exact_fdr_BH'):
        np.testing.assert_array_equal(result[key],loaded[key])
    assert payload['result_shape']==[1,1]
    settings=Path(payload['saved_path']).with_suffix('.json')
    assert main(['run','--config',str(settings),'--quiet'])==0
    saved=json.loads(capsys.readouterr().out)['saved_path']
    assert Path(saved).exists()
