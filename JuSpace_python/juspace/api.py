"""One-call Python interface using the same pipeline as the desktop GUI."""
from dataclasses import asdict
import glob
from pathlib import Path
from .analysis import DATA_ROOT, run_analysis
from .core import Options
from .imaging import expand_volumes

METRIC_IDS = {'spearman': 1, 'pearson': 2, 'regression': 3}


def image_paths(items, *, expand_4d=True):
    """Accept paths, directories, or globs; preserve explicitly supplied order."""
    if items is None:
        return []
    if isinstance(items, (str, Path)):
        items = [items]
    result = []
    for item in items:
        text = str(item)
        path = Path(text)
        if path.is_dir():
            matches = sorted((p for p in path.iterdir() if p.name.lower().endswith(('.nii','.nii.gz','.img'))), key=lambda p:p.name)
        elif glob.has_magic(text):
            matches = [Path(p) for p in sorted(glob.glob(text))]
        else:
            volume = text.rsplit(',',1)
            base = Path(volume[0]) if len(volume)==2 and volume[1].isdigit() else path
            if not base.is_file():
                raise ValueError(f'Image not found: {text}')
            if base != path:
                result.append(str(base.resolve())+','+volume[1])
                continue
            matches = [path]
        if not matches:
            raise ValueError(f'No images matched: {text}')
        resolved = [str(p.resolve()) for p in matches]
        result.extend(expand_volumes(resolved) if expand_4d else resolved)
    return result


def all_templates():
    return [str(p) for folder in ('PETatlas','CELLatlas')
            for p in sorted((DATA_ROOT/folder).glob('*.nii*'),key=lambda p:p.name)]


def analyze(set1, *, set2=None, templates='all', atlas=None, design=3,
            metric='spearman', permutations=1000, adjust_t1=False, t1=None,
            seed=0, output_dir='outputs', name='JuSpace', progress=print):
    """Run and save an analysis; return its Results dictionary.

    Image inputs accept paths, a sequence of paths, a directory, or glob.
    Explicit file sequences retain their order. Directory/glob inputs use
    case-sensitive filename order; paired designs require corresponding rows.
    Metric can be spearman/pearson/regression or the original integer 1/2/3.
    """
    metric_id = METRIC_IDS.get(metric.lower(), 0) if isinstance(metric,str) else metric
    opts = Options(design, metric_id, permutations, adjust_t1, seed)
    selected = all_templates() if isinstance(templates,str) and templates == 'all' else image_paths(templates,expand_4d=False)
    settings = {'atlas': str(Path(atlas).resolve()) if atlas else str(DATA_ROOT/'atlas/m_labels_Neuromorphometrics.nii'),
                'set1': image_paths(set1), 'set2': image_paths(set2), 'templates':selected,
                'output_dir':str(Path(output_dir).resolve()), 'name':name, 'analysis':asdict(opts)}
    if t1 is not None:
        settings['t1'] = image_paths([t1])[0]
    Path(settings['output_dir']).mkdir(parents=True,exist_ok=True)
    return run_analysis(settings,progress=progress or (lambda text:None))
