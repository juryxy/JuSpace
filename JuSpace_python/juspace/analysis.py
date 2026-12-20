"""Analysis orchestration, MATLAB interchange, and portable settings."""
from dataclasses import asdict
from datetime import datetime
import csv
import json
import os
from pathlib import Path
import numpy as np
from scipy.io import savemat, loadmat
from .core import Options, compute, fdr_bh, subject_permutations, check_cancel
from .imaging import load_volume, atlas_labels, mean_time_course, save_regional_image
from .spatial import spatial_permutations

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get('JUSPACE_DATA_DIR', PROJECT_ROOT/'data'))


def result_table(result):
    options = result['options']
    metric, design = int(options[1]), int(options[0])
    p_label = 'p_exact' if design in (1, 2, 5, 6) else 'p_exact_spatial'
    coefficient = 'Standardized Beta' if metric == 3 else ("Fisher's z" if design < 4 else "Mean Fisher's z")
    if metric == 1 and design < 4:
        coefficient += ' '  # Literal upstream column label.
    columns = ['PET Map', p_label, 'p_fdr_BH', coefficient]
    if metric != 3:
        columns += [('Spearman rho' if design < 4 else 'Median Spearman rho') if metric == 1
                    else ('Pearson r' if design < 4 else 'Median Pearson r)')]
    columns += ['File Modality' if metric == 1 and design < 4 else 'File', 'PET or cell map']
    res = np.atleast_2d(result['res'])
    raw = result['stats'].get('corrOrig')
    if raw is not None:
        raw = np.atleast_2d(raw)
        if len(raw) > 1 and len(res) == 1:
            raw = np.median(raw, axis=0, keepdims=True)
    p = np.asarray(result['p_exact']).reshape(res.shape)
    q = np.asarray(result['p_exact_fdr_BH']).reshape(res.shape)
    rows = []
    for i, row in enumerate(res):
        for j, value in enumerate(row):
            template = result['filesPET'][j]
            record = [Path(template).stem.split('_')[0], p[i, j], q[i, j], value]
            if metric != 3:
                record += [raw[i, j]]
            record += [result['set1_images'][i], template]
            rows.append(record)
    return columns, rows


def run_analysis(settings, progress=lambda s: None, cancel=None):
    options = Options(**settings['analysis'])
    atlas = str(settings['atlas'])
    set1 = list(settings['set1'])
    set2 = list(settings.get('set2', [])) if options.design in (1, 2, 5, 6) else []
    templates = list(settings['templates'])
    if not templates:
        raise ValueError('Select at least one PET template or cellular marker.')
    if not set1:
        raise ValueError('Select images for the first set.')
    if options.design in (1, 2, 5, 6) and not set2:
        raise ValueError('Select images for the second set.')
    if options.design in (2, 6) and len(set1) != len(set2):
        raise ValueError('Paired designs require the same number of images in each set.')
    output = Path(settings['output_dir'])
    if not output.is_dir():
        raise ValueError('Select an existing save directory.')
    name = settings.get('name', '').strip()
    if not name or Path(name).name != name or any(c in name for c in '<>:"/\\|?*') or name.endswith(('.', ' ')):
        raise ValueError('Enter a valid filename in Name save.')
    atlas_img = load_volume(atlas)
    labels = atlas_labels(atlas_img)
    d1 = mean_time_course(set1, atlas_img, labels, progress=progress, cancel=cancel)
    d2 = mean_time_course(set2, atlas_img, labels, progress=progress, cancel=cancel) if set2 else None
    pet = mean_time_course(templates, atlas_img, labels, pet=True, progress=progress, cancel=cancel)
    t1 = None
    if options.adjust_t1:
        t1_path = settings.get('t1') or str(DATA_ROOT/'mask'/'TPM.nii')+',1'
        t1 = mean_time_course([t1_path], atlas_img, labels, progress=progress, cancel=cancel)
    check_cancel(cancel)
    progress('Computing spatial correlations...')
    result = compute(d1, d2, pet, options, t1)
    rng = np.random.default_rng(options.seed)
    if options.design in (1, 2, 5, 6):
        p, _ = subject_permutations(result, options, rng, progress, cancel)
    else:
        p, _ = spatial_permutations(result, options, atlas, templates, DATA_ROOT,
                                    PROJECT_ROOT/'.null-cache', rng, progress, cancel)
    result.update(p_exact=p, p_exact_fdr_BH=fdr_bh(p), options=options.vector,
                  Nperm=options.permutations, seed=options.seed, atlas=atlas,
                  filesPET=templates, set1_images=set1, set2_images=set2,
                  dir_save=str(output), region_labels=labels, compatibility='JuSpace_v2.1',
                  python_port_version='2.1.0', settings=settings)
    columns, rows = result_table(result)
    result['Resh'] = np.array([columns]+rows, dtype=object)
    check_cancel(cancel)
    progress('Saving results...')
    suffixes = ['ESb', 'ESw', 'mList1', 'List1Each', 'indZ', 'pwDiff', 'looList1', 'List1EachGroupTest']
    metric = ['Spearman', 'Pearson', 'multReg'][options.metric-1]
    perm = 'withExactP' if options.design in (1, 2, 5, 6) else 'withExactSpatialP'
    stamp = datetime.now().astimezone().strftime('%d%b%Y_%H%M%S_%f')
    stem = output/f'{name}_{suffixes[options.design-1]}_{metric}_{perm}_{stamp}'
    save_result(result, str(stem)+'.mat')
    with Path(str(stem)+'.csv').open('w', newline='', encoding='utf-8-sig') as file:
        writer = csv.writer(file, delimiter=';')
        writer.writerow(columns)
        writer.writerows(rows)
    save_settings(settings, str(stem)+'.json')
    if options.design < 4:
        save_regional_image(atlas_img, labels, result['data'][0], str(stem)+'.nii')
    result['saved_path'] = str(stem)+'.mat'
    return result


def save_settings(settings, path):
    Path(path).write_text(json.dumps({'format': 'juspace-python-settings-1', 'settings': settings}, indent=2), encoding='utf-8')


def save_result(result, path):
    payload = {k: v for k, v in result.items() if k not in ('settings', 'saved_path')}
    payload['stats'] = dict(payload['stats'])
    payload['p_exact'] = np.asarray(payload['p_exact']).reshape(1, -1)
    payload['p_exact_fdr_BH'] = np.asarray(payload['p_exact_fdr_BH']).reshape(-1, 1)
    payload['JuSpace_version'] = 'v2.1'
    if 'ind' in payload['stats']:
        payload['stats']['ind'] = np.array(payload['stats']['ind'], dtype=object)
    for key in ('filesPET', 'set1_images', 'set2_images'):
        payload[key] = np.array(payload[key], dtype=object)[:, None]
    savemat(str(path), {'Results': payload, 'python_settings_json': json.dumps(result.get('settings', {}))},
            do_compression=True, long_field_names=True)


def string_list(value):
    return [str(x) for x in np.asarray(value, dtype=object).ravel() if str(x)]


def settings_from_mat(raw, result):
    if 'python_settings_json' in raw:
        return json.loads(str(raw['python_settings_json']))
    if result:
        options = np.asarray(result['options']).ravel()
        settings = {'atlas': str(result['atlas']), 'set1': result['set1_images'], 'set2': result['set2_images'],
                'templates': result['filesPET'], 'output_dir': str(result.get('dir_save', PROJECT_ROOT/'outputs')),
                'name': 'imported_analysis', 'analysis': asdict(Options(int(options[0]), int(options[1]),
                   int(result.get('Nperm', 1000)), bool(options[3]), 0))}
        app = raw.get('app_save', {})
        if isinstance(app, dict):
            settings['name'] = str(app.get('NameSaveField', {}).get('Value', settings['name']))
            settings['view'] = {'scatter': str(app.get('SwitchScatter', {}).get('Value', '')) == 'Scatter plot',
                                'rank': bool(app.get('RankPlotCheckBox', {}).get('Value', False)), 'fdr': False}
            for control, key in [('xaxisList', 'x_indices'), ('yaxisList', 'y_indices')]:
                box = app.get(control, {})
                items = string_list(box.get('Items', []))
                selected = string_list(box.get('Value', []))
                settings['view'][key] = [i for i, item in enumerate(items) if item in selected]
        return settings
    app = raw.get('app_save', raw.get('analysisData'))
    if not isinstance(app, dict):
        raise ValueError('MAT file contains neither Results nor recognized JuSpace settings.')
    def field(name, attribute='Value', default=''):
        item = app.get(name, {})
        return item.get(attribute, default) if isinstance(item, dict) else default
    atlas_value = str(field('AtlasDropDown'))
    atlas = str(DATA_ROOT/'atlas'/atlas_value)
    design_text = str(field('AnalysisDropDown'))
    design = int(design_text.split(')')[0]) if ')' in design_text else 0
    metrics = ['Spearman', 'Pearson', 'Multiple Linear Regression']
    selected = str(field('MetricsListBox'))
    templates = [str(DATA_ROOT/folder/name) for control, folder in [('NeuroTemplateListBox', 'PETatlas'),
                 ('CellularMarkerListBox', 'CELLatlas')] for name in string_list(field(control, default=[]))]
    return {'atlas': atlas, 'set1': string_list(field('FirstSetListBox', 'Items', [])),
            'set2': string_list(field('SecondSetListBox', 'Items', [])), 'templates': templates,
            'output_dir': str(field('SaveDirLabel', 'Text')), 'name': str(field('NameSaveField')),
            'analysis': {'design': design, 'metric': metrics.index(selected)+1 if selected in metrics else 0,
                         'permutations': int(field('PermutationsField', default=1000)),
                         'adjust_t1': bool(field('T1CheckBox', default=False)), 'seed': 0}}


def load_analysis(path):
    if Path(path).suffix.lower() == '.json':
        payload = json.loads(Path(path).read_text(encoding='utf-8'))
        if payload.get('format') != 'juspace-python-settings-1':
            raise ValueError('Unrecognized settings format.')
        return payload['settings'], None
    raw = loadmat(path, simplify_cells=True)
    result = raw.get('Results')
    if not isinstance(result, dict) or 'options' not in result:
        result = None
    if result is not None:
        for key in ('filesPET', 'set1_images', 'set2_images'):
            result[key] = string_list(result.get(key, []))
        m = len(result['filesPET'])
        for key in ('res', 'p_exact', 'p_exact_fdr_BH'):
            result[key] = np.asarray(result[key]).reshape(-1, m)
        for key in ('res_ind', 'corrOrig', 'p_ind'):
            if key in result['stats']:
                result['stats'][key] = np.asarray(result['stats'][key]).reshape(-1, m)
        regions = np.asarray(result['data_PET']).size//m
        for key in ('data', 'data_set1', 'data_set2', 'data_PET', 'T1'):
            value = np.asarray(result.get(key, []))
            if value.dtype.kind in 'US' or not value.size:
                result[key] = np.empty((0, regions))
            else:
                result[key] = value.reshape(-1, regions)
    settings = settings_from_mat(raw, result)
    if result is not None:
        result['settings'] = settings
        result['saved_path'] = str(path)
    return settings, result
