"""Examples to import and call after installing JuSpace (no analysis on import).

Groups contain paths to images, not group labels or numeric arrays.
See docs/CLI.md for formats and ordering. Replace sample paths with your data.
"""
import csv
from pathlib import Path
from juspace.api import analyze, image_paths
from juspace.analysis import DATA_ROOT


def selected_templates():
    """Select several PET maps; add cellular maps using the same path format."""
    return [DATA_ROOT/'PETatlas/5HT1a_WAY_HC36.nii',
            DATA_ROOT/'PETatlas/CBF_ASL_MRI.nii',
            DATA_ROOT/'CELLatlas/Glia-Astro.nii']


def selected_maps(group1, group2, output_dir='outputs/selected_maps'):
    """Group arguments may be folders, globs, or lists of image paths."""
    return analyze(group1, set2=group2, design=1, metric='spearman',
                   atlas=DATA_ROOT/'atlas/m_labels_Neuromorphometrics.nii',
                   templates=selected_templates(), permutations=1000,
                   output_dir=output_dir, name='selected_maps', seed=42)


def multiple_atlases(group1, group2=None, atlases=None,
                     templates=None, design=3, output_dir='outputs/multiple_atlases'):
    """Run an independent analysis per atlas and return {atlas_name: Results}.

    analyze() accepts ONE atlas per call. This loop does not pool results or
    correct p-values across atlases. First-time spatial-null generation for a
    new atlas can take time. Design 1/2/5/6 also requires group2.
    """
    if atlases is None:
        atlases = [DATA_ROOT/'atlas/m_labels_Neuromorphometrics.nii',
                   DATA_ROOT/'atlas/Schaefer200_17NW_withSubcortex_PD25.nii']
    if templates is None:
        templates = selected_templates()
    results = {}
    for atlas in atlases:
        atlas = Path(atlas)
        if atlas.stem in results:
            raise ValueError('Atlas filenames must have distinct stems for this example.')
        results[atlas.stem] = analyze(
            group1, set2=group2, atlas=atlas, templates=templates,
            design=design, metric='spearman', permutations=1000,
            adjust_t1=False, seed=42,
            output_dir=Path(output_dir)/atlas.stem, name=atlas.stem)
    return results


def paired_images(before, after, output_dir='outputs/paired'):
    """Explicit corresponding lists: before[i] and after[i] are one subject.

    Example: before=['/study/sub01/pre.nii','/study/sub02/pre.nii'];
             after=['/study/sub01/post.nii','/study/sub02/post.nii'].
    Design 2 computes within-group effect size; use design 6 for differences.
    """
    return analyze(before, set2=after, design=2, metric='pearson',
                   templates=selected_templates(), permutations=1000,
                   output_dir=output_dir, name='paired', seed=42)


def group_from_csv(csv_file):
    """Read a CSV with an 'image' column, retaining its row order.

    Example contents:
        image
        images/sub01.nii
        images/sub02.nii
    Relative paths are resolved against the CSV directory. An optional
    SPM volume suffix such as images/subjects.nii,2 must be quoted in CSV.
    Other columns (e.g. subject_id) are allowed but are not passed to JuSpace.
    """
    csv_file = Path(csv_file).resolve()
    images = []
    with csv_file.open(newline='',encoding='utf-8-sig') as file:
        rows = csv.DictReader(file)
        if 'image' not in (rows.fieldnames or []):
            raise ValueError("CSV must contain an 'image' column.")
        for row in rows:
            entry = row['image'].strip()
            if not entry:
                raise ValueError('CSV contains an empty image path.')
            images.append(str(csv_file.parent/entry))
    if not images:
        raise ValueError('CSV contains no images.')
    return images


def inspect_group(group):
    """Preview the exact file/volume order before an analysis."""
    paths = image_paths(group)
    for number, path in enumerate(paths,1):
        print(f'{number}: {path}')
    return paths
