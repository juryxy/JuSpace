# Command line and Python API

## Group formats and selecting maps/atlases in Python

See [selected_maps_and_groups.py](../examples/selected_maps_and_groups.py) for callable examples. Importing it does not start an analysis. Run the snippets below from the `JuSpace_python` folder using its environment.

`set1` and `set2` contain image paths, not group names, subject IDs, CSV filenames, or numeric arrays. Supported forms:

```python
from pathlib import Path
from juspace.api import analyze, image_paths

# A folder: immediate .nii, .nii.gz, and .img files, sorted by filename.
group1 = Path('/study/controls')
# A glob: restrict which files to include; folders are not searched recursively.
group2 = '/study/patients/*_fALFF.nii'
# An explicit list: preserve this exact order (str and Path are accepted).
ordered = ['/study/sub01.nii', Path('/study/sub02.nii')]
# A 4D NIfTI: expands automatically into ordered 3D volumes.
volumes = '/study/subjects_4d.nii.gz'
# Select individual volumes explicitly; suffix indices are ONE-based.
subset = ['/study/subjects_4d.nii,1', '/study/subjects_4d.nii,4']
print(image_paths(group1))  # preview the final ordering
```

Use NIfTI `.nii`/`.nii.gz` or Analyze `.img` images (with their matching `.hdr`). Images must already be registered to the atlas coordinate space; JuSpace samples the atlas on the image grid but does not perform registration. Use forward slashes (`C:/study/group1`) or raw strings (`r'C:\study\group1'`) for Windows paths. Relative paths resolve from your working directory. Each selected 3D volume is treated as an image/observation; a time-series volume is not automatically a subject.

Between-group designs 1 and 5 accept different group sizes. Paired designs 2 and 6 require equal image counts and corresponding subject order; filenames/IDs are not matched automatically. Supply explicit lists to guarantee pairing. Design 1 needs at least two images per group; design 2 needs at least two pairs; design 5 needs at least two images in each group; group-level designs 6 and 8 need at least two images in set 1; leave-one-out design 7 needs at least three. Designs 3, 4, 7, and 8 use only set 1.

### Multiple selected PET/cellular maps in one analysis

```python
from juspace.analysis import DATA_ROOT
from examples.selected_maps_and_groups import selected_maps

results = selected_maps('/study/controls', '/study/patients')
# Equivalent explicit selection:
maps = [DATA_ROOT/'PETatlas/5HT1a_WAY_HC36.nii',
        DATA_ROOT/'PETatlas/CBF_ASL_MRI.nii',
        DATA_ROOT/'CELLatlas/Glia-Astro.nii']
results = analyze('/study/controls', set2='/study/patients', design=1,
                  templates=maps, metric='spearman', output_dir='outputs/subset')
```

`templates` selects reference maps (PET, cellular/mRNA, or custom 3D maps). It is distinct from `atlas`, which selects the regional parcellation. You may mix PET and cellular maps, supply a template folder/glob, or use `templates='all'`. Templates are image paths, not just receptor names. Explicit lists preserve column order. Multiple regression fits selected templates jointly; selecting many collinear maps can lead to the documented rank-deficiency limitation.

### Multiple parcellation atlases

`analyze()` accepts one atlas path per run, not a list. Use the example loop for separate runs and separate output folders:

```python
from examples.selected_maps_and_groups import multiple_atlases
from juspace.analysis import DATA_ROOT

results_by_atlas = multiple_atlases(
    '/study/controls', '/study/patients', design=1,
    atlases=[DATA_ROOT/'atlas/m_labels_Neuromorphometrics.nii',
             DATA_ROOT/'atlas/Schaefer200_17NW_withSubcortex_PD25.nii'],
    templates=maps, output_dir='outputs/atlas_comparison')
for atlas_name, result in results_by_atlas.items():
    print(atlas_name, result['saved_path'])
```

For a set-1-only spatial analysis, omit group2 and use `design=3` (the helper's default). Custom atlases must be 3D label images with distinct region IDs and zero background, not probabilistic 4D maps. Spatial-null generation additionally requires a supported atlas geometry; see compatibility notes. Null matrices are atlas-specific; a new atlas can require time-consuming generation. These runs do not pool regions or apply a correction across atlases; reported BH correction is within each run.

### Paired lists and CSV group manifests

```python
from examples.selected_maps_and_groups import paired_images, group_from_csv

before = ['/study/sub01/pre.nii', '/study/sub02/pre.nii']
after = ['/study/sub01/post.nii', '/study/sub02/post.nii']
results = paired_images(before, after)

# CSV columns: image (required), subject_id (optional), etc.
# Load the CSV into an ordered path list before passing it to analyze().
controls = group_from_csv('/study/controls.csv')
patients = group_from_csv('/study/patients.csv')
results = analyze(controls, set2=patients, design=1,
                  templates=maps, output_dir='outputs/from_csv')
```

The CSV helper preserves row order and resolves relative image paths against the CSV folder. A CSV is not accepted directly by `analyze()`. CSV paths containing commas, including SPM volume suffixes, must be quoted, e.g. `"images/subjects.nii,2"`. For paired CSV files, ensure both files list the same subjects in the same order.

## Command-line arguments

Run `juspace run --help` after activating the project environment. Without activation, replace `juspace` with `.\launch.bat` on Windows or `./launch.sh` on macOS/Linux. Calling any launcher without arguments opens the GUI.

| Argument | Meaning / default |
|---|---|
| `--set1` | Required first image set: one or more files, directories, or quoted globs |
| `--set2` | Second set for designs 1, 2, 5, and 6 |
| `--design` | Original computing option 1–8; default 3 |
| `--metric` | `spearman` (default), `pearson`, or `regression` |
| `--templates` | Files/directories/globs, or `all` (default: all 71) |
| `--atlas` | Atlas NIfTI; default Neuromorphometrics |
| `--permutations` | Default 1000 |
| `--adjust-t1` | Enable T1 adjustment |
| `--t1` | Optional custom T1 image, including a volume suffix |
| `--seed` | Python random seed; default 0 |
| `--output-dir` | Created if absent; default `outputs` |
| `--name` | Result filename prefix; default `JuSpace` |
| `--quiet` | Suppress progress messages |
| `--config` | Saved GUI/CLI JSON settings; replaces other analysis flags |

## Computing options

1. Effect size between groups.
2. Effect size within group (paired inputs).
3. Mean of set 1.
4. Each image in set 1.
5. Individual z-scores of set 1 relative to set 2.
6. Pair-wise differences of set 1 minus set 2.
7. Leave-one-out z-scores within set 1.
8. Group test of set 1 correlations against the null distribution.

Directory/glob inputs use case-sensitive filename order. Explicit file lists retain their supplied order. Paired designs 2 and 6 require equal counts and corresponding rows; the application does not infer participant pairing. 4D images expand into ordered volumes. Use quoted paths when they contain spaces.

Replay settings: `juspace run --config "/path/to/settings.json"`. Only `--quiet` may accompany `--config`; the file supplies all analysis options and the output location. Paths in saved settings must exist on the current computer.

Progress is written to stderr. On success stdout contains JSON with `saved_path` and `result_shape`; exit status is zero. Invalid inputs return a nonzero status; interruption returns 130. MAT/CSV/JSON outputs are saved with timestamps, plus NIfTI for designs 1–3.

## Function call

`from juspace.api import analyze` accepts the same options as keyword arguments: `set2`, `templates`, `atlas`, `design`, `metric`, `permutations`, `adjust_t1`, `t1`, `seed`, `output_dir`, `name`, and `progress`. Pass `progress=None` to silence progress or a callable to receive messages. The return value is the full Results dictionary, including `res`, `stats`, `p_exact`, `p_exact_fdr_BH`, and `saved_path`.

The [example](../examples/run_juspace.py) exposes `example_analysis(group1, group2=None, output_dir="outputs/example")`. From an activated environment:

```sh
python examples/run_juspace.py /path/to/Group1 --group2 /path/to/Group2 --output-dir /path/to/results
```

If the second group is omitted, the example uses design 3; otherwise it uses design 1. Pass ordered lists to `analyze` when explicit subject ordering or a subset is needed.

Python and MATLAB seeds do not generate identical random draws. Existing spatial-null caches are reused; correlation tests use every cached row, while regression uses the requested count. See [compatibility notes](../COMPATIBILITY.md).
