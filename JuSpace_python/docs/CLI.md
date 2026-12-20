# Command line and Python API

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
