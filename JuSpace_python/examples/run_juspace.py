"""Example: a single function call runs the same pipeline as the GUI.

See selected_maps_and_groups.py for selected templates, multiple atlases,
paired groups, CSV manifests, and file-order inspection."""
from juspace.api import analyze


def example_analysis(group1, group2=None, output_dir='outputs/example'):
    return analyze(
        group1, set2=group2, templates='all',
        design=1 if group2 else 3, metric='spearman',
        permutations=1000, adjust_t1=False, seed=42,
        output_dir=output_dir, name='example',
    )


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group1',help='First image directory')
    parser.add_argument('--group2',help='Optional second image directory')
    parser.add_argument('--output-dir',default='outputs/example')
    args = parser.parse_args()
    results = example_analysis(args.group1,args.group2,args.output_dir)
    print('Saved:',results['saved_path'])
