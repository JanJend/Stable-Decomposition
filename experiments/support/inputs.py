"""Shared manifest selection for experiment commands."""
import csv
from pathlib import Path

from . import select_samples
from .runtime import digest
from .scaling import presentation_info

FAMILIES = {'torus_gauss': ('Gaussian torus', '1'), 'torus_uni': ('Uniform torus', '1'),
            'gauss_clust': ('Gaussian clusters', '0'), 'gauss_clust5': ('Five Gaussian clusters', '0'), 'S2': ('Sphere', '2'),
            'immuno': ('Immune cells', '1')}
LARGE_DATASET_MIN_POINTS = 20000


def prepared_rows(rows, manifest):
    """Default selections omit external inputs that have not been generated yet."""
    return [row for row in rows if row.get('distribution') != 'external'
            or (manifest.parent / row['scc']).is_file()]


def benchmark_samples(manifest, sizes, *, families=None, datasets=None, all_immune=False,
                      include_large_immune=False, exclude_datasets=()):
    """Use identical input selection for build policy and actual measurements."""
    with manifest.open(newline='') as stream:
        rows = [row for row in csv.DictReader(stream) if row['dataset'] not in exclude_datasets]
    available = prepared_rows(rows, manifest)
    samples = select_samples(available, sizes, include_large_immune=include_large_immune)
    if all_immune:
        samples = [row for row in samples if row['family'] != 'immuno']
        samples.extend(row for row in available if row['family'] == 'immuno')
    if datasets is not None:
        missing = set(datasets) - {row['dataset'] for row in rows}
        if missing:
            raise ValueError(f'Unknown datasets: {sorted(missing)}')
        samples = [row for row in rows if row['dataset'] in datasets]
    if families is not None:
        samples = [row for row in samples if row['family'] in families]
    samples.sort(key=lambda row: (int(row['n_points']), row['family'], int(row['homology']), row['seed'], row['dataset']))
    if not samples:
        raise ValueError('No manifest inputs match POINT_COUNTS and FAMILIES')
    return samples


def needs_large_dataset_build(samples):
    """Conservative benchmark policy; point count is not a memory guarantee."""
    return any(int(row['n_points']) >= LARGE_DATASET_MIN_POINTS for row in samples)


def select_inputs(manifest, sizes, families, *, all_immune=False):
    with manifest.open(newline='') as stream:
        rows = prepared_rows(list(csv.DictReader(stream)), manifest)
    selected = select_samples(rows, sizes)
    if all_immune and 'immuno' in families:
        selected = [row for row in selected if row['family'] != 'immuno']
        selected += [row for row in rows if row['family'] == 'immuno']
    inputs = []
    for row in selected:
        family = row['family']
        if (family not in families or row['homology'] != FAMILIES[family][1]
                or (family != 'immuno' and row['seed'] != '1')):
            continue
        inputs.append(dict(row, input=str((manifest.parent / row['scc']).resolve())))
    for family in families:
        targets = {int(row['target_points']) for row in inputs if row['family'] == family}
        if not (family == 'immuno' and all_immune) and set(sizes) - targets:
            raise ValueError(f'Missing {family} sample-1 inputs at target sizes {sorted(set(sizes) - targets)}')
        if not targets:
            raise ValueError(f'No inputs for {family}')
    return sorted(inputs, key=lambda row: (int(row['target_points']), families.index(row['family']), row['dataset']))


def inspect_input(sample):
    path = Path(sample['input'])
    if sample.get('generation_status', 'ok') != 'ok' or not path.is_file():
        raise ValueError(f'Missing or ungenerated input: {path}')
    checksum = digest(path)
    if sample.get('scc_sha256', checksum) != checksum:
        raise ValueError(f'SCC differs from shared manifest: {path}')
    g, r, sides = presentation_info(path, per_axis=True)
    sample.update(input_sha256=checksum, generators=g, relations=r, bounding_box_sides=sides)
    return sample
