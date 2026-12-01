"""Shared manifest selection for experiment commands."""
import csv
from pathlib import Path

from . import select_samples
from .runtime import digest
from .scaling import presentation_info

FAMILIES = {'torus_gauss': ('Gaussian torus', '1'), 'torus_uni': ('Uniform torus', '1'),
            'gauss_clust': ('Gaussian clusters', '0'), 'gauss_clust5': ('Five Gaussian clusters', '0'), 'S2': ('Sphere', '2'),
            'immuno': ('Immune cells', '1')}


def select_inputs(manifest, sizes, families, *, all_immune=False):
    with manifest.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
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
