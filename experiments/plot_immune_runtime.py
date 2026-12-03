#!/usr/bin/env python3
"""Recreate the paper's immune runtime figure from completed CSV results only."""
import argparse
import csv
import json
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, NullLocator

from support import HERE, ROOT
from support.immune_runtime import PAPER_INPUTS
from support.runtime import digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, help='Base CSV; default depends on the selected measurement campaign')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'output/figures')
    parser.add_argument('--extend-hypoxic', action='store_true',
                        help='Add the 5120/10240-point Region 1 samples and full 21124-point Region 2; retain failed cases as gaps')
    parser.add_argument('--region2-low-memory', action='store_true',
                        help='With --extend-hypoxic, use the completed low-memory Region 2 rerun and label the build change')
    parser.add_argument('--uniform-low-memory', action='store_true',
                        help='Combine the ten-input low-memory rerun with the matching Region 2 run; require one executable throughout')
    args = parser.parse_args()
    if args.uniform_low_memory and args.region2_low_memory:
        parser.error('--uniform-low-memory and --region2-low-memory select different campaigns')
    if args.uniform_low_memory:
        args.extend_hypoxic = True
    if args.region2_low_memory and not args.extend_hypoxic:
        parser.error('--region2-low-memory requires --extend-hypoxic')
    base_run = ('immune_paper_to10240_lowmem_noguard_eps1_5_10_threads12' if args.uniform_low_memory
                else 'immune_paper_eps1_5_10_threads12')
    args.input = args.input or HERE / 'results' / base_run / 'results.csv'
    inputs = [args.input]
    expected_inputs = list(PAPER_INPUTS)
    if args.extend_hypoxic:
        region2_run = ('immune_region2_21124_lowmem_noguard_eps1_5_10_threads12'
                       if args.region2_low_memory or args.uniform_low_memory
                       else 'immune_region2_21124_eps1_5_10_threads12')
        extension_runs = [region2_run] if args.uniform_low_memory else [
            'immune_region1_5120_eps1_5_10_threads12',
            'immune_region1_10240_eps1_5_10_threads12', region2_run]
        inputs += [HERE / 'results' / name / 'results.csv' for name in extension_runs]
        expected_inputs += [
            ('LargeHypoxicRegion_subsample_5120', 5120, 20623, '0fd66f3fd8ce1248ee45d4452ce6d21448c5a11119feb08bac75aefb0fbae8ba'),
            ('LargeHypoxicRegion_subsample_10240', 10240, 39950, '7c4059d846d7b55539b7c768e24b8e03339c121b4ca15c9e058a9770be540b2e'),
            ('LargeHypoxicRegion2', 21124, 70039, '23362c872da95ffed32a4fc8a84d073fbb637f6fb3c20355f57e3e1cc4ce1225'),
        ]
    rows = []
    for source in inputs:
        with source.open(newline='') as stream:
            rows.extend(csv.DictReader(stream))
    expected = {(name, p) for name, _, _, _ in expected_inputs for p in (1, 5, 10)}
    assert len(rows) == len(expected) and {(r['dataset'], float(r['epsilon_percent'])) for r in rows} == expected
    if args.region2_low_memory:
        config = json.loads((inputs[-1].parent / 'run.json').read_text())['configuration']
        assert config['relation_reducers'] == 'streamed/bounded' and config['threads'] == 12
        assert digest(inputs[-1].parent / 'lopper') == config['pruning_sha256']
        region2 = [r for r in rows if r['dataset'] == 'LargeHypoxicRegion2']
        assert len(region2) == 3 and all(r['status'] == 'ok' for r in region2)
        assert {r['pruning_sha256'] for r in region2} == {config['pruning_sha256']}
        earlier = [r for r in rows if r['dataset'] != 'LargeHypoxicRegion2']
        assert len({r['pruning_sha256'] for r in earlier}) == 1, 'Earlier executables differ across runs'
        assert earlier[0]['pruning_sha256'] != config['pruning_sha256'], 'Expected the distinct low-memory build'
    else:
        assert len({r['pruning_sha256'] for r in rows}) == 1, 'Executables differ across runs'
    if args.uniform_low_memory:
        configs = [json.loads((source.parent / 'run.json').read_text())['configuration'] for source in inputs]
        for source, config in zip(inputs, configs):
            assert config['relation_reducers'] == 'streamed/bounded' and config['threads'] == 12
            assert config['repeats'] == 1 and config['memory_mb'] == config['timeout'] == 0
            assert config['epsilon_percents'] == [1, 5, 10] and config['variants'] == ['production']
            assert config['algorithm_options'] == 'executable defaults'
            assert digest(source.parent / 'lopper') == config['pruning_sha256'] == rows[0]['pruning_sha256']
        assert all(r['status'] == 'ok' for r in rows), 'Uniform rerun is incomplete'
    checksums = {name: checksum for name, _, _, checksum in expected_inputs}
    for row in rows:
        assert int(row['threads']) == 12 and row['input_sha256'] == checksums[row['dataset']]
        row.update(n=int(row['n']), n_points=int(row['n_points']), epsilon_percent=float(row['epsilon_percent']))
        assert row['n'] == int(row['generators']) + int(row['relations'])
        if row['status'] != 'ok':
            assert args.extend_hypoxic and not row['pruning_seconds'] and not row['max_iterations']
            row.update(pruning_seconds=math.nan, i_iterations=math.nan, k_iterations=math.nan, max_iterations=math.nan)
            continue
        row.update(pruning_seconds=float(row['pruning_seconds']), i_iterations=int(row['i_iterations']),
                   k_iterations=int(row['k_iterations']), max_iterations=int(row['max_iterations']))
        assert row['pruning_seconds'] > 0 and row['max_iterations'] == max(row['i_iterations'], row['k_iterations'])
        # Check the plotted values against the completed worker profiles.
        profile = Path(row['log_path']).read_text()
        if args.uniform_low_memory:
            assert 'large_datasets=1' in profile and 'threads=12' in profile
        counts = re.search(r'I iterations: (\d+); K iterations: (\d+)', profile)
        total = re.search(r'^Total\s+1\s+([0-9.]+)\s*$', profile, re.MULTILINE)
        assert counts and tuple(map(int, counts.groups())) == (row['i_iterations'], row['k_iterations'])
        assert total and float(total[1]) == row['pruning_seconds']
    samples = sorted({r['dataset']: r for r in rows}.values(), key=lambda r: r['n'])
    assert [(r['dataset'], r['n_points'], r['n']) for r in samples] == [r[:3] for r in expected_inputs]
    good = [r for r in rows if r['status'] == 'ok']
    failed = [dict(dataset=r['dataset'], n_points=r['n_points'], epsilon_percent=r['epsilon_percent'],
                   status=r['status']) for r in rows if r['status'] != 'ok']

    figure, iteration_axis = plt.subplots(figsize=(11.8, 6.4) if args.extend_hypoxic else (8.8, 5.3), layout='constrained')
    time_axis = iteration_axis.twinx()
    time_axis.patch.set_visible(False)
    x_limits = (samples[0]['n']/1.3, samples[-1]['n']*2.5)
    endpoints = []
    for percentage, colour, marker in zip((1, 5, 10), ('#514ad8', '#d3484b', '#229385'), ('s', 'o', 'D')):
        group = sorted((r for r in rows if r['epsilon_percent'] == percentage), key=lambda r: r['n'])
        x = [r['n'] for r in group]
        time_axis.plot(x, [r['pruning_seconds'] for r in group], color=colour, marker=marker,
                       markersize=4.5, linewidth=1.8, label=f'ε = {percentage}%')
        iteration_axis.plot(x, [r['max_iterations'] for r in group], color=colour, marker=marker,
                            markerfacecolor='white', markersize=4.5, linewidth=1.5, linestyle=':')
        last = group[-1]
        if last['status'] != 'ok':
            endpoints.append(dict(epsilon_percent=percentage, status=last['status'], seconds=None, max_iterations=None))
            continue
        iteration_axis.plot([x_limits[0], last['n']], [last['max_iterations']]*2,
                            color=colour, linewidth=0.8, alpha=0.4, linestyle='--', zorder=0)
        value = last['pruning_seconds']
        minutes, seconds = divmod(round(value), 60)
        label = f'{minutes} min {seconds:02d} s' if value >= 60 else f'{value:.3g} s'
        time_axis.plot([last['n'], x_limits[1]], [value]*2,
                       color=colour, linewidth=0.8, alpha=0.4, linestyle=':', zorder=0)
        below = args.extend_hypoxic and percentage == 5
        time_axis.annotate(label, xy=(0.99, value), xycoords=('axes fraction', 'data'),
                           xytext=(0, -4 if below else 4), textcoords='offset points', ha='right', va='top' if below else 'bottom',
                           color=colour, fontsize=8,
                           bbox=dict(facecolor='white', edgecolor='none', alpha=0.85, pad=1))
        endpoints.append(dict(epsilon_percent=percentage, seconds=value, label=label,
                              max_iterations=last['max_iterations']))
    iteration_axis.set(xscale='log', xlabel='n [#Points]', xlim=x_limits, ylabel='max iterations', ylim=(-0.35, 10.2))
    labels = [f"{r['n']:,}\n[{r['n_points']:,}]" +
              ('*' if args.region2_low_memory and r['dataset'] == 'LargeHypoxicRegion2' else '') for r in samples]
    iteration_axis.set_xticks([r['n'] for r in samples], labels, fontsize=8)
    iteration_axis.xaxis.set_minor_locator(NullLocator())
    iteration_axis.set_yticks([0, 2, 3, 4, 6, 8, 9, 10])
    upper = max(120, max(r['pruning_seconds'] for r in good)*2)
    time_axis.set(yscale='log', ylabel='', ylim=(min(r['pruning_seconds'] for r in good)/2, upper))
    ticks = [(0.001, '1 ms'), (0.01, '10 ms'), (0.1, '100 ms'), (1, '1 s'), (10, '10 s'),
             (60, '1 min'), (600, '10 min'), (3600, '1 h'), (36000, '10 h')]
    ticks = [(value, label) for value, label in ticks if value < upper]
    time_axis.set_yticks([value for value, _ in ticks], [label for _, label in ticks])
    time_axis.yaxis.set_minor_formatter(NullFormatter())
    iteration_axis.spines[['top', 'right']].set_visible(False)
    time_axis.spines[['top', 'left']].set_visible(False)
    time_axis.legend(loc='upper left', frameon=True, facecolor='white', edgecolor='none', framealpha=1)
    if args.extend_hypoxic:
        note = '5,120 / 10,240 points: Region 1 subsamples; 21,124 points: full Region 2.'
        if args.region2_low_memory:
            note += '\n* 21,124 points: low-memory build; earlier sizes: original cached build. All runs use 12 workers.'
        elif args.uniform_low_memory:
            note += '\nAll sizes use the same low-memory executable and 12 workers.'
        if failed:
            details = '; '.join(f"{r['n_points']:,} points, ε = {r['epsilon_percent']:g}%: " +
                                ('terminated (SIGKILL)' if r['status'] == 'killed_sigkill' else r['status'])
                                for r in failed)
            note += '\n' + details + '; no completed runtime or iteration count.'
        figure.get_layout_engine().set(rect=(0, 0.07, 1, 0.93))
        figure.text(0.5, 0.012, note, ha='center', va='bottom', fontsize=7)
    # Each epsilon curve includes all selected x values; failures have NaN y values.
    runtime_curves = [line for line in time_axis.lines if len(line.get_xdata()) == len(samples)]
    assert len(runtime_curves) == 3
    assert sum(math.isfinite(value) for line in runtime_curves for value in line.get_ydata()) == len(good)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    stem = args.output_dir / 'runtime_and_max_iterations_eps1_5_10_threads12'
    if args.extend_hypoxic:
        stem = stem.with_name(stem.name + '_to21124')
    if args.region2_low_memory:
        stem = stem.with_name(stem.name + '_lowmem')
    elif args.uniform_low_memory:
        stem = stem.with_name(stem.name + '_uniform_lowmem')
    for suffix in ('png', 'svg', 'pdf'):
        figure.savefig(stem.with_suffix('.' + suffix), dpi=240, facecolor='white')
    plt.close(figure)
    stem.with_suffix('.json').write_text(json.dumps(dict(
        sources=[dict(path=str(source.resolve()), sha256=digest(source)) for source in inputs],
        measurements=len(rows), successful_measurements=len(good), failed_cases=failed, pointset_sizes=[r['n_points'] for r in samples], threads=12,
        region2_low_memory=args.region2_low_memory,
        uniform_low_memory=args.uniform_low_memory,
        worker_sha256_by_point_count={str(r['n_points']): r['pruning_sha256'] for r in samples},
        runtime='Internal pruning wall time, right logarithmic axis; solid curves',
        iterations='max(I,K), left linear axis; dotted curves; includes convergence-checking pass',
        input_axis='n = supplied generators + relations; point counts in brackets',
        all_cases_completed=not failed, endpoints=endpoints), indent=2) + '\n')
    print(stem)


if __name__ == '__main__':
    main()
