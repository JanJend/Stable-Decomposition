"""Small real-input check; never runs the large immune sweep."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from unittest.mock import patch

from . import DATA, HERE, ROOT
from .immune_runtime import PAPER_INPUTS, colorectal_inputs, fit_power, paper_inputs
from .inputs import benchmark_samples, needs_large_dataset_build
from .paper_benchmarks import execute, main as benchmark
from .runtime import digest


def check_repeat_all():
    """Exercise slow/failed repetition scheduling without running timed workers."""
    from .immune_runtime import write_reports
    with tempfile.TemporaryDirectory(prefix='runtime-repetitions-check-') as name:
        temporary = Path(name)
        for label, repeat_all, statuses, expected in (
                ('slow-all', True, ['ok', 'ok', 'ok'], 3),
                ('failed-all', True, ['error', 'ok', 'ok'], 3),
                ('slow-default', False, ['ok'], 1)):
            calls = []

            def measure(*args, **kwargs):
                index = len(calls)
                calls.append(index)
                kwargs['log_path'].write_text('Synthetic repetition-scheduling fixture; no worker was run.\n')
                status = statuses[index]
                return dict(status=status, pruning_seconds=(12, 8, 10)[index] if status == 'ok' else None,
                            process_seconds=(12, 8, 10)[index], returncode=0 if status == 'ok' else 1,
                            i_iterations=2, k_iterations=2, error='' if status == 'ok' else 'test failure')

            arguments = dict(points=[20], datasets=[PAPER_INPUTS[0][0]], epsilon_percents=[1],
                             repeats=3, repeat_all=repeat_all, timeout=0, memory_mb=0, threads=12,
                             manifest=DATA / 'manifest.csv', pruning=ROOT / 'build/paper-immune-runtime/lopper',
                             output_dir=temporary / label, production=True)
            with patch('experiments.support.paper_benchmarks.execute', side_effect=measure), \
                    patch('experiments.support.paper_benchmarks.write_reports'):
                destination = benchmark('runtime', **arguments)
                assert len(calls) == expected
                before = (destination / 'observations.jsonl').read_bytes()
                assert benchmark('runtime', **arguments) == destination
                assert len(calls) == expected and (destination / 'observations.jsonl').read_bytes() == before
            observations = [json.loads(line) for line in before.decode().splitlines()]
            if label == 'slow-all':
                write_reports(observations[:1], destination)
                with (destination / 'results.csv').open(newline='') as stream:
                    assert next(csv.DictReader(stream))['status'] == 'partial'
            write_reports(observations, destination)
            with (destination / 'results.csv').open(newline='') as stream:
                summary = next(csv.DictReader(stream))
            if label == 'slow-all':
                assert summary['status'] == 'ok' and summary['completed'] == summary['attempts'] == '3'
                assert [float(summary[k]) for k in ('pruning_seconds', 'pruning_min_seconds', 'pruning_max_seconds')] == [10, 8, 12]
                shutil.copy2(destination / 'runtime_and_max_iterations.png',
                             Path(tempfile.gettempdir()) / 'immune-runtime-repeat-range.png')
            elif label == 'failed-all':
                assert summary['status'] == 'partial' and summary['attempts'] == '3' and summary['completed'] == '2'
            else:
                assert summary['status'] == 'ok' and summary['attempts'] == '1'
    print('PASS: mandatory repetitions include slow/failed cases, resume adds no extras, medians/ranges and incomplete status')


def main():
    manifest = DATA / 'manifest.csv'
    names = paper_inputs(manifest)
    assert names == [row[0] for row in PAPER_INPUTS]
    fit = fit_power([dict(n=n, pruning_seconds=3*n*n, status='ok') for n in (10, 20, 40)] +
                    [dict(n=80, pruning_seconds=1, status='timeout')])
    assert abs(fit['exponent'] - 2) < 1e-12 and abs(fit['coefficient'] - 3) < 1e-10
    assert fit['completed'] == 3 and fit['excluded'] == 1
    assert not needs_large_dataset_build([dict(n_points=19999)])
    assert needs_large_dataset_build([dict(n_points=20000)])
    assert needs_large_dataset_build([dict(n_points=20), dict(n_points=21124)])
    selected = benchmark_samples(manifest, [20], datasets=['LargeHypoxicRegion2'])
    assert len(selected) == 1 and needs_large_dataset_build(selected)
    plan = subprocess.run([sys.executable, '-B', str(HERE / 'benchmark_runtime.py'), '--production',
        '--datasets', names[0], '--percentages', '0.1', '0.25', '0.5', '1', '5', '10',
        '--lopper', str(ROOT / 'build/paper-immune-runtime/lopper'), '--dry-run'],
        capture_output=True, text=True, check=True)
    settings = json.loads(plan.stdout)
    assert settings['measurements_before_repeats'] == 6
    assert settings['configuration']['variants'] == ['production']
    assert settings['configuration']['threads'] == 12 and settings['configuration']['timeout'] == 0
    assert settings['configuration']['datasets'] == names[:1]
    colorectal = colorectal_inputs(manifest, 81920)
    assert len(colorectal) == 13 and colorectal[-1] == 'HarvardCRC1_097_CD45_crop_81920'
    assert len(colorectal_inputs(manifest, 163840)) == 14
    crop_command = [sys.executable, '-B', str(HERE / 'benchmark_runtime.py'),
        '--colorectal-max-points', '80', '--lopper', str(ROOT / 'build/paper-immune-runtime/lopper'), '--dry-run']
    crop_plan = json.loads(subprocess.run(crop_command, capture_output=True, text=True, check=True).stdout)
    crop_config = crop_plan['configuration']
    assert crop_plan['measurements_before_repeats'] == 3
    assert [row['n_points'] for row in crop_config['inputs']] == [20, 40, 80]
    assert crop_config['epsilon_percents'] == [1] and crop_config['variants'] == ['production']
    assert crop_config['threads'] == 12 and crop_config['repeats'] == 1 and crop_config['timeout'] == 0
    assert subprocess.run(crop_command + ['--percentages', '5'], capture_output=True).returncode != 0
    assert subprocess.run(crop_command + ['--large-datasets'], capture_output=True).returncode != 0
    large_executable = ROOT / 'build/large-dataset-runtime/lopper'
    if large_executable.is_file():
        large_command = [str(large_executable) if value == str(ROOT / 'build/paper-immune-runtime/lopper')
                         else value for value in crop_command] + ['--large-datasets']
        large_plan = json.loads(subprocess.run(large_command, capture_output=True, text=True, check=True).stdout)
        assert large_plan['configuration']['relation_reducers'] == 'streamed/bounded'
        # A large explicit selection auto-requires the low-memory binary, even with --lopper.
        region_command = [sys.executable, '-B', str(HERE / 'benchmark_runtime.py'), '--production',
            '--datasets', 'LargeHypoxicRegion2', '--percentages', '1', '5', '10', '--memory-limit-mb', '0',
            '--lopper', str(large_executable), '--dry-run']
        region_run = subprocess.run(region_command, capture_output=True, text=True, check=True)
        region_config = json.loads(region_run.stdout)['configuration']
        assert region_config['relation_reducers'] == 'streamed/bounded' and region_config['memory_mb'] == 0
        assert region_config['threads'] == 12 and region_config['epsilon_percents'] == [1, 5, 10]
        assert 'Automatic low-memory build' in region_run.stderr
        old_command = [str(ROOT / 'experiments/results/immune_paper_eps1_5_10_threads12/lopper')
                       if value == str(large_executable) else value for value in region_command]
        assert subprocess.run(old_command, capture_output=True).returncode != 0
        forced_cached = subprocess.run(old_command + ['--no-large-datasets'], capture_output=True, text=True, check=True)
        assert json.loads(forced_cached.stdout)['configuration']['relation_reducers'].startswith('cached')
        # Verify the actual new worker, with the guard disabled, on a small real input.
        with manifest.open(newline='') as stream:
            tiny = next(row for row in csv.DictReader(stream) if row['dataset'] == names[2])
        measured = execute(large_executable, manifest.parent / tiny['scc'], (0.01, 0.01),
                           'production', timeout=30, memory_mb=0, extra_flags=['--threads', '12'])
        assert measured['status'] == 'ok' and measured['module_settings']['large_datasets'] == '1', measured
        assert measured['command'][measured['command'].index('--memory-limit-mb') + 1] == '0'
        assert 'Map family setup / lifts' in measured['stage_seconds']
    # A cap below the executable's own memory use must fail cleanly, without an OS kill.
    with manifest.open(newline='') as stream:
        crop = next(row for row in csv.DictReader(stream) if row['dataset'] == 'HarvardCRC1_097_CD45_crop_640')
    limited = execute(ROOT / 'build/paper-immune-runtime/lopper', manifest.parent / crop['scc'],
                      (1.0, 0.01), 'production', timeout=10, memory_mb=0.001,
                      extra_flags=['--threads', '12'])
    assert limited['status'] == 'memory_limit' and limited['returncode'] == 75, limited
    assert 'PRUNING_MEMORY_LIMIT' in limited['error']
    if sys.platform == 'darwin':
        assert 'physical footprint, including compressed memory' in limited['error']
    with tempfile.TemporaryDirectory(prefix='immune-runtime-check-') as name:
        temporary = Path(name)
        with manifest.open(newline='') as stream:
            inputs = list(csv.DictReader(stream))
        inputs[0] = dict(inputs[0])
        immune = next(row for row in inputs if row['dataset'] == names[0])
        immune['scc_sha256'] = 'wrong'
        changed = temporary / 'manifest.csv'
        with changed.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(inputs[0]))
            writer.writeheader()
            writer.writerows(inputs)
        try:
            paper_inputs(changed)
        except ValueError:
            pass
        else:
            raise AssertionError('Changed original inputs must be rejected')

        arguments = dict(points=[20, 40], datasets=names[:2], epsilon_percents=[1, 5, 10],
                         repeats=1, timeout=0, memory_mb=512, threads=12, manifest=manifest,
                         pruning=ROOT / 'build/paper-immune-runtime/lopper',
                         output_dir=temporary / 'measurement', production=True)
        destination = benchmark('runtime', **arguments)
        raw = destination / 'observations.jsonl'
        observations = [json.loads(line) for line in raw.read_text().splitlines()]
        assert len(observations) == 6 and all(row['status'] == 'ok' for row in observations), observations
        for row in observations:
            assert row['module_settings']['threads'] == '12'
            assert row['module_settings']['hom_algorithm'] == 'hom-exactness'
            assert row['module_settings']['i_fast'] == '0'
            assert row['module_settings']['parallel_i'] == row['module_settings']['parallel_k'] == '1'
            assert row['stage_seconds']['Total'] == row['pruning_seconds']
            assert '--hom-algorithm=optimised' not in row['command'] and '--all-optimizations' not in row['command']
            assert Path(row['command'][0]) == destination / 'lopper'
            assert Path(row['scc']).parent == destination / 'inputs'
            assert digest(Path(row['scc'])) == row['input_sha256']
        with (destination / 'results.csv').open(newline='') as stream:
            summary = list(csv.DictReader(stream))
        assert len(summary) == 6 and all(int(row['max_iterations']) == max(int(row['i_iterations']), int(row['k_iterations'])) for row in summary)
        for extension in ('png', 'svg', 'pdf'):
            assert (destination / f'runtime_and_max_iterations_eps1_5_10_clean.{extension}').stat().st_size > 1000
        before = raw.read_bytes()
        assert benchmark('runtime', **arguments) == destination and raw.read_bytes() == before
        # A six-epsilon fixture must plot every series, rather than truncating at three.
        from .immune_runtime import write_reports
        config_path = destination / 'run.json'
        fixture_config = json.loads(config_path.read_text())
        fixture_config['configuration']['epsilon_percents'] = [0.1, 0.25, 0.5, 1, 5, 10]
        for sample in fixture_config['configuration']['inputs']:
            sides = sample['bounding_box_sides']
            sample['epsilon_vectors'].update({str(p): [side*p/100 for side in sides] for p in (0.1, 0.25, 0.5)})
        fixture_observations = observations + [dict(row, epsilon_percent=row['epsilon_percent']/10)
                                             for row in observations if row['epsilon_percent'] in (1, 5)]
        fixture_observations += [dict(row, epsilon_percent=0.25) for row in observations if row['epsilon_percent'] == 1]
        config_path.write_text(json.dumps(fixture_config))
        write_reports(fixture_observations, destination)
        svg = (destination / 'runtime_and_max_iterations.svg').read_text()
        assert all(f'ε = {p:g}%' in svg for p in (0.1, 0.25, 0.5, 1, 5, 10))
        # Retain a preview outside the measurement archives for visual inspection.
        shutil.copy2(destination / 'runtime_and_max_iterations_eps1_5_10_clean.png',
                     Path(tempfile.gettempdir()) / 'immune-runtime-smoke.png')
    check_repeat_all()
    print('PASS: original inputs, colorectal cutoff and 1%-only CLI, selectable production CLI, fit censoring, 12-worker defaults, profiles, six-epsilon plots, frozen inputs and resume')


if __name__ == '__main__':
    main()
