"""Check consolidated selection, I/K models and End reporting on tiny real inputs."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from . import DATA, HERE, ROOT
from .runtime import digest


def rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def run(script, *arguments):
    result = subprocess.run([sys.executable, '-B', str(HERE / script), *map(str, arguments)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    return result


def main():
    sys.path.insert(0, str(HERE))
    from support.inputs import FAMILIES, prepared_rows, select_inputs
    from support.paper_benchmarks import main as runtime
    from benchmark_generator_sizes import MODELS, input_metadata
    from ..data.generate_graphs import read, statistics

    with tempfile.TemporaryDirectory(prefix='consolidated-experiments-') as name:
        temporary = Path(name)
        fixture = temporary / 'free.scc'
        fixture.write_text('scc2020\n2\n0 2 0\n0 1 ;\n1 0 ;\n')
        samples = []
        for family, (_, homology) in FAMILIES.items():
            for size in (20, 40):
                samples.append(dict(dataset=f'{family}_{size}', family=family, homology=homology,
                                    seed='1', source='fixture', target_points=size, n_points=size,
                                    ambient_dimension=2, scc=str(fixture), scc_sha256=digest(fixture), generation_status='ok'))
        for dataset, size in [('LargeHypoxicRegion', 15724), ('LargeHypoxicRegion2', 21124), ('other_immune_size', 5120)]:
            samples.append(dict(samples[-1], dataset=dataset, target_points=size, n_points=size))
        manifest = temporary / 'manifest.csv'
        optional = dict(samples[-1], dataset='external', scc='missing.scc', distribution='external')
        assert prepared_rows([samples[0], optional], manifest) == [samples[0]]
        # A missing bundled fixture must reach validation, not silently disappear.
        assert prepared_rows([dict(optional, distribution='bundled')], manifest)
        assert prepared_rows([dict(optional, scc=str(fixture))], manifest)
        with manifest.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(samples[0]))
            writer.writeheader(); writer.writerows(samples)
        immune = select_inputs(manifest, [20], ['immuno'], all_immune=True)
        assert len(immune) == 5
        # All manifest immune clouds, including both large regions, use the general runtime path.
        destination = runtime('runtime', points=[20], epsilon_percents=[1], repeats=1, timeout=30,
                              memory_mb=512, threads=1, manifest=manifest, pruning=ROOT / 'build/lopper',
                              output_dir=temporary / 'runtime', families=['immuno'], all_immune=True)
        measured = [json.loads(line) for line in (destination / 'observations.jsonl').read_text().splitlines()]
        assert {row['dataset'] for row in measured} == {row['dataset'] for row in immune}
        assert all(row['status'] == 'ok' for row in measured), measured

        end = temporary / 'end'
        common = ('--manifest', manifest, '--sizes', 20, '--families', *FAMILIES, '--output-dir', end)
        run('benchmark_end_quotient.py', *common, '--epsilon-range', 0, 0.2, 0.1, '--output', 'both', '--x-axis', 'epsilon')
        values = rows(end / 'results.csv')
        assert len(values) == 3*len(FAMILIES) and {row['family'] for row in values} == set(FAMILIES)
        assert {row['epsilon_percent'] for row in values} == {'0.0', '0.1', '0.2'}
        assert all(row['status'] == 'ok' and row['End_0_dimension'] == '2' for row in values)
        assert all((end / ('results.'+suffix)).is_file() for suffix in ('tex', 'png', 'svg', 'pdf'))
        # Replot with no executable or manifest present, and no new observation directory.
        count = len(list(end.glob('*/settings.json')))
        run('benchmark_end_quotient.py', '--plot-only', '--worker', '/missing', '--manifest', '/missing', '--output-dir', end)
        assert len(list(end.glob('*/settings.json'))) == count
        for extra in (('--time-steps',), ('--generators-only',)):
            run('benchmark_end_quotient.py', '--input', fixture, '--measure', 'pipeline', '--percentages', 50,
                '--output-dir', end, '--output', 'both', *extra)
            row = rows(end / 'results.csv')[0]
            assert row['status'] == 'ok' and row['composition_generators_I_size'] != ''
            observations = next(p for p in sorted(end.glob('*/observations.jsonl'), reverse=True))
            saved = json.loads(observations.read_text().splitlines()[0])
            if extra == ('--generators-only',):
                assert not saved['restrictions']
            else:
                assert all('seconds' in item for item in saved['restrictions'])
        run('benchmark_end_quotient.py', *common, '--measure', 'methods', '--percentages', 50,
            '--repeats', 1, '--output', 'both')
        assert all(row['dimensions_match'] == 'yes' for row in rows(end / 'results.csv'))

        # One invocation selects every existing I/K model; dimensional random/graph pairs share a worker.
        ik = temporary / 'ik'
        # New geometric families may not have a shared presentation yet: use the
        # real tiny cluster presentation as their deliberately labelled fixture.
        ik_samples = [dict(row) for row in rows(DATA / 'manifest.csv')
                      if int(row['target_points']) == 20 and (row['seed'] == '1' or row['family'] == 'immuno')]
        for row in ik_samples:
            row['scc'] = str((DATA / row['scc']).resolve())
        for family in set(FAMILIES) - {row['family'] for row in ik_samples}:
            template = next(row for row in ik_samples if row['family'] == 'gauss_clust')
            ik_samples.append(dict(template, family=family, dataset=f'{family}_fixture'))
        ik_manifest = temporary / 'ik_manifest.csv'
        with ik_manifest.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(ik_samples[0]))
            writer.writeheader(); writer.writerows(ik_samples)
        run('benchmark_generator_sizes.py', '--manifest', ik_manifest, '--sizes', 20, '--percentages', 0,
            '--timeout', 20, '--threads', 1, '--output-dir', ik)
        values = rows(ik / 'results.csv')
        assert {row['model'] for row in values} == set(MODELS)
        assert len(values) == len(FAMILIES) + 2 * (len(MODELS)-len(FAMILIES))
        assert all(row['status'] == 'ok' for row in values), values
        settings = json.loads(next(ik.glob('*/settings.json')).read_text())
        graphs = [row for row in settings['inputs'] if row['model'] == 'connected-graph']
        assert {row['parameters'] for row in graphs} == {2, 3}
        assert all(statistics(read(Path(row['input'])))['eventual_dimension'] == 1 for row in graphs)
        for sample in settings['inputs']:
            assert input_metadata(Path(sample['input']), sample['parameters'], sample['presentation_size'])['input_sha256'] == sample['input_sha256']
        # Select a subset and use balanced presentation sizes without any manifest/reference dependency.
        run('benchmark_generator_sizes.py', '--models', 'bernoulli', 'fixed-column-weight',
            '--presentation-sizes', 8, '--parameters', 2, '--manifest', '/missing',
            '--percentages', 0, '--output-dir', ik)
        assert {row['model'] for row in rows(ik / 'results.csv')} == {'bernoulli', 'fixed-column-weight'}
    print('PASS: all immune sizes, every I/K model, model subsets, all End modes/families, epsilon sweep, tables, graphs and replotting')


if __name__ == '__main__':
    main()
