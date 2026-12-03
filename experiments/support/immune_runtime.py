"""Pinned paper inputs and reporting for the current-production immune rerun."""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import re
import statistics

# These are the eight complete H1 presentations behind the paper's original PNG.
# Pin both cloud identity and presentation bytes: a nearest-size selection can drift.
PAPER_INPUTS = [
    ('T_G_ROI_49_locations_FoxP3', 20, 34, '68dd18720c117e70fe3299858dc237387936093a85933eeaf8914e88db2b6354'),
    ('T_I_ROI_14_locations_CD68', 41, 63, 'b6ebc1ae126dff1bf7dce3b0f528fa4dc673bda101bdf71368ea2c48d1ceb8b1'),
    ('T_O_ROI_13_locations_FoxP3', 80, 168, 'f824f929d07a3f264f27712ccd41c302356bf2b1937b6af0e83f2443c5cf49f0'),
    ('T_F_ROI_22_locations_CD8', 160, 397, '0b8f90c7bac59badee0fa1e80d190cf0211b5a72e628ca54b3f434d0951b5c88'),
    ('T_D_ROI_50_locations_FoxP3', 320, 1246, '9fbdd2d9eee2a6cf481b840efed85aa1da6e5f5184336c88e978b91f7362aa9d'),
    ('T_E_ROI_40_locations_CD8', 640, 2306, '93353e51d61a306a6aaf2fab0938e66785a58750516caef0f57bba879aaf3442'),
    ('T_A_ROI_36_locations_CD8', 1281, 5260, '0b9768953bf3f3faf696b735ec6dc16771c82e50225bbf356a8c7dbdda371e97'),
    ('T_B_ROI_1_locations_CD8', 2552, 11678, '327fece7b6803db42eb439730211e541165ab6413ba2bf543f7f5cfc16624a13'),
]


def paper_inputs(manifest):
    from .runtime import digest
    from .scaling import presentation_info
    manifest = Path(manifest).resolve()
    with manifest.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    for dataset, points, size, checksum in PAPER_INPUTS:
        matches = [row for row in rows if row['dataset'] == dataset]
        if len(matches) != 1:
            raise ValueError(f'Expected exactly one original paper input: {dataset}')
        row = matches[0]
        source = manifest.parent / row['scc']
        if (row['family'] != 'immuno' or row['homology'] != '1' or int(row['n_points']) != points
                or row['generation_status'] != 'ok' or row['scc_sha256'] != checksum
                or digest(source) != checksum or sum(presentation_info(source)[:2]) != size):
            raise ValueError(f'Input differs from the original paper presentation: {dataset}')
    return [row[0] for row in PAPER_INPUTS]


def colorectal_inputs(manifest, max_points):
    """Select only the prepared Harvard CRC1_097 CD45+ H1 crops, inclusively."""
    if max_points < 1:
        raise ValueError('The colorectal point-count limit must be positive')
    selected = []
    with Path(manifest).open(newline='') as stream:
        for row in csv.DictReader(stream):
            match = re.fullmatch(r'HarvardCRC1_097_CD45_crop_(\d+)', row['dataset'])
            if not match or int(match[1]) > max_points:
                continue
            points = int(match[1])
            if (row['family'] != 'immuno' or row['homology'] != '1'
                    or int(row['n_points']) != points or row['generation_status'] != 'ok'):
                raise ValueError(f'Invalid colorectal H1 input: {row["dataset"]}')
            selected.append((points, row['dataset']))
    if not selected:
        raise ValueError(f'No prepared colorectal crops have at most {max_points} points')
    if len(set(selected)) != len(selected):
        raise ValueError('Duplicate colorectal crops in the manifest')
    return [dataset for _, dataset in sorted(selected)]


def fit_power(rows):
    """Equal-weight OLS of log median pruning time on log(generators+relations)."""
    good = [row for row in rows if row['status'] == 'ok' and row['pruning_seconds'] > 0]
    result = dict(completed=len(good), excluded=len(rows) - len(good), exponent=None,
                  coefficient=None, r_squared=None)
    if len(good) < 3 or len({row['n'] for row in good}) < 2:
        return result
    x, y = [math.log(row['n']) for row in good], [math.log(row['pruning_seconds']) for row in good]
    xm, ym = statistics.mean(x), statistics.mean(y)
    xx = sum((a - xm)**2 for a in x)
    slope = sum((a - xm)*(b - ym) for a, b in zip(x, y)) / xx
    residual = sum((b - ym - slope*(a - xm))**2 for a, b in zip(x, y))
    total = sum((b - ym)**2 for b in y)
    return dict(result, exponent=slope, coefficient=math.exp(ym - slope*xm),
                r_squared=1 - residual/total if total else 1.0)


def write_csv(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_reports(observations, directory):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, NullLocator

    config = json.loads((directory / 'run.json').read_text())['configuration']
    groups = defaultdict(list)
    for row in observations:
        groups[row['dataset'], row['epsilon_percent']].append(row)
    rows = []
    for sample in config['inputs']:
        for percentage in config['epsilon_percents']:
            attempts = groups[sample['dataset'], percentage]
            good = [row for row in attempts if row['status'] == 'ok']
            base = attempts[-1] if attempts else {}
            row = dict(dataset=sample['dataset'], n_points=sample['n_points'],
                       generators=sample['generators'], relations=sample['relations'],
                       n=sample['generators'] + sample['relations'], epsilon_percent=percentage,
                       epsilon=json.dumps(sample['epsilon_vectors'][str(percentage)]), threads=config['threads'],
                       status='ok' if good else base.get('status', 'pending'), completed=len(good),
                       attempts=len(attempts), pruning_seconds=statistics.median(r['pruning_seconds'] for r in good) if good else '',
                       pruning_min_seconds=min(r['pruning_seconds'] for r in good) if good else '',
                       pruning_max_seconds=max(r['pruning_seconds'] for r in good) if good else '',
                       process_seconds=statistics.median(r['process_seconds'] for r in good) if good else '',
                       i_iterations=max(r['i_iterations'] for r in good) if good else '',
                       k_iterations=max(r['k_iterations'] for r in good) if good else '',
                       max_iterations=max(max(r['i_iterations'], r['k_iterations']) for r in good) if good else '',
                       input_sha256=sample['sha256'], pruning_sha256=config['pruning_sha256'],
                       log_path=base.get('log_path', ''), error=base.get('error', ''))
            if good and (len(good) < len(attempts) or
                         (config.get('repeat_all') and len(good) < config['repeats'])):
                row['status'] = 'partial'
            rows.append(row)
    write_csv(directory / 'results.csv', rows)
    fits = [dict(epsilon_percent=p, **fit_power([r for r in rows if r['epsilon_percent'] == p]))
            for p in config['epsilon_percents']]
    write_csv(directory / 'fits.csv', fits)
    (directory / 'fits.json').write_text(json.dumps(fits, indent=2) + '\n')
    notes = [
        'Current-production runtime measurement',
        f"Global computational worker budget: {config['threads']}; one case at a time.",
        (f"Repetitions: exactly {config['repeats']} attempts per input/epsilon, including slow or failed cases."
         if config.get('repeat_all') else
         f"Repetitions: at most {config['repeats']}; repeat only if first successful pruning time <= {config['repeat_below']} s."),
        'Summary runtime is the median of successful repetitions; minimum and maximum are retained in results.csv.',
        'Default production protocol: one measurement per input/epsilon.',
        f"Process time limit: {config['timeout']} s (0 = unlimited); memory guard: {config['memory_mb']} MiB.",
        'Runtime = internal Total wall time: Hom/quotient and composition setup, I/K, quotient presentation, final minimization and shift.',
        'Excluded: pointset/filtration/presentation generation, input loading, build, output writing and report generation.',
        'Raw logs and observations.jsonl retain every profile stage and both outer-loop counts.',
        'max iterations = max(I,K), including the final convergence-checking pass; 0 means the loop was bypassed.',
        'Counts are implementation diagnostics for the optimized reduced map families; no distance bound is inferred from them.',
        'epsilon_j = percentage/100 * generator/relation bounding-box side j; internal shift delta = 2*epsilon.',
        'Fit: time = A*n^c, n = supplied generators + relations, equal-weight OLS on log(n), log(time).',
        'Use the median across repeats for each input; pending, failed, censored, partial and nonpositive values are excluded.',
        'The fitted exponent describes the selected pointsets; it is not an asymptotic complexity guarantee.',
        'Gaps in plotted curves indicate unfinished/failed cases; process deadlines are never plotted as measured runtimes.',
        'The original paper image and historical measurements are preserved.', '',
    ]
    notes += [f"epsilon={r['epsilon_percent']:g}%: c={r['exponent']}, A={r['coefficient']}, R^2={r['r_squared']}, "
              f"completed={r['completed']}, excluded={r['excluded']}" for r in fits]
    (directory / 'report.txt').write_text('\n'.join(notes) + '\n')

    figure, iteration_axis = plt.subplots(figsize=(8.8, 5.3), layout='constrained')
    time_axis = iteration_axis.twinx()
    for index, percentage in enumerate(config['epsilon_percents']):
        colour = ('#514ad8', '#d3484b', '#229385')[index] if index < 3 else plt.get_cmap('tab10')(index % 10)
        marker = ('s', 'o', 'D', '^', 'v', 'P', 'X')[index % 7]
        group = [r for r in rows if r['epsilon_percent'] == percentage]
        # Preserve gaps instead of connecting across censored or pending results.
        x = [r['n'] for r in group]
        times = [r['pruning_seconds'] if r['status'] == 'ok' and r['pruning_seconds'] > 0 else math.nan for r in group]
        counts = [r['max_iterations'] if r['status'] == 'ok' else math.nan for r in group]
        time_axis.plot(x, times, color=colour, marker=marker, markersize=4.5, linewidth=1.8,
                       label=f'ε = {percentage:g}%')
        if config.get('repeat_all'):
            low = [r['pruning_seconds'] - r['pruning_min_seconds'] if r['status'] == 'ok' else math.nan for r in group]
            high = [r['pruning_max_seconds'] - r['pruning_seconds'] if r['status'] == 'ok' else math.nan for r in group]
            time_axis.errorbar(x, times, yerr=[low, high], fmt='none', ecolor=colour,
                               elinewidth=1, capsize=2)
        iteration_axis.plot(x, counts, color=colour, marker=marker, markerfacecolor='white',
                            markersize=4.5, linewidth=1.5, linestyle=':')
    samples = [next(r for r in rows if r['dataset'] == sample['dataset']) for sample in config['inputs']]
    x = [r['n'] for r in samples]
    iteration_axis.set(xscale='log', xlabel='n [#Points]', ylabel='max iterations', xlim=(x[0]/1.3, x[-1]*1.3))
    iteration_axis.set_xticks(x, [f"{n:,}\n[{r['n_points']:,}]" for n, r in zip(x, samples)], fontsize=8)
    iteration_axis.xaxis.set_minor_locator(NullLocator())
    iteration_axis.yaxis.set_major_locator(MaxNLocator(integer=True))
    iteration_axis.set_ylim(bottom=-0.3, top=max([r['max_iterations'] for r in rows if r['status'] == 'ok'] or [1]) + 0.7)
    time_axis.set(yscale='log', ylabel='pruning time (s)')
    if not any(r['status'] == 'ok' and r['pruning_seconds'] > 0 for r in rows):
        time_axis.set_ylim(1e-4, 1)
    iteration_axis.spines[['top', 'right']].set_visible(False)
    time_axis.spines[['top', 'left']].set_visible(False)
    time_axis.legend(loc='upper left', frameon=True, facecolor='white', edgecolor='none')
    if config.get('repeat_all'):
        figure.get_layout_engine().set(rect=(0, 0.045, 1, 0.955))
        figure.text(0.5, 0.01, f"Median of {config['repeats']} runs; error bars show minimum–maximum runtime.",
                    ha='center', va='bottom', fontsize=8)
    basename = ('runtime_and_max_iterations_eps1_5_10_clean' if config['epsilon_percents'] == [1, 5, 10]
                else 'runtime_and_max_iterations')
    for suffix in ('png', 'svg', 'pdf'):
        figure.savefig(directory / f'{basename}.{suffix}', dpi=240, facecolor='white')
    plt.close(figure)
