#!/usr/bin/env python3
"""Measure End/quotient dimensions, the reduction pipeline or quotient-method costs."""
import argparse
import csv
from contextlib import nullcontext
from decimal import Decimal
from datetime import datetime, timezone
import json
import math
import re
from pathlib import Path
import shutil
import statistics
import subprocess

from support.runtime import MEMORY_MB, TIMEOUT_SECONDS, measure
from support.inputs import FAMILIES, select_inputs, inspect_input
from support.generator_options import add_generator_arguments, generator_settings, generator_flags
from support.paper_tables import latex
from support import DATA, HERE, ROOT, RUNTIME_SIZES, input_lock, select_samples
from support.runtime import digest
from support.build import ensure_executable
from support.scaling import presentation_info

METHODS = ("explicit", "end-d-0")
DIMENSIONS = ("End_2epsilon_dimension", "quotient_dimension", "image_dimension")
CSV_COLUMNS = ("family", "dataset", "target_points", "n_points", "homology", "epsilon_percent",
               "epsilon_x", "epsilon_y", "dimensions_match",
               "explicit_status", "end_d_0_status", "explicit_runs", "end_d_0_runs",
               "explicit_seconds", "end_d_0_seconds", "speedup_explicit_over_new",
               "explicit_end0_seconds", "explicit_with_E_seconds", "speedup_with_E_over_new",
               "explicit_wall_seconds", "end_d_0_wall_seconds", "explicit_peak_rss_mb", "end_d_0_peak_rss_mb",
               *(f"{prefix}_{key}" for prefix in ("explicit", "end_d_0") for key in DIMENSIONS))


def summarize(records):
    if not records:
        return dict(status="pending", runs=0)
    if any(row["status"] != "ok" for row in records):
        return dict(status=next(row["status"] for row in records if row["status"] != "ok"), runs=len(records))
    if len({tuple(row[key] for key in DIMENSIONS) for row in records}) != 1:
        return dict(status="inconsistent", runs=len(records))
    return dict(status="ok", runs=len(records), **{key: records[0][key] for key in DIMENSIONS},
                **{key: statistics.median(row[key] for row in records)
                   for key in ("seconds", "end0_seconds", "with_E_seconds", "wall_seconds")},
                peak_rss_mb=max(row["peak_rss_mb"] for row in records))


def comparison(sample, percentage, records):
    row = {key: sample[key] for key in CSV_COLUMNS[:5]}
    row.update(epsilon_percent=percentage, epsilon_x=sample["bounding_box_sides"][0] * percentage / 100,
               epsilon_y=sample["bounding_box_sides"][1] * percentage / 100)
    summaries = [summarize(records[method]) for method in METHODS]
    for prefix, summary in zip(("explicit", "end_d_0"), summaries):
        for key, value in summary.items():
            row[f"{prefix}_{key}"] = value
    old, new = summaries
    row["dimensions_match"] = "incomplete"
    if old["status"] == new["status"] == "ok":
        match = all(old[key] == new[key] for key in DIMENSIONS)
        row["dimensions_match"] = "yes" if match else "NO"
        if match and new["seconds"] > 0:
            row.update(speedup_explicit_over_new=old["seconds"] / new["seconds"],
                       speedup_with_E_over_new=old["with_E_seconds"] / new["seconds"])
    return row


def write_csv(path, rows):
    temporary = path.with_suffix(".csv.tmp")
    with temporary.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=CSV_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def run_methods(args, parser):
    if (any(n <= 0 for n in args.sizes) or args.repeats < 1
            or any(not math.isfinite(p) or p < 0 for p in args.percentages)
            or not math.isfinite(args.timeout) or args.timeout <= 0
            or not math.isfinite(args.memory_limit_mb) or args.memory_limit_mb < 0):
        parser.error("Sizes/repeats/deadlines must be positive; percentages/memory must be finite and nonnegative")
    args.worker, args.manifest = args.worker.resolve(), args.manifest.resolve()
    help_text = subprocess.run([str(args.worker), "--help"], check=True, capture_output=True, text=True, timeout=10).stdout
    if "quotient_methods=explicit,end-d-0 hom_algorithm=optimised" not in help_text:
        parser.error("Rebuild end_quotient_benchmark: expected explicit and new A-1/2 quotient methods")
    if not args.manifest.is_file():
        parser.error(f"Missing shared input manifest: {args.manifest}")
    with input_lock(args.manifest.parent):
        try:
            inputs = select_inputs(args.manifest, args.sizes, list(dict.fromkeys(args.families)))
            for sample in inputs:
                path = Path(sample["input"])
                if not path.is_file() or sample.get("generation_status", "ok") != "ok":
                    raise ValueError(f"Missing or ungenerated input: {path}")
                sample["input_sha256"] = digest(path)
                if sample.get("scc_sha256", sample["input_sha256"]) != sample["input_sha256"]:
                    raise ValueError(f"SCC differs from the shared manifest: {path}")
                sample["generators"], sample["relations"], sample["bounding_box_sides"] = presentation_info(path, per_axis=True)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        directory = args.output_dir.resolve()
        run = directory / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
        run.mkdir(parents=True)
        percentages = list(dict.fromkeys(args.percentages))
        worker_hash = digest(args.worker)
        (run / "settings.json").write_text(json.dumps(dict(
            inputs=inputs, sizes=sorted(set(args.sizes)), percentages=percentages, repeats=args.repeats,
            timeout_seconds=args.timeout, memory_limit_mb=args.memory_limit_mb, slow_pair_threshold_seconds=5,
            worker=str(args.worker), worker_sha256=worker_hash, manifest=str(args.manifest), manifest_sha256=digest(args.manifest),
            hom_algorithm="optimised", methods=METHODS, epsilon_convention="per-axis bounding box; shift=2*epsilon",
            timing="fresh processes; internal compute time excludes input/setup; explicit total includes End_0",
        ), indent=2) + "\n")
        if (directory / "results.csv").exists():
            shutil.copyfile(directory / "results.csv", run / "previous_results.csv")
        results, failed = [], False
        print(f"Quotient comparison: {len(inputs)} inputs x {len(percentages)} epsilons; archive: {run}", flush=True)
        try:
            with (run / "observations.jsonl").open("a") as observations:
                for sample in inputs:
                    for percentage in percentages:
                        records = {method: [] for method in METHODS}
                        print(f"RUN {sample['dataset']}: target={sample['target_points']}, n={sample['n_points']}, epsilon={percentage:g}%", flush=True)
                        for repeat in range(args.repeats):
                            order = METHODS if (len(results) + repeat) % 2 == 0 else METHODS[::-1]
                            for method in order:
                                if digest(Path(sample["input"])) != sample["input_sha256"] or digest(args.worker) != worker_hash:
                                    raise SystemExit(f"Input or worker changed; completed results are saved in {run}")
                                prefix = run / f"{sample['dataset']}_{percentage:g}pct_{method}_{repeat+1}"
                                stdout, stderr = Path(str(prefix) + ".stdout.txt"), Path(str(prefix) + ".stderr.txt")
                                command = [str(args.worker), sample["input"], str(percentage), method, str(args.memory_limit_mb)]
                                status, wall, error = measure(command, stdout, stderr, args.timeout)
                                metrics = {}
                                try:
                                    lines = [line[7:] for line in stdout.read_text().splitlines() if line.startswith("RESULT ")]
                                    if lines:
                                        metrics = json.loads(lines[-1])
                                    if status == "ok":
                                        if (metrics.get("method") != method or metrics.get("hom_algorithm") != "optimised"
                                                or any(not isinstance(metrics.get(key), int) or metrics[key] < 0 for key in DIMENSIONS)
                                                or metrics["End_2epsilon_dimension"] != metrics["quotient_dimension"] + metrics["image_dimension"]
                                                or any(not isinstance(metrics.get(key), (int, float)) or not math.isfinite(metrics[key]) or metrics[key] < 0
                                                       for key in ("seconds", "end0_seconds", "with_E_seconds", "peak_rss_mb"))):
                                            raise ValueError("Incomplete or inconsistent worker result")
                                except (ValueError, TypeError) as parse_error:
                                    status, error = "error", str(parse_error)
                                record = dict(metrics, method=method, status=status, error=error, wall_seconds=wall,
                                              dataset=sample["dataset"], epsilon_percent=percentage, repeat=repeat+1,
                                              command=command, stdout_log=stdout.name, stderr_log=stderr.name)
                                records[method].append(record)
                                observations.write(json.dumps(record) + "\n")
                                observations.flush()
                            row = comparison(sample, percentage, records)
                            write_csv(run / "results.csv", [*results, row])
                            shutil.copyfile(run / "results.csv", directory / "results.csv")
                            if (row["dimensions_match"] != "yes"
                                    or (repeat == 0 and max(records[method][-1].get("seconds", 0) for method in METHODS) > 5)):
                                break
                        results.append(row)
                        failed |= row["dimensions_match"] != "yes"
                        speed = row.get("speedup_explicit_over_new")
                        print(f"  explicit={row.get('explicit_seconds', row['explicit_status'])}; "
                              f"End_d_0={row.get('end_d_0_seconds', row['end_d_0_status'])}; "
                              f"speedup={f'{speed:.3f}x' if speed is not None else 'unavailable'}; "
                              f"dimensions_match={row['dimensions_match']}", flush=True)
        except KeyboardInterrupt:
            print(f"Stopped. Completed pairs and raw observations are saved in {run}", flush=True)
            return 130
        print(f"Results: {directory / 'results.csv'}", flush=True)
        return int(failed)


STAGES = ("End_d_basis", "quotient_basis", "quotient_coordinates", "composition_generators")
TIMINGS = (
    ("End_0 seconds", "End_0_seconds"), ("End_2eps seconds", "End_d_basis_seconds"),
    ("Quotient seconds", "quotient_basis_seconds"), ("Coordinates seconds", "quotient_coordinates_seconds"),
    ("Composition seconds", "composition_generators_seconds"),
    ("I restriction seconds", "I_restriction_seconds"), ("K restriction seconds", "K_restriction_seconds"),
    ("I phase seconds", "I_phase_seconds"), ("K phase seconds", "K_phase_seconds"),
    ("Process seconds", "process_seconds"),
)


def parse_output(output):
    """Keep completed stages even when a later stage fails or times out."""
    result = {"restrictions": []}
    for line in output.splitlines():
        values = dict(re.findall(r"(\w+)=([^\s]+)", line))
        if "End_0_dimension" in values:
            result.update(End_0_dimension=int(values["End_0_dimension"]), End_0_seconds=float(values["seconds"]))
        if "epsilon" in values:
            for key in ("epsilon", "shift"):
                value = values[key]
                result[key] = tuple(map(float, value.strip("()").split(","))) if value.startswith("(") else float(value)
        if "hom_algorithm" in values:
            result["hom_algorithm"] = values["hom_algorithm"]
        if line.startswith("restriction_summary "):
            phase = values["phase"]
            result.update({f"{phase}_restriction_max": int(values["max_retained"]),
                           f"{phase}_restriction_total": int(values["total_retained"]),
                           f"{phase}_restriction_passes": int(values["passes"]),
                           f"{phase}_phase_seconds": float(values["phase_seconds"]),
                           f"{phase}_restriction_seconds": float(values["selection_seconds"])})
        columns = line.split("\t")
        if len(columns) in (5, 6) and columns[0] == "restriction":
            restriction = dict(phase=columns[1], iteration=int(columns[2]),
                               candidates=int(columns[3]), retained=int(columns[4]))
            if len(columns) == 6:
                restriction["seconds"] = float(columns[5])
            result["restrictions"].append(restriction)
        if len(columns) == 4 and columns[0] in STAGES:
            result.update({f"{columns[0]}_I_size": int(columns[1]),
                           f"{columns[0]}_K_size": int(columns[2]),
                           f"{columns[0]}_seconds": float(columns[3])})
    return result




SPACE_COLUMNS = ('End_0_dimension', 'End_2epsilon_dimension', 'quotient_dimension')
PIPELINE_COLUMNS = ('composition_generators_I_size', 'composition_generators_K_size',
                    'I_restriction_max', 'K_restriction_max')


def run_spaces(args, parser):
    help_text = subprocess.run([str(args.worker), '--help'], check=True, capture_output=True, text=True, timeout=10).stdout
    required_flag = '--dimensions-only' if args.measure == 'dimensions' else 'end_size_pipeline=2'
    if 'hom_algorithm=optimised' not in help_text or required_flag not in help_text:
        parser.error('Rebuild hom_reduction_benchmark with dimension/pipeline support')
    flags = []
    settings = generator_settings(args)
    if args.measure == 'dimensions':
        flags.append('--dimensions-only')
    else:
        flags = generator_flags(settings) + [('--' if args.nilpotent_reduction else '--no-')+'nilpotent-reduction']
        if args.complement_orbit_generators is False or args.composition_orbit_rounds == 0:
            flags.append('--no-complement-orbit-generators')
        else:
            flags.append('--complement-orbit-generators')
        if args.generators_only:
            flags.append('--generators-only')
        if args.time_steps:
            flags.append('--time-steps')
    with nullcontext() if args.input else input_lock(args.manifest.parent):
        try:
            inputs = ([dict(input=str(args.input.resolve()), dataset=args.input.stem, family='custom',
                            target_points='', n_points='', homology='')]
                      if args.input else select_inputs(args.manifest, args.sizes, args.families, all_immune=args.all_immune))
            for sample in inputs:
                inspect_input(sample)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        directory = args.output_dir.resolve()
        run = directory / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S.%fZ')
        run.mkdir(parents=True)
        worker_hash = digest(args.worker)
        (run / 'settings.json').write_text(json.dumps(dict(vars(args), inputs=inputs, worker_sha256=worker_hash,
            generator_settings=settings if args.measure == 'pipeline' else None,
            epsilon_convention='per-axis bounding box; shift=2*epsilon'), default=str, indent=2)+'\n')
        if (directory / 'results.csv').is_file():
            shutil.copy2(directory / 'results.csv', run / 'previous_results.csv')
        rows = []
        try:
            for index, sample in enumerate(inputs):
                for percentage in args.percentages:
                    if digest(Path(sample['input'])) != sample['input_sha256'] or digest(args.worker) != worker_hash:
                        raise RuntimeError('Input or worker changed during the experiment')
                    label = f'input_{index}_eps{percentage:g}'
                    stdout, stderr = run / (label+'.stdout.txt'), run / (label+'.stderr.txt')
                    command = [str(args.worker), sample['input'], str(percentage), '--percent',
                               '--memory-limit-mb', str(args.memory_limit_mb), *flags]
                    print(f'START {sample["dataset"]} epsilon={percentage:g}% ({args.measure})', flush=True)
                    status, seconds, error = measure(command, stdout, stderr, args.timeout)
                    row = dict(sample, epsilon_percent=percentage, worker_sha256=worker_hash,
                               command=command, stdout_log=stdout.name, stderr_log=stderr.name)
                    try:
                        row.update(parse_output(stdout.read_text()))
                        for source, target in (('End_d_basis_I_size', 'End_2epsilon_dimension'),
                                               ('quotient_basis_I_size', 'quotient_dimension')):
                            if source in row:
                                row[target] = row[source]
                        required = list(SPACE_COLUMNS)
                        if args.measure == 'pipeline':
                            required += list(PIPELINE_COLUMNS[:2] if args.generators_only else PIPELINE_COLUMNS)
                            required += [key for _, key in TIMINGS[:5]]
                        if status == 'ok' and (row.get('hom_algorithm') != 'optimised'
                                               or any(key not in row for key in required)):
                            raise ValueError('Incomplete worker output or wrong Hom algorithm')
                        if status == 'ok' and args.measure == 'pipeline' and not args.generators_only:
                            for phase in ('I', 'K'):
                                trace = [item for item in row['restrictions'] if item['phase'] == phase]
                                if (len(trace) != row[f'{phase}_restriction_passes']
                                    or max((item['retained'] for item in trace), default=0) != row[f'{phase}_restriction_max']
                                    or sum(item['retained'] for item in trace) != row[f'{phase}_restriction_total']
                                    or any(item['retained'] > item['candidates'] for item in trace)
                                    or (args.time_steps and any(not math.isfinite(item.get('seconds', math.nan)) or item['seconds'] < 0 for item in trace))):
                                    raise ValueError(f'Inconsistent {phase} per-pass restriction counts')
                    except (ValueError, KeyError) as invalid:
                        status, error = 'error', str(invalid)
                    row.update(status=status, process_seconds=seconds, error=error)
                    rows.append(row)
                    with (run / 'observations.jsonl').open('a') as stream:
                        stream.write(json.dumps(row)+'\n')
                    columns = ['family', 'dataset', 'target_points', 'n_points', 'homology', 'epsilon_percent',
                               'status', 'error', *SPACE_COLUMNS]
                    if args.measure == 'pipeline':
                        columns += list(PIPELINE_COLUMNS) + [key for _, key in TIMINGS]
                    else:
                        columns += ['End_0_seconds', 'End_d_basis_seconds', 'quotient_basis_seconds', 'process_seconds']
                    write_rows(run / 'results.csv', columns, rows)
                    shutil.copy2(run / 'results.csv', directory / 'results.csv')
                    if args.measure == 'pipeline':
                        restrictions = [dict(dataset=r['dataset'], epsilon_percent=r['epsilon_percent'], **item)
                                        for r in rows for item in r.get('restrictions', [])]
                        write_rows(run / 'restrictions.csv', ['dataset', 'epsilon_percent', 'phase', 'iteration', 'candidates', 'retained',
                                                            *(['seconds'] if args.time_steps else [])], restrictions)
                        shutil.copy2(run / 'restrictions.csv', directory / 'restrictions.csv')
                    print(f'DONE {status}: {seconds:.3f}s', flush=True)
        except KeyboardInterrupt:
            print(f'Stopped; completed observations saved in {run}', flush=True)
            return 130
    return int(any(row['status'] != 'ok' for row in rows))


def write_rows(path, columns, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def render_reports(args):
    with (args.output_dir / 'results.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError('No measurements to report')
    methods = 'dimensions_match' in rows[0]
    columns = (['explicit_seconds', 'end_d_0_seconds', 'speedup_explicit_over_new'] if methods else
               [*SPACE_COLUMNS, *(PIPELINE_COLUMNS if 'composition_generators_I_size' in rows[0] else [])])
    if args.output in ('table', 'both'):
        identifiers = ['dataset', 'n_points', 'epsilon_percent']
        fields = identifiers + columns + (['dimensions_match'] if methods else ['status'])
        lines = [r'\begin{tabular}{'+'l'*len(fields)+'}', r'\hline',
                 ' & '.join(latex(k) for k in fields)+r' \\', r'\hline']
        lines += [' & '.join(latex(row.get(k, '') or '--') for k in fields)+r' \\' for row in rows]
        lines += [r'\hline', r'\end{tabular}']
        (args.output_dir / 'results.tex').write_text('\n'.join(lines)+'\n')
    if args.output not in ('graph', 'both'):
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    families = list(dict.fromkeys(row['family'] for row in rows))
    epsilon_curve = (not methods and columns == list(SPACE_COLUMNS) and args.x_axis == 'epsilon'
                     and all(len({row['dataset'] for row in rows if row['family'] == family}) == 1
                             for family in families))
    figure, axes = plt.subplots(1, len(families), squeeze=False,
                               figsize=(11, 3.06) if epsilon_curve and len(families) == 3 else (5*len(families), 4),
                               layout=None if epsilon_curve else 'constrained')
    metrics = SPACE_COLUMNS[1:] if epsilon_curve else columns[:2] if methods else columns
    curve_labels = {'End_2epsilon_dimension': r'$\dim E_{2\varepsilon}$', 'quotient_dimension': r'$\dim Q$'}
    curve_titles = {'torus_gauss': 'Noisy Torus', 'gauss_clust': 'Noisy Clusters', 'immuno': 'Immune Cells'}
    for axis, family in zip(axes[0], families):
        selected = [row for row in rows if row['family'] == family]
        grouping = 'epsilon_percent' if args.x_axis == 'size' else 'dataset'
        xkey = 'n_points' if args.x_axis == 'size' else 'epsilon_percent'
        for group in dict.fromkeys(row[grouping] for row in selected):
            values = [row for row in selected if row[grouping] == group and row[xkey] != '']
            values.sort(key=lambda row: float(row[xkey]))
            for column in metrics:
                x = [float(row[xkey]) for row in values]
                y = [float(row[column]) if row.get(column) and
                     (row.get('dimensions_match') == 'yes' if methods else row['status'] == 'ok') else math.nan for row in values]
                axis.plot(x, y, marker=None if epsilon_curve else 'o',
                          linestyle='--' if epsilon_curve and column == 'quotient_dimension' else '-',
                          label=curve_labels[column] if epsilon_curve else f'{column} ({group})')
        axis.set(title=FAMILIES.get(family, (family,))[0], xlabel='Points' if args.x_axis == 'size' else 'Epsilon (%)',
                 ylabel='Seconds' if methods else 'Dimension / map count')
        if epsilon_curve:
            axis.set(title=fr"{curve_titles.get(family, FAMILIES.get(family, (family,))[0])} $H_{selected[0]['homology']}$",
                     xlabel=r'$\varepsilon$ (%)', ylabel='')
            axis.spines[['top', 'right']].set_visible(False)
            axis.ticklabel_format(axis='y', style='plain', useOffset=False)
            if len(x) > 1:
                axis.set_xlim(min(x), max(x))
        else:
            axis.legend(fontsize=7)
        axis.set_ylim(bottom=0)
    if epsilon_curve:
        axes[0, len(families)//2].legend(loc='upper right', frameon=False)
        figure.tight_layout()
    for suffix in ('png', 'svg', 'pdf'):
        figure.savefig(args.output_dir / f'results.{suffix}', dpi=180)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--measure', choices=('dimensions', 'pipeline', 'methods'), default='dimensions')
    parser.add_argument('--families', nargs='+', choices=list(FAMILIES), default=['torus_gauss', 'gauss_clust', 'immuno'])
    parser.add_argument('--sizes', '--points', nargs='+', type=int, default=[320, 640, 1280])
    parser.add_argument('--all-immune', action='store_true', help='Include all prepared immune sizes')
    sweep = parser.add_mutually_exclusive_group()
    sweep.add_argument('--percentages', nargs='+', type=float)
    sweep.add_argument('--epsilon-range', nargs=3, metavar=('START', 'STOP', 'STEP'), help='Inclusive percentage sweep, e.g. 0 5 0.1')
    parser.add_argument('--output', choices=('table', 'graph', 'both'), default='table')
    parser.add_argument('--x-axis', choices=('size', 'epsilon'), default='size')
    parser.add_argument('--plot-only', action='store_true', help='Render existing results.csv without starting workers')
    parser.add_argument('--input', type=Path)
    parser.add_argument('--manifest', type=Path, default=DATA / 'manifest.csv')
    parser.add_argument('--worker', type=Path, help='Default worker is chosen for --measure')
    parser.add_argument('--timeout', type=float, default=TIMEOUT_SECONDS)
    parser.add_argument('--memory-limit-mb', type=float, default=MEMORY_MB)
    parser.add_argument('--repeats', type=int, default=3, help='Maximum pairs for method comparison; slow cases run once')
    parser.add_argument('--generators-only', action='store_true', help='Pipeline: stop before I/K restrictions')
    parser.add_argument('--time-steps', action='store_true', help='Pipeline: time every restriction pass')
    parser.add_argument('--nilpotent-reduction', action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument('--complement-orbit-generators', action=argparse.BooleanOptionalAction, default=None)
    add_generator_arguments(parser, skip_switches=('complement-orbit-generators',))
    parser.add_argument('--output-dir', type=Path, default=HERE / 'results/end_quotient')
    args = parser.parse_args(argv)
    if args.epsilon_range:
        try:
            start, stop, step = map(Decimal, args.epsilon_range)
            if not all(v.is_finite() for v in (start, stop, step)) or start < 0 or stop < start or step <= 0:
                raise ValueError('Expected 0 <= START <= STOP and STEP > 0')
            args.percentages = [float(start+i*step) for i in range(int((stop-start)/step)+1)]
        except (ArithmeticError, ValueError) as invalid:
            parser.error(str(invalid))
    args.percentages = list(dict.fromkeys(args.percentages or [0.5, 1, 2]))
    args.families = list(dict.fromkeys(args.families))
    if (any(n < 1 for n in args.sizes) or args.repeats < 1 or args.timeout <= 0 or not math.isfinite(args.timeout)
            or args.memory_limit_mb < 0 or not math.isfinite(args.memory_limit_mb)
            or any(p < 0 or not math.isfinite(p) for p in args.percentages)):
        parser.error('Invalid sizes, percentages or resource limits')
    if args.measure != 'pipeline' and (args.generators_only or args.time_steps):
        parser.error('--generators-only and --time-steps require --measure pipeline')
    if args.measure == 'methods' and (args.input or args.all_immune):
        parser.error('Method comparisons select manifest families and target --sizes')
    args.output_dir = args.output_dir.resolve()
    if args.plot_only:
        if args.output == 'table':
            args.output = 'graph'
        render_reports(args)
        return 0
    args.worker = (args.worker or ROOT / 'build' /
                   ('end_quotient_benchmark' if args.measure == 'methods' else 'hom_reduction_benchmark')).resolve()
    args.manifest = args.manifest.resolve()
    try:
        args.worker = ensure_executable(args.worker)
    except (OSError, subprocess.CalledProcessError) as error:
        parser.error(str(error))
    code = run_methods(args, parser) if args.measure == 'methods' else run_spaces(args, parser)
    if (args.output_dir / 'results.csv').is_file():
        render_reports(args)
    return code


if __name__ == '__main__':
    raise SystemExit(main())
