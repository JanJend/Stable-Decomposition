#!/usr/bin/env python3
"""Measure I/K growth for selected geometric, random-presentation and graph models."""
import argparse
import csv
from contextlib import nullcontext
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import platform
import shutil
import subprocess
import time

from benchmark_torus_runtime import parse_trace, write_csv
from support import DATA, HERE, ROOT, input_lock
from support.inputs import FAMILIES, select_inputs, inspect_input
from support.runtime import digest, elapsed_time, measure
from support.scaling import presentation_info

POINT_COUNTS = [20 * 2**power for power in range(7)]
RANDOM_MODELS = ('graded-bernoulli', 'bernoulli', 'fixed-column-weight')
MODELS = (*FAMILIES, *RANDOM_MODELS, 'connected-graph')
IDENTIFIERS = ("family", "dataset", "target_points", "n_points", "homology", "epsilon_percent")
SAMPLE_COLUMNS = (*IDENTIFIERS, "input_generators", "input_relations", "presentation_size")
PEAK_COLUMNS = tuple(f"{obj.lower()}_peak_generators" for obj in ("I", "K", "J", "L"))
SIZE_COLUMNS = (*PEAK_COLUMNS, "i_peak_reduced_generators", "k_peak_reduced_generators",
                "i_final_generators", "k_final_generators")
RATIO_COLUMNS = tuple(f"{key}_{denominator}" for key in SIZE_COLUMNS
                      for denominator in ("over_x_generators", "over_presentation_size"))
def parse_generators(path):
    events = []
    with path.open() as stream:
        for line in stream:
            if not line.startswith("GENERATORS\t") or not line.endswith("\n"):
                continue  # A killed process may leave its last line incomplete.
            _, obj, stage, iteration, map_index, count, elapsed = line.rstrip("\n").split("\t")
            iteration, map_index, count, elapsed = int(iteration), int(map_index), int(count), float(elapsed)
            if (obj not in ("I", "K", "J", "L")
                    or stage not in ("initial", "raw", "cleaned", "reduced", "pass_end", "final")
                    or min(iteration, map_index, count) < 0 or not math.isfinite(elapsed) or elapsed < 0):
                raise ValueError("Invalid generator event")
            events.append(dict(object=obj, stage=stage, **{"pass": iteration, "map": map_index},
                               generators=count, elapsed_seconds=elapsed))
    return events


def ratios(count, sample):
    # An empty denominator has no defined ratio, including 0/0.
    return dict(over_x_generators=count / sample["input_generators"] if sample["input_generators"] else "",
                over_presentation_size=count / sample["presentation_size"] if sample["presentation_size"] else "")


def size_summary(events, sample):
    result = {}
    for obj in ("I", "K", "J", "L"):
        rows = [row for row in events if row["object"] == obj]
        if not rows:
            continue
        result[f"{obj.lower()}_peak_generators"] = max(row["generators"] for row in rows)
        if obj in ("I", "K"):
            reduced = [row["generators"] for row in rows if row["stage"] not in ("raw", "cleaned")]
            if reduced:
                result[f"{obj.lower()}_peak_reduced_generators"] = max(reduced)
            final = [row["generators"] for row in rows if row["stage"] == "final"]
            if final:
                result[f"{obj.lower()}_final_generators"] = final[-1]
    for key, count in list(result.items()):
        result.update({f"{key}_{denominator}": ratio for denominator, ratio in ratios(count, sample).items()})
    return result


def validate_complete(metrics, events, sample, fast_i):
    if (metrics.get("input_generators") != sample["input_generators"]
            or metrics.get("input_relations") != sample["input_relations"]
            or metrics.get("fast_i") != fast_i):
        raise ValueError("Worker input dimensions or I update rule disagree with requested settings")
    for key in ("pruning_seconds", "epsilon_x", "epsilon_y", "threads", "peak_rss_mb", "end_dimension",
                "quotient_dimension", "i_maps", "k_maps", "i_iterations", "k_iterations",
                "output_generators", "output_relations"):
        value = metrics.get(key)
        if not isinstance(value, (float, int)) or not math.isfinite(value) or value < 0:
            raise ValueError(f"Missing or invalid worker metric: {key}")
        if key not in ("pruning_seconds", "epsilon_x", "epsilon_y", "peak_rss_mb") and type(value) is not int:
            raise ValueError(f"Expected an integer worker metric: {key}")
    for obj, initial in (("I", sample["input_generators"]), ("K", 0)):
        rows = [row for row in events if row["object"] == obj]
        initials = [row for row in rows if row["stage"] == "initial"]
        finals = [row for row in rows if row["stage"] == "final"]
        iterations = metrics[obj.lower() + "_iterations"]
        if (len(initials) != 1 or initials[0]["generators"] != initial or initials[0]["pass"] != 0
                or len(finals) != 1 or finals[0]["pass"] != iterations or rows[-1] != finals[0]
                or [row["pass"] for row in rows if row["stage"] == "pass_end"] != list(range(1, iterations + 1))):
            raise ValueError(f"Incomplete {obj} generator trace")


PREPARATION_STAGES = ("basis", "end0", "hom_quotient", "composition", "map_lifts")
IDENTITY = ("parameters", "model", "probability", "retained_density", "expected_nonzeros", "column_weight", "seed",
            "reference_family", "reference_dataset", "reference_points", "reference_nonzeros", "reference_sha256", "input_generators",
            "input_relations", "presentation_size", "input_nonzeros", "zero_relations", "input_sha256")
RESULT_COLUMNS = tuple(dict.fromkeys((*SAMPLE_COLUMNS, *IDENTITY, *RATIO_COLUMNS, "status", "error", "wall_seconds", "pruning_seconds", "epsilon_x", "epsilon_y", "epsilon_z",
                  "trace_version", "hom_algorithm", "column_storage", "matrix_representation", "parallel_i", "parallel_k",
                  "single_solve_quotient", "projected_preimages", "reuse_target_reductions", "amortize_reductions", "amortize_i_reductions",
                  "adaptive_restriction", "filter_k_images", "k_selection", "composition_generators", "scaled_seeds",
                  "threads", "fast_i", "peak_rss_mb", "end_dimension", "quotient_dimension", "i_maps", "k_maps",
                  "i_iterations", "k_iterations", "output_generators", "output_relations", *SIZE_COLUMNS,
                  "i_percent", "k_percent", "i_complete", "k_complete", "peaks_are_lower_bounds", "trace_events",
                  "timeout_clock", "budget_seconds", "pruning_wall_seconds", "awake_seconds", "suspension_seconds", "timing_interrupted", "interrupted_stage", *(f"{stage}_{suffix}" for stage in PREPARATION_STAGES
                                         for suffix in ("seconds", "complete")), "minimal_n", "i_percent_minimal_n", "k_percent_minimal_n")))
TRACE_COLUMNS = (*IDENTITY, "family", "dataset", "n_points", "epsilon_percent", "object", "stage", "pass", "map", "generators", "elapsed_seconds",
                 "over_x_generators", "over_presentation_size")
STEP_COLUMNS = (*IDENTITY, "family", "dataset", "n_points", "epsilon_percent", "operation", "start_seconds", "end_seconds", "seconds", "completed", "observed_seconds")


def presentation_cases(manifest, points, sizes, family="gauss_clust"):
    if sizes is not None:
        return [dict(input_generators=n // 2, input_relations=n - n // 2, presentation_size=n,
                     reference_family="", reference_dataset="", reference_points="", reference_nonzeros="",
                     reference_sha256="") for n in sorted(set(sizes))]
    cases = []
    for sample in select_inputs(manifest, points, [family]):
        path = Path(sample["input"])
        if digest(path) != sample["scc_sha256"]:
            raise ValueError(f"Reference input hash changed: {path}")
        generators, relations, _ = presentation_info(path)
        cases.append(dict(input_generators=generators, input_relations=relations,
                          presentation_size=generators + relations, reference_family=family,
                          reference_dataset=sample["dataset"], reference_homology=sample["homology"],
                          reference_nonzeros=input_metadata(path, 2, generators + relations)["input_nonzeros"],
                          reference_points=int(sample["n_points"]), reference_sha256=sample["scc_sha256"],
                          reference_input=str(path.resolve())))
    return cases


def matched_density(case, override=None):
    """Match reference nnz in expectation, rather than a constant matrix density."""
    if override is not None:
        return override
    if case["reference_nonzeros"] == "":
        raise ValueError("Balanced --presentation-sizes requires an explicit --retained-density for graded-bernoulli")
    entries = case["input_generators"] * case["input_relations"]
    return case["reference_nonzeros"] / entries if entries else 0.0


def preparation_summary(steps, wall):
    result = {}
    for stage in PREPARATION_STAGES:
        events = [step for step in steps if step["operation"] == stage]
        if events:
            result[f"{stage}_complete"] = all(step["completed"] for step in events)
            result[f"{stage}_seconds"] = sum(step["seconds"] if step["completed"]
                                             else max(0, wall - step["start_seconds"]) for step in events)
    active = [step for step in steps if not step["completed"]]
    result["interrupted_stage"] = max(active, key=lambda step: step["start_seconds"])["operation"] if active else ""
    return result


def input_metadata(path, dimension, size):
    with path.open() as stream:
        if next(stream).strip() != "scc2020" or int(next(stream)) != dimension:
            raise ValueError("Invalid generated SCC header")
        relations, generators, terminal = map(int, next(stream).split())
        if terminal != 0 or generators + relations != size:
            raise ValueError("Generated sizes disagree with requested presentation")
        nonzeros = empty = 0
        for _ in range(relations):
            degree, column = next(stream).split(";")
            entries = [int(value) for value in column.split()]
            if len(degree.split()) != dimension or entries != sorted(set(entries)) or any(i < 0 or i >= generators for i in entries):
                raise ValueError("Invalid generated relation")
            nonzeros += len(entries)
            empty += not entries
        if len([line for line in stream if line.strip()]) != generators:
            raise ValueError("Invalid generated generator table")
    return dict(input_generators=generators, input_relations=relations, presentation_size=size,
                input_nonzeros=nonzeros, zero_relations=empty, input_sha256=digest(path))



def prepare_inputs(args, run, generator):
    """Prepare every selected model once, then use one measurement loop."""
    samples = []
    for model in args.models:
        if model in FAMILIES:
            for sample in select_inputs(args.manifest, args.sizes, [model], all_immune=args.all_immune):
                inspect_input(sample)
                samples.append(dict(sample, parameters=2, model=model,
                                    **input_metadata(Path(sample['input']), 2, sample['generators'] + sample['relations'])))
            continue
        cases = presentation_cases(args.manifest, args.sizes, args.presentation_sizes,
                                   'gauss_clust' if model == 'connected-graph' else args.reference_family)
        for case in cases:
            size = case['presentation_size']
            reference = {key: value for key, value in case.items() if key.startswith('reference_')}
            if model == 'connected-graph':
                from investigate_cluster_structure import controls, add_graph_parameters, read, write, statistics
                graph_seed = args.graph_seed + int(case['reference_points'])
                cluster = read(Path(case['reference_input']))
                graph = next(data for name, data in controls(cluster, cluster, graph_seed)
                             if name == 'cluster_rewired_connected')
                # Archive the paired 2D graph even when measuring only the lift.
                write(run / 'inputs' / f'graph_base_{case["reference_points"]}.scc', graph)
            for dimension in args.parameters:
                path = run / 'inputs' / f'{model}_d{dimension}_n{size}.scc'
                extra = {}
                if model == 'connected-graph':
                    seed = graph_seed
                    lifted = add_graph_parameters(graph, dimension, seed ^ 0x9E3779B97F4A7C15)
                    write(path, lifted)
                    audit = statistics(lifted)
                    if audit['eventual_dimension'] != 1 or audit['nonzeros'] != 2 * case['input_relations']:
                        raise ValueError('Connected graph lost its incidence/connectedness invariants')
                    extra.update(minimal_n=audit['minimal_n'], graph_seed=seed,
                                 coordinate_seed=seed ^ 0x9E3779B97F4A7C15)
                    probability, density, expected = '', '', audit['nonzeros']
                else:
                    seed = args.seed + 1009 * size
                    if seed > 2**64 - 1 or size > 2147483647:
                        raise ValueError('Random size or seed exceeds generator limits')
                    q = matched_density(case, args.retained_density) if model == 'graded-bernoulli' else None
                    if q is not None and (not math.isfinite(q) or q < 0 or q * 2**dimension > 1):
                        raise ValueError(f'Invalid retained density {q} for {dimension} parameters')
                    if model == 'fixed-column-weight' and args.column_weight > case['input_generators']:
                        raise ValueError('Column weight exceeds the number of generators')
                    parameter = {'bernoulli': args.probability, 'graded-bernoulli': q,
                                 'fixed-column-weight': args.column_weight}[model]
                    probability = (q * 2**dimension if q is not None else args.probability
                                   if model == 'bernoulli' else args.column_weight / case['input_generators'])
                    density = probability / 2**dimension
                    expected = density * case['input_generators'] * case['input_relations']
                    command = [str(generator), str(dimension), str(case['input_generators']),
                               str(case['input_relations']), model, str(parameter), str(seed), str(path)]
                    subprocess.run(command, check=True, capture_output=True, text=True, timeout=300)
                samples.append(dict(parameters=dimension, model=model, family=model, dataset=path.stem,
                                    target_points=case['reference_points'], n_points=case['reference_points'], homology='',
                                    probability=probability, retained_density=density, expected_nonzeros=expected,
                                    column_weight=args.column_weight if model == 'fixed-column-weight' else '',
                                    seed=seed, **reference, **extra, input=str(path), **input_metadata(path, dimension, size)))
    return samples


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--models', '--families', nargs='+', choices=MODELS, default=list(MODELS))
    parser.add_argument('--sizes', '--points', nargs='+', type=int, default=POINT_COUNTS, help='Reference point counts')
    parser.add_argument('--all-immune', action='store_true', help='Include every prepared immune size')
    parser.add_argument('--presentation-sizes', nargs='+', type=int, help='Balanced g+r sizes for random models only')
    parser.add_argument('--parameters', nargs='+', type=int, choices=(2, 3), default=[2, 3], help='Random/graph dimensions; geometric inputs remain 2D')
    parser.add_argument('--reference-family', choices=list(FAMILIES), default='gauss_clust')
    parser.add_argument('--input', type=Path, help='Measure one SCC instead of generating/selecting models')
    parser.add_argument('--manifest', type=Path, default=DATA / 'manifest.csv')
    parser.add_argument('--percentages', '--percentage', nargs='+', type=float, default=[0.5])
    parser.add_argument('--probability', type=float, default=0.5)
    parser.add_argument('--retained-density', type=float)
    parser.add_argument('--column-weight', type=int, default=3)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--graph-seed', type=int, default=20261127)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--fast-i', action='store_true', help='Requires a 2D worker supporting --fast-i')
    parser.add_argument('--timeout', type=float, default=3600)
    parser.add_argument('--timeout-clock', choices=('awake', 'elapsed'), default='awake')
    parser.add_argument('--memory-limit-mb', type=float, default=12288)
    parser.add_argument('--generator', type=Path, default=ROOT.parent / 'Persistence-Algebra/build/random_module')
    parser.add_argument('--worker', type=Path, default=ROOT / 'build/pruning_random_runtime')
    parser.add_argument('--output-dir', type=Path, default=HERE / 'results/generator_sizes')
    args = parser.parse_args(argv)
    args.models = list(dict.fromkeys(args.models))
    args.parameters = list(dict.fromkeys(args.parameters))
    args.percentages = list(dict.fromkeys(args.percentages))
    if (any(n < 1 or n > 2147483647 for n in args.sizes) or args.seed < 0 or args.graph_seed < 0
            or not 1 <= args.threads <= 2147483647 or args.column_weight < 0
            or not math.isfinite(args.probability) or not 0 <= args.probability <= 1
            or any(not math.isfinite(p) or p < 0 for p in (*args.percentages, args.memory_limit_mb))
            or not math.isfinite(args.timeout) or args.timeout <= 0):
        parser.error('Invalid sizes, random-model parameters or resources')
    if args.presentation_sizes is not None and (any(n < 2 for n in args.presentation_sizes)
                                               or any(model not in RANDOM_MODELS for model in args.models)):
        parser.error('--presentation-sizes requires only random-presentation models and sizes >= 2')
    if not args.worker.is_file():
        parser.error(f'Build the pruning trace worker first: {args.worker}')
    help_text = subprocess.run([str(args.worker), '--help'], check=True, capture_output=True, text=True, timeout=10).stdout
    torus_worker = 'Generator size trace v1' in help_text
    if not torus_worker and 'Random generator trace' not in help_text:
        parser.error('Worker must support generator tracing')
    if args.fast_i and not torus_worker:
        parser.error('--fast-i requires --worker build/pruning_torus_runtime')
    if torus_worker and not args.input and any(m not in FAMILIES for m in args.models) and 3 in args.parameters:
        parser.error('Use pruning_random_runtime for three-parameter inputs')
    if not args.input and any(model in RANDOM_MODELS for model in args.models) and not args.generator.is_file():
        parser.error(f'Build the random presentation generator first: {args.generator}')
    directory = args.output_dir.resolve()
    run = directory / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S.%fZ')
    with nullcontext() if args.input or args.presentation_sizes else input_lock(args.manifest.parent):
        (run / 'inputs').mkdir(parents=True)
        (run / 'bin').mkdir()
        worker = run / 'bin' / 'worker'
        shutil.copy2(args.worker, worker)
        generator = None
        if not args.input and any(model in RANDOM_MODELS for model in args.models):
            generator = run / 'bin' / 'random_module'
            shutil.copy2(args.generator, generator)
        try:
            if args.input:
                path = args.input.resolve()
                with path.open() as stream:
                    if next(stream).strip() != 'scc2020':
                        raise ValueError('Expected SCC input')
                    dimension = int(next(stream))
                    r, g, _ = map(int, next(stream).split())
                samples = [dict(parameters=dimension, model='custom', family='custom', dataset=path.stem,
                                target_points='', n_points='', homology='', input=str(path), **input_metadata(path, dimension, g+r))]
            else:
                samples = prepare_inputs(args, run, generator)
            for sample_index, sample in enumerate(samples):
                if sample['parameters'] not in (2, 3) or (torus_worker and sample['parameters'] != 2):
                    raise ValueError('Worker does not support the selected parameter count')
                # Freeze every input, including geometric and custom presentations.
                path = run / 'inputs' / f'input_{sample_index}.scc'
                shutil.copy2(sample['input'], path)
                sample['input'] = str(path)
                for key in IDENTITY:
                    sample.setdefault(key, '')
        except (OSError, ValueError) as error:
            parser.error(str(error))
        settings = dict(vars(args), inputs=samples, worker_sha256=digest(worker),
                        generator_sha256=digest(generator) if generator else None, platform=platform.platform(),
                        epsilon_convention='per-axis bounding box; iteration shift=2*epsilon',
                        normalization='supplied g+r, including empty/redundant relations; no input minimization',
                        matrix_law='graded Bernoulli matches reference expected nnz; raw Bernoulli/fixed weights sampled before grading mask',
                        pairing='random seed=base+1009*(g+r); dimensions share initial coordinate/entry draws',
                        graph_law='connected rewiring of cluster grades; added vertex U[0,1) marks, edge endpoint maxima',
                        repetitions='one sample per model, reference size and dimension')
        (run / 'settings.json').write_text(json.dumps(settings, default=str, indent=2)+'\n')
        for name in ('results.csv', 'generators.csv', 'steps.csv'):
            if (directory / name).is_file():
                shutil.copy2(directory / name, run / ('previous_' + name))
        rows, traces, steps = [], [], []
        try:
            for index, sample in enumerate(samples):
                for percentage in args.percentages:
                    path = Path(sample['input'])
                    if digest(path) != sample['input_sha256'] or digest(worker) != settings['worker_sha256']:
                        raise RuntimeError('Input or frozen worker changed')
                    label = f'input_{index}_eps{percentage:g}'
                    stdout, stderr = run / (label+'.trace.tsv'), run / (label+'.stderr.txt')
                    command = [str(worker), str(path), str(percentage), str(args.threads), str(args.memory_limit_mb)]
                    if torus_worker:
                        command += ['--generator-trace', '--fast-i' if args.fast_i else '--standard-i']
                    print(f'START {sample["model"]} d={sample["parameters"]}, n={sample["presentation_size"]}, epsilon={percentage:g}%', flush=True)
                    wall_start, awake_start = elapsed_time(), time.monotonic()
                    status, budget, error = measure(command, stdout, stderr, args.timeout, timeout_clock=args.timeout_clock)
                    awake, wall = time.monotonic()-awake_start, elapsed_time()-wall_start
                    metrics, sample_steps, events = {}, [], []
                    try:
                        metrics, sample_steps = parse_trace(stdout)
                        events = parse_generators(stdout)
                        if status == 'ok':
                            validate_complete(metrics, events, sample, args.fast_i)
                    except (ValueError, OSError) as invalid:
                        status, error = 'error', str(invalid)
                    identity = {key: sample.get(key, '') for key in dict.fromkeys((*IDENTITY, *SAMPLE_COLUMNS))}
                    identity['epsilon_percent'] = percentage
                    row = dict(sample, **metrics, **size_summary(events, sample), **preparation_summary(sample_steps, awake))
                    row.update(epsilon_percent=percentage, status=status, error=error, wall_seconds=wall,
                               timeout_clock=args.timeout_clock, budget_seconds=budget, awake_seconds=awake,
                               suspension_seconds=max(0, wall-awake), timing_interrupted=wall-awake>1,
                               peaks_are_lower_bounds=status!='ok', trace_events=len(events))
                    for obj in ('i', 'k'):
                        count = row.get(f'{obj}_peak_reduced_generators')
                        row[f'{obj}_percent'] = 100*count/sample['presentation_size'] if count is not None and sample['presentation_size'] else ''
                        row[f'{obj}_complete'] = f'{obj}_final_generators' in row
                        if sample.get('minimal_n'):
                            row[f'{obj}_percent_minimal_n'] = 100*count/sample['minimal_n'] if count is not None else ''
                    rows.append(row)
                    traces.extend(dict(event, **identity, **ratios(event['generators'], sample)) for event in events)
                    steps.extend(dict(step, **identity, observed_seconds=step['seconds'] if step['completed']
                                      else max(0, awake-step['start_seconds'])) for step in sample_steps)
                    with (run / 'observations.jsonl').open('a') as stream:
                        stream.write(json.dumps(dict(row, command=command, stdout=stdout.name, stderr=stderr.name))+'\n')
                    for name, columns, data in (('results', RESULT_COLUMNS, rows), ('generators', TRACE_COLUMNS, traces), ('steps', STEP_COLUMNS, steps)):
                        write_csv(run / f'{name}.csv', columns, data)
                        shutil.copy2(run / f'{name}.csv', directory / f'{name}.csv')
                    print(f'DONE {status}: I={row.get("i_peak_reduced_generators", "?")}, K={row.get("k_peak_reduced_generators", "?")}', flush=True)
        except KeyboardInterrupt:
            print(f'Stopped; completed observations saved in {run}', flush=True)
            return 130
    return int(any(row['status'] != 'ok' for row in rows))


if __name__ == '__main__':
    raise SystemExit(main())
