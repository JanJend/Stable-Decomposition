#!/usr/bin/env python3
"""Measure production pruning runtime across prepared families, sizes and epsilons."""
import argparse
from pathlib import Path
import subprocess
import sys

from support import DATA, HERE, ROOT, RUNTIME_SIZES
from support.inputs import FAMILIES, LARGE_DATASET_MIN_POINTS, benchmark_samples, needs_large_dataset_build
from support.paper_benchmarks import main

POINT_COUNTS = RUNTIME_SIZES
EPSILON_PERCENTAGES = [1, 2, 4, 8]
REPEATS = 3
TIMEOUT_SECONDS = 600
MEMORY_MB = 12288

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--families', nargs='+', choices=list(FAMILIES))
    parser.add_argument('--datasets', nargs='+', help='Optional exact dataset names')
    parser.add_argument('--sizes', nargs='+', type=int, help='Target point counts; default includes every immune input')
    parser.add_argument('--percentages', nargs='+', type=float, help='Default: 1%% for colorectal mode, otherwise 1/2/4/8%%')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--paper-immune', action='store_true',
                        help='Reproduce the eight-input 1/5/10%% paper figure using current production defaults; builds Release first')
    modes.add_argument('--production', action='store_true',
                       help='Use production defaults for the selected datasets and percentages; builds Release unless --lopper is supplied')
    modes.add_argument('--colorectal-max-points', type=int, metavar='N',
                       help='Benchmark prepared Harvard colorectal CD45+ H1 crops with at most N points, at 1%% only, using production defaults')
    parser.add_argument('--dry-run', action='store_true', help='Validate and print the plan without timing cases')
    parser.add_argument('--repeats', type=int, help='Default: 1 for production modes, otherwise 3')
    parser.add_argument('--repeat-all', action='store_true',
                        help='Take all requested repetitions for every case, including slow or previously failed cases')
    parser.add_argument('--threads', type=int, default=12)
    parser.add_argument('--large-datasets', action=argparse.BooleanOptionalAction, default=None,
                        help='Force streamed/bounded reductions; default: automatic if any selected input has at least 20000 points; --no-large-datasets forces cached reductions')
    parser.add_argument('--timeout', type=float, help='Seconds per process; production default 0 (unlimited), otherwise 600')
    parser.add_argument('--memory-limit-mb', type=float, help='Production default 20480 MiB, otherwise 12288 MiB; 0 disables the guard')
    parser.add_argument('--manifest', type=Path)
    parser.add_argument('--lopper', '--pruning', dest='pruning', type=Path)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    production = args.paper_immune or args.production or args.colorectal_max_points is not None
    if args.large_datasets is not None and not production:
        parser.error('--large-datasets requires --production, --paper-immune or --colorectal-max-points')
    if args.paper_immune:
        from support.immune_runtime import paper_inputs
        if args.families or args.datasets or args.sizes or args.percentages not in (None, EPSILON_PERCENTAGES):
            parser.error('--paper-immune fixes the inputs and epsilon percentages; omit selection flags')
        args.manifest = args.manifest or DATA / 'manifest.csv'
        args.datasets = paper_inputs(args.manifest)
        args.families = ['immuno']
        args.sizes = POINT_COUNTS
        args.percentages = [1, 5, 10]
        args.output_dir = args.output_dir or HERE / 'results/immune_paper_eps1_5_10_threads12'
    if args.colorectal_max_points is not None:
        from support.immune_runtime import colorectal_inputs
        if args.families or args.datasets or args.sizes or args.percentages not in (None, [1]):
            parser.error('--colorectal-max-points selects the inputs and fixes pruning at 1%; omit other selection flags')
        args.manifest = args.manifest or DATA / 'manifest.csv'
        try:
            args.datasets = colorectal_inputs(args.manifest, args.colorectal_max_points)
        except ValueError as error:
            parser.error(str(error))
        args.families = ['immuno']
        args.percentages = [1]
        args.output_dir = args.output_dir or HERE / f'results/runtime_colorectal_up_to_{args.colorectal_max_points}_eps1_threads{args.threads}'
    args.percentages = args.percentages or EPSILON_PERCENTAGES
    if production:
        try:
            import matplotlib
        except ImportError:
            parser.error('Plotting requires Matplotlib; use the workspace `python` environment.')
        args.output_dir = args.output_dir or HERE / 'results/runtime_production'
        if args.large_datasets is None:
            manifest = (args.manifest or DATA / 'manifest.csv').resolve()
            samples = benchmark_samples(manifest, args.sizes or POINT_COUNTS, families=args.families,
                                        datasets=args.datasets, all_immune=args.sizes is None)
            args.large_datasets = needs_large_dataset_build(samples)
            if args.large_datasets:
                print(f'Automatic low-memory build: selected input has at least {LARGE_DATASET_MIN_POINTS} points.',
                      file=sys.stderr, flush=True)
        if args.pruning is None:
            build = ROOT / ('build/large-dataset-runtime' if args.large_datasets else 'build/paper-immune-runtime')
            subprocess.run(['cmake', '-S', str(ROOT), '-B', str(build), '-DCMAKE_BUILD_TYPE=Release',
                            '-DGRLINA_USE_COMPACT_COLUMNS=ON', '-DPRUNING_PARAMETER_COUNT=2',
                            '-DPRUNING_WITH_AIDA=OFF', '-DBUILD_TESTING=OFF',
                            f'-DPRUNING_LARGE_DATASETS={"ON" if args.large_datasets else "OFF"}',
                            *(['-DCMAKE_OSX_ARCHITECTURES=arm64'] if sys.platform == 'darwin' and
                              Path('/opt/homebrew').exists() else [])], check=True)
            subprocess.run(['cmake', '--build', str(build), '--target', 'lopper', '-j', str(args.threads)], check=True)
            args.pruning = build / 'lopper'
        if args.large_datasets:
            help_text = subprocess.run([str(args.pruning), '--help'], check=True, capture_output=True, text=True).stdout
            if 'Relation reducers: streamed/bounded' not in help_text:
                parser.error('Low-memory selection requires an executable built with -DPRUNING_LARGE_DATASETS=ON; '
                             'omit --lopper to build it, or use --no-large-datasets to explicitly select the cached build')
    main('runtime', points=args.sizes or POINT_COUNTS, epsilon_percents=args.percentages,
         repeats=args.repeats if args.repeats is not None else (1 if production else REPEATS),
         timeout=args.timeout if args.timeout is not None else (0 if production else TIMEOUT_SECONDS),
         memory_mb=args.memory_limit_mb if args.memory_limit_mb is not None else (20480 if production else MEMORY_MB),
         families=args.families, datasets=args.datasets, all_immune=args.sizes is None,
         threads=args.threads, manifest=args.manifest, pruning=args.pruning, output_dir=args.output_dir,
         dry_run=args.dry_run, production=production, repeat_all=args.repeat_all)
