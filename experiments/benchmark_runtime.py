#!/usr/bin/env python3
"""Measure production pruning runtime across prepared families, sizes and epsilons."""
import argparse
from pathlib import Path

from support import RUNTIME_SIZES
from support.inputs import FAMILIES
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
    parser.add_argument('--percentages', nargs='+', type=float, default=EPSILON_PERCENTAGES)
    parser.add_argument('--repeats', type=int, default=REPEATS)
    parser.add_argument('--threads', type=int, default=12)
    parser.add_argument('--timeout', type=float, default=TIMEOUT_SECONDS)
    parser.add_argument('--memory-limit-mb', type=float, default=MEMORY_MB)
    parser.add_argument('--manifest', type=Path)
    parser.add_argument('--lopper', '--pruning', dest='pruning', type=Path)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    main('runtime', points=args.sizes or POINT_COUNTS, epsilon_percents=args.percentages,
         repeats=args.repeats, timeout=args.timeout, memory_mb=args.memory_limit_mb,
         families=args.families, datasets=args.datasets, all_immune=args.sizes is None,
         threads=args.threads, manifest=args.manifest, pruning=args.pruning, output_dir=args.output_dir)
