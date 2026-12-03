#!/usr/bin/env python3
"""Run eight single-worker cases at a time, then isolated 12-worker parallel cases."""
import argparse

from support import HERE
from support.paper_benchmarks import main

POINT_COUNTS = [160, 320, 640]
FAMILIES = ["torus_gauss"]
EPSILON_PERCENTAGES = [0.1, 1.0]
REPEATS = 3
TIMEOUT_SECONDS = 8 * 3600
MEMORY_MB = 12288
DATASETS = [f"torus_gauss_{n}_{seed}" for n in POINT_COUNTS for seed in (1, 2, 3)]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, epilog="Dataset settings are defined at the top of this file.")
    parser.add_argument("--output-dir", default=str(HERE / "results/optimizations_serial_paper"),
                        help="Results directory; matching interrupted runs resume")
    parser.add_argument("--manifest", help="Use an existing input manifest")
    parser.add_argument("--lopper", "--pruning", dest="pruning", help="Use this lopper executable")
    parser.add_argument("--threads", type=int, default=12, help="Workers for + Parallel; every earlier configuration uses one")
    parser.add_argument("--serial-jobs", type=int, default=8, help="Concurrent single-worker input/epsilon cases (default: 8); all finish before + Parallel")
    parser.add_argument("--timeout", type=float, default=TIMEOUT_SECONDS, help="Deadline per measurement in seconds (default: 28800 = 8 hours)")
    parser.add_argument("--dry-run", action="store_true", help="Validate and print the exact inputs, epsilon vectors and configurations; run no measurements")
    args = parser.parse_args()
    main("optimizations", points=POINT_COUNTS, epsilon_percents=EPSILON_PERCENTAGES,
         families=FAMILIES, datasets=DATASETS, repeats=REPEATS, timeout=args.timeout, memory_mb=MEMORY_MB,
         cumulative=True, output_dir=args.output_dir, manifest=args.manifest, pruning=args.pruning,
         threads=args.threads, dry_run=args.dry_run, serial_jobs=args.serial_jobs)
