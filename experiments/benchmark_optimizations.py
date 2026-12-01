#!/usr/bin/env python3
"""Measure the nine named lopper switches on the torus inputs."""
import argparse

from support.paper_benchmarks import main

POINT_COUNTS = [160, 320, 640]
FAMILIES = ["torus_gauss"]
EPSILON_PERCENTAGES = [0.1, 1.0]
REPEATS = 3
TIMEOUT_SECONDS = 1800
MEMORY_MB = 12288

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, epilog="Dataset settings are defined at the top of this file.")
    parser.add_argument("--output-dir", help="Results directory; matching interrupted runs resume")
    parser.add_argument("--manifest", help="Use an existing input manifest")
    parser.add_argument("--lopper", "--pruning", dest="pruning", help="Use this lopper executable")
    parser.add_argument("--threads", type=int, default=12, help="Workers for the Parallelise comparison; algorithm steps use one")
    args = parser.parse_args()
    main("optimizations", points=POINT_COUNTS, epsilon_percents=EPSILON_PERCENTAGES,
         families=FAMILIES, repeats=REPEATS, timeout=TIMEOUT_SECONDS, memory_mb=MEMORY_MB,
         cumulative=True, output_dir=args.output_dir, manifest=args.manifest, pruning=args.pruning, threads=args.threads)
