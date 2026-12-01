#!/usr/bin/env python3
"""Audit H0 structure and run controlled perturbations of the archived comparison."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import random
import shutil
import time

from support.runtime import measure
from benchmark_generator_sizes import parse_generators, size_summary, validate_complete
from benchmark_generator_sizes import preparation_summary
from benchmark_torus_runtime import parse_trace
from support import HERE
from support.runtime import digest

CLUSTERS = HERE / "results/clusters_vs_random_sparse_2026-11-27/20261127T184612.648643Z"
RANDOM = HERE / "results/clusters_vs_random_2d_sparse_2026-11-27/20261127T191111.148244Z"
CONTROLS = {
    "cluster_split_augmentation": "Same graded module in the basis f0=e0, fi=ei+e0 (with homogeneous degree shifts); remove root-row entries from every even edge column. Exposes the free summand plus reduced H0.",
    "random_birth_line": "Random coefficients and relation grades unchanged; set every generator scale to zero.",
    "cluster_random_coefficients": "Cluster generator/relation grades unchanged; independent allowed entries with column probability 2/eligible_rows (expected two entries).",
    "cluster_rewired_connected": "Cluster grades and two entries per column unchanged; randomly reattach each birth-tree vertex to an earlier vertex, and rewire other edges. Final graph stays connected.",
    "cluster_shuffle_scale": "Cluster coefficients and density grades unchanged; permute relation scale values.",
    "cluster_uniform_scale": "Cluster coefficients/density unchanged; monotonically map distinct positive scale values to evenly spaced values, retaining the scale range.",
    "cluster_uniform_density": "Cluster coefficients/scale unchanged; monotonically map distinct density values to evenly spaced values, retaining ties and the density range.",
}


def read(path):
    lines = path.read_text().splitlines()
    assert lines[0] == "scc2020"
    dimension = int(lines[1])
    r, g, terminal = map(int, lines[2].split())
    assert terminal == 0 and len(lines) == 3 + r + g
    degrees = [tuple(map(float, line.split(";")[0].split())) for line in lines[3:]]
    assert dimension >= 2 and all(len(degree) == dimension for degree in degrees)
    columns = [tuple(map(int, line.split(";")[1].split())) for line in lines[3:3+r]]
    return degrees[r:], degrees[:r], columns


def write(path, data):
    generators, relations, columns = data
    dimension = len(generators[0]) if generators else len(relations[0]) if relations else 2
    with path.open("w") as stream:
        stream.write(f"scc2020\n{dimension}\n{len(relations)} {len(generators)} 0\n")
        for degree, col in zip(relations, columns):
            stream.write(" ".join(format(x, ".17g") for x in degree) + " ; " + " ".join(map(str, col)) + "\n")
        for degree in generators:
            stream.write(" ".join(format(x, ".17g") for x in degree) + " ;\n")


def add_graph_parameters(data, dimension, seed):
    """Add iid uniform vertex marks; each edge gets its endpoint maximum.

    Existing coordinates and the incidence matrix are unchanged. No masking
    is performed, so every edge retains two entries in every dimension.
    """
    generators, relations, columns = data
    if not generators or dimension < len(generators[0]) or any(len(col) != 2 for col in columns):
        raise ValueError("Expected an incidence presentation and at least its current dimension")
    rng = random.Random(seed)
    generators, relations = list(generators), list(relations)
    for _ in range(len(generators[0]), dimension):
        used, marks = set(), []
        for _ in generators:
            value = rng.random()
            while value in used:
                value = rng.random()
            used.add(value); marks.append(value)
        generators = [degree + (value,) for degree, value in zip(generators, marks)]
        relations = [degree + (max(marks[i] for i in col),) for degree, col in zip(relations, columns)]
    return generators, relations, columns


def reduce(vector, basis):
    while vector:
        pivot = vector.bit_length() - 1
        if pivot not in basis:
            break
        vector ^= basis[pivot]
    return vector


def basis_at(columns, relations, degree=None):
    basis = {}
    for col, birth in zip(columns, relations):
        if degree is None or all(x <= y for x, y in zip(birth, degree)):
            vector = reduce(sum(1 << i for i in col), basis)
            if vector:
                basis[vector.bit_length() - 1] = vector
    return basis


def statistics(data):
    generators, relations, columns = data
    g, r = len(generators), len(relations)
    assert all(tuple(sorted(set(col))) == col and all(all(a <= b for a, b in zip(generators[i], d)) for i in col)
               for d, col in zip(relations, columns))
    # These inputs have no degree-zero presentation entries, so all g generators
    # are minimal. A general presentation would first need unit cancellation.
    assert all(generators[i] != d for d, col in zip(relations, columns) for i in col)
    basis = basis_at(columns, relations)
    killed = [i for i in range(g) if reduce(1 << i, basis) == 0]
    used = {i for col in columns for i in col}
    # Membership at each column's grade gives the exact minimal number of relation
    # generators: process a linear extension, including equal-grade dependencies.
    kept_cols, kept_degrees = [], []
    for j in sorted(range(r), key=lambda j: relations[j]):
        if reduce(sum(1 << i for i in columns[j]), basis_at(kept_cols, kept_degrees, relations[j])):
            kept_cols.append(columns[j]); kept_degrees.append(relations[j])
    result = dict(generators=g, relations=r, n=g+r, nonzeros=sum(map(len, columns)),
                  zero_relations=sum(not col for col in columns), singleton_relations=sum(len(col) == 1 for col in columns),
                  two_entry_relations=sum(len(col) == 2 for col in columns), odd_relations=sum(len(col) % 2 for col in columns),
                  isolated_generators=g-len(used), eventual_rank=len(basis), eventual_dimension=g-len(basis),
                  eventually_zero_generators=len(killed), minimal_relations=len(kept_cols),
                  minimal_n=g+len(kept_cols), generator_scale_levels=len({d[0] for d in generators}),
                  generator_density_levels=len({d[1] for d in generators}),
                  density_at_endpoint_max=sum(bool(col) and d[1] == max(generators[i][1] for i in col)
                                              for d, col in zip(relations, columns)))
    return result


def elementary_maps(data):
    """Count nonzero degree-zero matrix units E_ij by exact relation membership.

    E_ij respects a relation containing j iff e_i vanishes at that relation's
    grade. Exclude lifts already zero at j's birth. Off-diagonal units lower
    degree and are the elementary candidates used by composition reduction.
    Their induced map classes need not be linearly independent.
    """
    generators, relations, columns = data
    eventual = basis_at(columns, relations)
    eventually_zero = [i for i in range(len(generators)) if reduce(1 << i, eventual) == 0]
    cache = {}
    def zero_at(degree):
        if degree not in cache:
            basis = basis_at(columns, relations, degree) if eventually_zero else {}
            cache[degree] = sum(1 << i for i in eventually_zero if all(x <= y for x, y in zip(generators[i], degree))
                                and reduce(1 << i, basis) == 0)
        return cache[degree]
    touching = [[] for _ in generators]
    for j, col in enumerate(columns):
        for i in col: touching[i].append(j)
    total = diagonal = 0
    for j, degree in enumerate(generators):
        units = sum(1 << i for i, birth in enumerate(generators) if all(x <= y for x, y in zip(birth, degree)))
        for r in touching[j]:
            units &= zero_at(relations[r])
            if not units: break
        units &= ~zero_at(degree)
        total += bin(units).count("1")
        diagonal += bool(units & (1 << j))
    return dict(nonzero_elementary_maps=total, nonzero_elementary_lowering_maps=total-diagonal)


def controls(cluster, sampled, seed):
    g, d, c = cluster
    rng = random.Random(seed)
    sg, sd, sc = sampled
    assert all(all(a <= b for a, b in zip(g[0], degree)) for degree in g)
    yield "cluster_split_augmentation", (g, d, [tuple(i for i in col if i != 0) for col in c])
    yield "random_birth_line", ([(0., y) for _, y in sg], sd, sc)
    eligible = [[i for i, birth in enumerate(g) if all(x <= y for x, y in zip(birth, degree))] for degree in d]
    yield "cluster_random_coefficients", (g, d, [tuple(i for i in rows if rng.random() < 2/len(rows)) for rows in eligible])
    rewired, tree_vertices = [], []
    for degree, col, rows in zip(d, c, eligible):
        if degree[1] == max(g[i][1] for i in col):
            vertex = max(col, key=lambda i: (g[i][1], i))
            earlier = [i for i in rows if (g[i][1], i) < (g[vertex][1], vertex)]
            rewired.append(tuple(sorted((vertex, rng.choice(earlier)))))
            tree_vertices.append(vertex)
        else:
            rewired.append(tuple(sorted(rng.sample(rows, 2))))
    assert sorted(tree_vertices) == list(range(1, len(g)))
    yield "cluster_rewired_connected", (g, d, rewired)
    scales = [x for x, _ in d]; rng.shuffle(scales)
    yield "cluster_shuffle_scale", (g, [(x, degree[1]) for x, degree in zip(scales, d)], c)
    levels = sorted({x for x, _ in d})
    scale_map = {x: (i+1) * levels[-1]/len(levels) for i, x in enumerate(levels)}
    yield "cluster_uniform_scale", (g, [(scale_map[x], y) for x, y in d], c)
    levels = sorted({y for _, y in g+d})
    density_map = {y: levels[0] + i*(levels[-1]-levels[0])/(len(levels)-1) for i, y in enumerate(levels)}
    yield "cluster_uniform_density", ([(x, density_map[y]) for x, y in g], [(x, density_map[y]) for x, y in d], c)


def save_csv(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader(); writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", nargs="+", type=int, default=[160, 320])
    parser.add_argument("--controls", nargs="*", choices=CONTROLS, default=list(CONTROLS), help="Select controls; an empty list audits existing inputs only")
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--output-dir", type=Path, default=HERE / "results/cluster_structure")
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--elementary-audit", action="store_true", help="Also count exact nonzero elementary endomorphisms")
    args = parser.parse_args()
    if args.self_check:
        graph = ([(0., 0.), (0., 1.), (0., 2.)], [(1., 1.), (2., 2.), (3., 2.)], [(0, 1), (1, 2), (0, 2)])
        s = statistics(graph)
        assert s["eventual_dimension"] == 1 and s["eventually_zero_generators"] == 0 and s["minimal_relations"] == 2
        killed = statistics(([(0., 0.), (0., 1.)], [(1., 1.), (2., 1.)], [(0,), (0, 1)]))
        assert killed["eventually_zero_generators"] == 2 and killed["eventual_dimension"] == 0
        assert elementary_maps(graph)["nonzero_elementary_maps"] == 0
        free = ([(0., 0.), (0., 1.)], [], [])
        assert elementary_maps(free) == dict(nonzero_elementary_maps=3, nonzero_elementary_lowering_maps=1)
        split = (graph[0], graph[1], [tuple(i for i in col if i != 0) for col in graph[2]])
        assert statistics(split)["eventual_dimension"] == 1
        lifted = add_graph_parameters(graph, 3, 42)
        assert lifted == add_graph_parameters(graph, 3, 42)
        assert [d[:2] for d in lifted[0]] == graph[0] and lifted[2] == graph[2]
        assert all(d[2] == max(lifted[0][i][2] for i in col) for d, col in zip(lifted[1], lifted[2]))
        assert statistics(lifted)["eventual_dimension"] == 1
        import tempfile
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "graph.scc"; write(path, lifted)
            assert read(path) == lifted
        print("PASS: GF2 rank, singleton membership, grading, and minimal relation counts")
        return
    run = args.output_dir / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    (run / "inputs").mkdir(parents=True)
    worker = run / "pruning_random_runtime"
    shutil.copy2(CLUSTERS / "bin/pruning_random_runtime", worker)
    sources = [(CLUSTERS, "gauss_clust", "cluster"), (RANDOM, "graded-bernoulli", "random_2d")]
    audited, baseline, inputs = [], [], {}
    for source, model, label in sources:
        settings = json.loads((source / "settings.json").read_text())
        assert digest(worker) == settings["worker_sha256"]
        for row in csv.DictReader((source / "results.csv").open()):
            if row["model"] == model:
                baseline.append(dict(row, variant=label, source_run=str(source)))
        for sample in settings["inputs"]:
            if sample["model"] == model:
                path = Path(sample["input"]); assert digest(path) == sample["input_sha256"]
                data = read(path); p = sample["reference_points"]
                inputs[label, p] = data
                audited.append(dict(variant=label, points=p, input_sha256=digest(path), **statistics(data),
                                    **(elementary_maps(data) if args.elementary_audit else {})))
    save_csv(run / "structure.csv", audited)
    save_csv(run / "baseline.csv", baseline)
    (run / "settings.json").write_text(json.dumps(dict(points=args.points, controls=CONTROLS,
        selected_controls=args.controls, worker_sha256=digest(worker), epsilon_percent=0.5, threads=12,
        timeout_clock="awake", timeout_seconds=args.timeout, seed=20261127,
        note="Controlled finite-size diagnostics, one seed per variant/size; monotone coordinate warps preserve order but change the shift geometry."), indent=2)+"\n")
    print(f"Archive: {run}", flush=True)
    results = []
    for p in args.points:
        for name, data in controls(inputs["cluster", p], inputs["random_2d", p], 20261127+p):
            if name not in args.controls:
                continue
            stats = statistics(data); label = f"{name}_{p}"
            path = run / "inputs" / f"{label}.scc"; write(path, data)
            stdout, stderr = run / f"{label}.trace.tsv", run / f"{label}.stderr.txt"
            print(f"START {label}", flush=True)
            start = time.monotonic()
            status, _, error = measure([str(worker), str(path), "0.5", "12", "12288"], stdout, stderr,
                                       args.timeout, timeout_clock="awake")
            awake = time.monotonic()-start
            metrics, steps = parse_trace(stdout); events = parse_generators(stdout)
            sample = dict(input_generators=len(data[0]), input_relations=len(data[1]), presentation_size=len(data[0])+len(data[1]))
            if status == "ok":
                validate_complete(metrics, events, sample, False)
            row = dict(variant=name, points=p, status=status, error=error, awake_seconds=awake,
                       input_sha256=digest(path), **stats, **metrics, **size_summary(events, sample), **preparation_summary(steps, awake))
            for obj in ("i", "k"):
                count = row.get(f"{obj}_peak_reduced_generators")
                row[f"{obj}_percent"] = 100*count/stats["n"] if count is not None else ""
                row[f"{obj}_percent_minimal_n"] = 100*count/stats["minimal_n"] if count is not None else ""
            results.append(row); save_csv(run / "controls.csv", results)
            print(f"DONE {label}: {status}, {awake:.3f}s; I={row['i_percent']}, K={row['k_percent']}, Q={row.get('quotient_dimension')}, iterations={row.get('i_iterations')}/{row.get('k_iterations')}", flush=True)
    print(f"Results: {run}", flush=True)


if __name__ == "__main__":
    main()
