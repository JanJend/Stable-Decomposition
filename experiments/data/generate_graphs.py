"""Connected-graph inputs for the I/K growth experiment."""
import random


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


def connected_graph(cluster, seed):
    """Rewire an H0 incidence presentation while preserving grades and connectivity."""
    g, d, c = cluster
    rng = random.Random(seed)
    assert all(all(a <= b for a, b in zip(g[0], degree)) for degree in g)
    eligible = [[i for i, birth in enumerate(g) if all(x <= y for x, y in zip(birth, degree))] for degree in d]
    # Preserve the seeded graphs from the former control suite, which drew one
    # random coefficient per eligible entry before performing the rewiring.
    for _ in range(sum(map(len, eligible))):
        rng.random()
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
    return g, d, rewired
