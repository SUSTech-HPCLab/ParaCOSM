"""Compare the independent forest check with direct enumeration on small random graphs."""

from itertools import combinations, product
import random

import numpy as np

from static_forest import forest_count, Unsupported


def run():
    rng = random.Random(5083)
    solved = 0
    for _ in range(1000):
        size, n = rng.randint(3, 7), 10
        q = {a: {} for a in range(size)}
        for a in range(1, size):
            b = rng.randrange(a)
            q[a][b] = q[b][a] = rng.randrange(2)
        if rng.randrange(2):
            a, b = rng.sample(list(q), 2)
            q[a][b] = q[b][a] = rng.randrange(2)
        options = {a: rng.sample(range(n), rng.randint(1, 3)) for a in q}
        domains = {a: np.isin(np.arange(n), options[a]) for a in q}
        graph = {}
        for i, j in combinations(range(n), 2):
            if rng.random() < 0.85:
                graph[i, j] = graph[j, i] = rng.randrange(2)
        edges = {}
        for t in range(2):
            pairs = np.array([p for p in graph if graph[p] == t], dtype=np.int32).reshape((-1, 2))
            edges[t] = pairs.T
        try:
            value = forest_count(edges, q, domains)
        except Unsupported:
            continue
        brute = sum(
            len(set(path)) == size
            and all(graph.get((path[a], path[b])) == t for a in q for b, t in q[a].items())
            for path in product(*options.values())
        )
        assert value == brute, (q, options, value, brute)
        solved += 1
    assert solved > 300
    print(f"Verified {solved} supported cases out of 1000 graphs")


if __name__ == "__main__":
    run()
