"""Prefix oracle for weighted cycles, overlapping domains and repeated edges."""

from itertools import combinations
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

from check_cost import check, typed


def cyclic(width, seed, chord=False):
    rng = random.Random(seed)
    # A small independent hub domain, a ring of interchangeable roles,
    # and a pendant whose inserts also change weights on the ring.
    pattern = [(0, i, 1) for i in range(1, width + 1)]
    pattern.extend((i, i % width + 1, 2) for i in range(1, width + 1))
    if chord:
        pattern.append((1, 3, 2))
    pattern.append((1, width + 1, 3))
    graph = []
    for group in range(8):
        vertices = range(2 + group * 7, 9 + group * 7)
        for x in vertices:
            graph.extend([(group % 2, x, 1), (x, x + 100, 3)])
            if x % 3 == 0:
                graph.append((x, x + 200, 3))
        graph.extend((x, y, 2) for x, y in combinations(vertices, 2) if rng.random() < 0.7)
    rng.shuffle(graph)
    # Keep an active neighbourhood on both sides of the partition boundary.
    base, edits = graph[:150], graph[150:]
    base += [(x % 2, x, 1) for x in range(300, 500)]
    edits += base[:5] + [(y, x, t) for x, y, t in edits[:5]]
    edits.extend((700 + i // 170, 800 + i % 170, 3) for i in range(17000))
    rng.shuffle(edits)
    return [0] * 970, [0] * (width + 2), pattern, base, edits


def hubs(static):
    # All three roles have overlapping domains. Degree 19 is above the
    # caching threshold on both ends. Change the gate and pendant weights,
    # and optionally close triangles through newly inserted core edges.
    pattern = [(0, i, 1) for i in (1, 2, 3)] + [(1, 2, 2), (2, 3, 2), (3, 1, 2), (1, 4, 3)]
    base, edits = [], []
    for i in range(2):
        group = range(2 + 20 * i, 22 + 20 * i)
        for x in group:
            (base if x % 4 else edits).append((i, x, 1))
            base.append((x, x + 100, 3))
            if x % 3 == 0:
                edits.append((x, x + 200, 3))
        for x, y in combinations(group, 2):
            (base if static or (x + y) % 17 else edits).append((x, y, 2))
    edits.extend((700 + i // 170, 800 + i % 170, 3) for i in range(17000))
    random.Random(100).shuffle(edits)
    return [0] * 970, [0] * 5, pattern, base, edits


def fixed_triangle():
    # The triangle has only one mutable attachment. The second gate
    # reaches a disjoint group through its own required type.
    pattern = [(0, 1, 1), (0, 2, 1), (1, 3, 2), (1, 4, 2), (3, 4, 2),
               (1, 5, 3), (2, 6, 4)]
    base, edits = [], []
    for i in range(8):
        group = range(2 + 6 * i, 8 + 6 * i)
        base.extend((x, y, 2) for x, y in combinations(group, 2))
        for x in group:
            (base if x % 4 else edits).append((i % 2, x, 1))
            base.append((x, x + 100, 3))
            if x % 3 == 0:
                edits.append((x, x + 200, 3))
    for x in range(300, 324):
        base.extend([(x % 2, x, 1), (x, x + 100, 4)])
    edits.extend((700 + i // 170, 800 + i % 170, 3) for i in range(17000))
    random.Random(15).shuffle(edits)
    return [0] * 970, [0] * 7, pattern, base, edits


def unbound():
    colors, _, _, base, edits = cyclic(4, 3)
    pattern = [(0, 1, 2), (0, 2, 2), (1, 3, 2), (2, 3, 2), (0, 4, 3), (1, 5, 3)]
    return (colors, [0] * 6, pattern, [e for e in base if e[2] != 1],
            [e for e in edits if e[2] != 1])


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        for direct in (False, True):
            colors, labels, _, base, updates = cyclic(5, 3)
            # Three two-edge paths with overlapping internal domains.
            pattern = [(0, v, 1) for v in range(1, 6)]
            pattern.extend((u, v, 2) for u in (1, 2) for v in (3, 4, 5))
            if direct:
                pattern.append((1, 2, 2))
            pattern.append((1, 6, 3))
            check(sys.argv[1], Path(tmp), (colors, labels, pattern, base, updates),
                  "algorithm=cyclic_quotient", 2**32 - 1, 32)
        for static in (True, False):
            check(sys.argv[1], Path(tmp), hubs(static), "algorithm=cyclic_quotient",
                  2**32 - 1, 32, sliced=True, cached=True)
        check(sys.argv[1], Path(tmp), fixed_triangle(), "folded=1", 2**32 - 1, 32)
        check(sys.argv[1], Path(tmp), unbound(), "algorithm=cyclic_quotient", 2**32 - 1, 32)
        for team in (16, 32):
            check(sys.argv[1], Path(tmp), typed(True, 5), "algorithm=quotient", 13, team, sliced=True)
        for width, chord in [(3, False), (4, False), (4, True), (5, False)]:
            for seed, cap, team in [(2, 5, 16), (3, 2**32 - 1, 32)]:
                check(sys.argv[1], Path(tmp), cyclic(width, seed, chord), "algorithm=cyclic_quotient", cap, team, sliced=width < 5)
