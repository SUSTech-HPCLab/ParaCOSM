"""Static oracle for cases left with several edges after the small-cover check."""

import math
import numpy as np


class Unsupported(Exception):
    pass


def orientations(q, domains, fixed):
    # Remove a single fixed vertex. Search for a rooting of every tree
    # where the only possible conflicts are isolated pairs of siblings.
    free = set(q) - {fixed}
    conflict = {a: {b for b in free if a != b and (domains[a] & domains[b]).any()} for a in free}
    if any(len(v) > 1 for v in conflict.values()):
        return
    components = []
    while free:
        start = min(free)
        nodes = [start]
        free.remove(start)
        for a in nodes:
            for b in q[a]:
                if b in free:
                    free.remove(b)
                    nodes.append(b)
        if sum(len(q[a]) - int(fixed in q[a]) for a in nodes) != 2 * (len(nodes) - 1):
            return
        for root in nodes:
            order, parent = [root], {root: None}
            for a in order:
                for b in q[a]:
                    if b != fixed and b not in parent:
                        order.append(b)
                        parent[b] = a
            if all(b in parent and parent[b] == parent[a] for a in nodes for b in conflict[a]):
                components.append((order, parent))
                break
        else:
            return
    return components, conflict


def multiply(left, right):
    if int(left.max(initial=0)) * int(right.max(initial=0)) >= 2**63:
        raise Unsupported("message product")
    return left * right


def forest_count(edges, q, domains):
    ids = {a: np.flatnonzero(d) for a, d in domains.items()}
    for fixed in sorted(ids, key=lambda a: len(ids[a])):
        if len(ids[fixed]) > 512:
            break
        plan = orientations(q, domains, fixed)
        if plan:
            break
    else:
        raise Unsupported("residual graph")
    if len(ids[fixed]) > 512:
        raise Unsupported("large pivot")
    components, conflict = plan

    # Store edge endpoints as indices into each role's compact domain.
    def links(a, b, c=None):
        u, v = edges[q[a][b]]
        selected = domains[a][u] & domains[b][v]
        if c is not None:
            selected &= domains[c][v]
        x, y = u[selected], v[selected]
        return (
            np.searchsorted(ids[a], x),
            np.searchsorted(ids[b], y),
            np.searchsorted(ids[c], y) if c is not None else None,
        )

    arcs, overlap = {}, {}
    for order, parent in components:
        for a in order[1:]:
            p = parent[a]
            arcs[p, a] = links(p, a)
            for b in conflict[a]:
                if a < b and q[p][a] == q[p][b]:
                    overlap[p, a, b] = links(p, a, b)
    filters = {a: links(fixed, a) for a in q[fixed]}

    def tree(order, parent, i):
        values = {}

        def message(p, arc, a, b=None):
            src, dst, other = arc
            weight = values[a][dst]
            if b is not None:
                weight = multiply(weight, values[b][other])
            # Each non-negative integer sum fits the binary64 mantissa.
            if int(weight.max(initial=0)) * len(weight) >= 2**53:
                raise Unsupported("message sum")
            return np.bincount(src, weights=weight, minlength=len(ids[p])).astype(np.int64)

        for p in reversed(order):
            ways = np.ones(len(ids[p]), dtype=np.int64)
            if p in filters:
                src, dst, _ = filters[p]
                ways.fill(0)
                ways[dst[src == i]] = 1
            ways[ids[p] == ids[fixed][i]] = 0
            for a in q[p]:
                if a == fixed or a == parent[p]:
                    continue
                b = next(iter(conflict[a]), None)
                if b is not None and b < a:
                    continue
                count = message(p, arcs[p, a], a)
                if b is not None:
                    count = multiply(count, message(p, arcs[p, b], b))
                    if (p, a, b) in overlap:
                        count -= message(p, overlap[p, a, b], a, b)
                        assert (count >= 0).all()
                ways = multiply(ways, count)
            values[p] = ways
        return sum(map(int, values[order[0]]))

    return sum(
        math.prod(tree(order, parent, i) for order, parent in components)
        for i in range(len(ids[fixed]))
    )
