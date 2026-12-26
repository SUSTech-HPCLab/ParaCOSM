"""Independent small-graph oracle for the GraphFlow Taskflow insertion path."""
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import re
import subprocess
import sys


def write_graph(path, labels, edges):
    vertices = [f"v {i} {label}" for i, label in enumerate(labels)]
    path.write_text("".join(line + "\n" for line in vertices + [
        f"e {a} {b} {label}" for (a, b), label in edges.items()]))


def oracle(query_labels, query_edges, labels, initial, updates, cap):
    # Enumerate injective mappings in natural vertex order, independently
    # of the C++ matching orders. Group them by last edge arrival.
    graph = {edge: (v, 0) for edge, v in initial.items()}
    for t, (a, b, label) in enumerate(updates, 1):
        graph.setdefault(tuple(sorted((a, b))), (label, t))
    counts = [0] * (1 + len(updates))
    back = [[] for _ in query_labels]
    for (a, b), label in query_edges.items():
        back[b].append((a, label))
    path = []

    def visit(time):
        u = len(path)
        if u == len(query_labels):
            counts[time] += 1
            return
        for v, label in enumerate(labels):
            if v in path or label != query_labels[u]:
                continue
            latest = time
            for parent, elabel in back[u]:
                e = graph.get(tuple(sorted((v, path[parent]))))
                if not e or e[0] != elabel:
                    break
                latest = max(latest, e[1])
            else:
                path.append(v)
                visit(latest)
                path.pop()
    visit(0)
    return sum(min(c, cap) for c in counts[1:]), sum(min(c, cap) > 0 for c in counts[1:])


def case(rng, root, n, variant):
    qlabels = [rng.randrange(3) if variant else 0 for _ in range(n)]
    labels = qlabels + [rng.randrange(3), rng.randrange(3)]
    edges = {(u, u+1): rng.randrange(2) for u in range(n-1)}
    if n > 2 and variant != 3:
        edges[0, n-1] = rng.randrange(2)
    if n > 4 and variant == 2:
        edges[0, n//2] = 0
    graph = dict(edges)
    for a in range(len(labels)):
        for b in range(a+1, len(labels)):
            if rng.random() < 0.22:
                graph.setdefault((a, b), rng.randrange(2))
    if variant >= 4:
        # Explicitly cover the compact, unlabelled eight-cycle kernel.
        qlabels = ([0]*8 if variant == 4 else
                   [3, 1, 0, 1, 3, 5, 2, 0] if variant == 5 else qlabels)
        labels = qlabels + [qlabels[0], qlabels[3]]
        edges = dict.fromkeys(edges, 0)
        graph = dict.fromkeys(graph, 0)
    pairs = list(graph)
    rng.shuffle(pairs)
    split = len(pairs)//3
    initial = {edge: graph[edge] for edge in pairs[:split]}
    updates = [(a, b, graph[a, b]) for a, b in pairs[split:]]
    a, b, label = updates[0]
    updates.append((b, a, label))
    write_graph(root/'q', qlabels, edges)
    write_graph(root/'d', labels, initial)
    (root/'u').write_text(''.join(f'e {a} {b} {c}\n' for a, b, c in updates))
    return qlabels, edges, labels, initial, updates


def run(exe, root, cap, threads):
    cmd = [exe, '-a', 'parallel_graphflow', '-m', 'taskflow', '-t', str(threads),
           '-d', root/'d', '-u', root/'u', '-q', root/'q', '--auto-tuning', '0',
           '--report-initial', '0', '--print-prep', '0', '--max-results', str(cap)]
    out = subprocess.check_output(cmd, text=True, timeout=15)
    return tuple(int(re.search(r'(\d+) ' + field, out)[1])
                 for field in ('positive matches', 'unsafe updates', 'edge updates', 'negative matches'))


def main(exe):
    rng = Random(714)
    runs = 0
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        cases = [(n, v) for n in range(3, 11) for v in range(4)]
        cases += [(8, v) for v in range(4, 7)] * 4
        for n, variant in cases:
            inputs = case(rng, root, n, variant)
            for cap in (1, 4294967295):
                want = oracle(*inputs, cap)
                for threads in (16, 32):
                    got = run(exe, root, cap, threads)
                    assert got == (*want, len(inputs[-1]), 0), (n, variant, cap, threads, want, got)
                    runs += 1
        print(f'PASS {runs} comparisons against exhaustive enumeration')
        # 42*41*40 left paths exceed the join buffer. A capped DFS must
        # find the first match after the fallback, without double counting.
        edges = {(i, i+1): 0 for i in range(7)}
        edges[0, 7] = 0
        write_graph(root/'q', [0]*8, edges)
        write_graph(root/'d', [0]*44, {(i,j): 0 for i in range(44) for j in range(i+1,44)
                                      if (i,j) != (0,1)})
        (root/'u').write_text('e 0 1 0\n')
        for t in (16, 32):
            assert run(exe, root, 3, t) == (3, 1, 1, 0)
        print('PASS capped overflow fallback on 16 and 32 threads')


if __name__ == '__main__':
    main(sys.argv[1])
