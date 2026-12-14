"""Brute-force checks for main.solve_one (run: python3 test_main.py)."""
import itertools
import random

from main import solve_batch, solve_one


def brute(n, adj):
    for r in range(n + 1):
        for comb in itertools.combinations(range(n), r):
            chosen = set(comb)
            if all(u in chosen or v in chosen
                   for u in range(n) for v in range(u + 1, n)
                   if (adj[u] >> v) & 1):
                return r
    return n


def graph(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def main():
    rng = random.Random(123)
    for _ in range(600):
        n = rng.randint(1, 16)
        p = rng.choice([0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
        adj = graph(n, [(u, v) for u in range(n) for v in range(u + 1, n)
                        if rng.random() < p])
        assert solve_one(n, adj[:]) == brute(n, adj)
    for n in range(1, 13):
        cases = [
            graph(n, [(i, i + 1) for i in range(n - 1)]),          # path
            graph(n, [(0, i) for i in range(1, n)]),               # star
            graph(n, [(i, j) for i in range(n) for j in range(i + 1, n)]),
            [0] * n,                                               # empty
        ]
        if n > 2:
            cases.append(graph(n, [(i, (i + 1) % n) for i in range(n)]))
        for adj in cases:
            assert solve_one(n, adj[:]) == brute(n, adj)
    # Duplicate edges, empty graph, single vertex.
    assert solve_batch(b"4\n1 0\n2 3\n0 1\n1 0\n0 1\n40 0\n"
                       b"3 3\n0 1\n1 2\n2 0\n") == b"0\n1\n0\n2\n"
    print("all tests pass")


if __name__ == "__main__":
    main()
