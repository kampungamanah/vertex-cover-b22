"""Fuzz vs brute force + benchmark suite mimicking the hidden tests."""
import itertools
import random
import time

from main import cover_size, solve


def brute(adj, n):
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if (adj[u] >> v) & 1]
    for k in range(n + 1):
        for comb in itertools.combinations(range(n), k):
            s = set(comb)
            if all(u in s or v in s for u, v in edges):
                return k
    return n


def adj_from_edges(n, edges):
    adj = [0] * n
    for u, v in edges:
        if u != v:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def fuzz(trials=600, seed=12345):
    rng = random.Random(seed)
    bad = 0
    for t in range(trials):
        n = rng.randint(1, 16)
        p = rng.choice([0.05, 0.15, 0.3, 0.5, 0.7, 0.9, 1.0])
        edges = [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]
        # sprinkle duplicate / reversed edges via solve() path sometimes
        adj = adj_from_edges(n, edges)
        got = cover_size(adj, n)
        want = brute(adj, n)
        if got != want:
            bad += 1
            print(f"MISMATCH n={n} p={p} got={got} want={want} edges={edges}")
    print(f"fuzz: {trials} graphs, {bad} mismatches")
    return bad


def gnp(rng, n, p):
    return [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]


def regular(rng, n, d):
    # Union of random perfect matchings (plus one fixed-point-free
    # involution per odd degree), rejecting matchings that collide.
    edges = set()
    def add_matching():
        while True:
            perm = list(range(n))
            rng.shuffle(perm)
            cand = [(perm[i], perm[i + 1]) for i in range(0, n, 2)]
            keys = [(min(u, v), max(u, v)) for u, v in cand]
            if all(k not in edges for k in keys):
                edges.update(keys)
                return
    for _ in range(d):
        add_matching()
    return sorted(edges)


def bipartite_random(rng, n, p):
    side = [rng.random() < 0.5 for _ in range(n)]
    return [(u, v) for u in range(n) for v in range(u + 1, n)
            if side[u] != side[v] and rng.random() < p]


def tree(rng, n):
    return [(rng.randint(0, v - 1), v) for v in range(1, n)]


def circulant(n, jumps):
    edges = set()
    for i in range(n):
        for j in jumps:
            a, b = i, (i + j) % n
            edges.add((min(a, b), max(a, b)))
    return sorted(edges)


def paley(q):
    qr = {(x * x) % q for x in range(1, q)}
    return [(u, v) for u in range(q) for v in range(u + 1, q) if (v - u) % q in qr]


def planted(rng, n, k, p):
    cover = set(rng.sample(range(n), k))
    return [(u, v) for u in range(n) for v in range(u + 1, n)
            if (u in cover or v in cover) and rng.random() < p]


def bench():
    rng = random.Random(777)
    suites = {}
    suites["bipartite+trees x64"] = (
        [(40, bipartite_random(rng, 40, 0.2)) for _ in range(32)]
        + [(40, tree(rng, 40)) for _ in range(32)])
    suites["dense p=.41-.95 x64"] = [
        (40, gnp(rng, 40, rng.uniform(0.41, 0.95))) for _ in range(64)]
    suites["medium p=.2-.44 x64"] = [
        (40, gnp(rng, 40, rng.uniform(0.2, 0.44))) for _ in range(64)]
    suites["gnp p=.5 x64"] = [(40, gnp(rng, 40, 0.5)) for _ in range(64)]
    suites["regular 3..13 x38"] = [
        (40, regular(rng, 40, d)) for d in range(3, 14) for _ in range(3)][:38]
    suites["sparse reg 4-6 + gnp x64"] = (
        [(40, regular(rng, 40, rng.randint(4, 6))) for _ in range(32)]
        + [(40, gnp(rng, 40, rng.uniform(0.08, 0.2))) for _ in range(32)])
    suites["planted x64"] = [
        (40, planted(rng, 40, rng.randint(18, 30), 0.35)) for _ in range(64)]
    suites["symmetric x64"] = (
        [(37, paley(37)), (29, paley(29)), (17, paley(17))]
        + [(40, circulant(40, [1, 2, 3, 7])), (40, circulant(40, [1, 3, 5, 9, 13])),
           (36, circulant(36, [1, 2, 5, 8]))]
        + [(40, gnp(rng, 40, 0.5)) for _ in range(58)])
    for name, graphs in suites.items():
        worst = 0.0
        t0 = time.perf_counter()
        for n, edges in graphs:
            adj = adj_from_edges(n, edges)
            s = time.perf_counter()
            cover_size(adj, n)
            worst = max(worst, time.perf_counter() - s)
        dt = time.perf_counter() - t0
        print(f"{name}: batch {dt*1000:.1f} ms, worst graph {worst*1000:.2f} ms")


if __name__ == "__main__":
    assert fuzz() == 0
    bench()
