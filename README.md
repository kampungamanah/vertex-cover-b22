# Minimum Vertex Cover: Fast Exact Graph Kernel

[![Bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kampungamanah/vertex-cover-b22/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kampungamanah/vertex-cover-b22/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An exact minimum-vertex-cover solver in pure Python (standard library
only), written for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
It reads a batch of up to 64 undirected graphs (at most 40 vertices each)
from `/input/<id>.in` and writes the exact minimum cover size of every
graph, one integer per line, to `/output/<id>.out`. Duplicate and
reversed edge lines are collapsed while parsing, isolated vertices cost
nothing, and every answer is provably optimal — the score is CPU time,
so the whole design is about proving optimality as cheaply as possible.

## How it works

The solver never searches a whole graph at once. It first splits the
graph into connected components (a disjoint union's cover is the sum of
its components' covers, which turns trap graphs built from disjoint
triangles, cycles, and cliques into trivial sums), then picks the
cheapest exact engine per component:

1. **Bipartite components — König's theorem.** A two-colouring test
   detects bipartiteness, and for bipartite graphs the minimum vertex
   cover equals a maximum matching, found with Hopcroft–Karp. This
   settles every tree, forest, grid, crown, and complete bipartite graph
   in well under a millisecond.

2. **Sparse, irregular components — kernelised bounded search.** The
   search works directly on the cover with bitset adjacency:
   - *Kernel rules, applied at every node:* isolated vertices vanish; a
     leaf forces its neighbour into the cover (some optimum contains
     it); a degree-2 vertex whose neighbours are adjacent forces both
     neighbours in (swapping the vertex for the missing neighbour never
     hurts).
   - *Lower bound:* a greedy maximal matching — every matching edge
     needs a distinct cover vertex.
   - *Branching:* on a maximum-degree vertex `v`, either `v` is in the
     cover or all of its neighbours are. The recursion carries a budget
     (the best cover found so far), so a branch dies the moment its
     bound reaches the budget. A component reduced to a bare cycle is
     closed directly at ⌈k/2⌉.

3. **Near-regular and dense components — maximum clique on the
   complement.** Here the kernel rules never fire and the matching bound
   stays loose, so the solver switches sides: the minimum cover is
   `n − α(G)`, and a maximum independent set of `G` is a maximum clique
   of the complement. That clique is found with Tomita's MCQ
   branch-and-bound over integer bitsets:
   - vertices are relabelled by decreasing degree so the greedy
     colouring meets the best-connected vertices first;
   - a greedy clique grown from every start vertex gives a strong
     initial lower bound (optimal on 59 of 60 hard random instances in
     testing, so the search mostly *proves* rather than *finds*);
   - each node colour-sorts its candidates with bitset colour classes —
     the colour number bounds any clique still reachable;
   - when a vertex's bound is exactly tight, a swap-recolour step tries
     to move it into a lower colour class by relocating its single
     conflicting neighbour; success prunes the vertex without branching
     (about 28% fewer search nodes on random instances).

The crossover between engines 2 and 3 was tuned empirically: the cover
search wins whenever degrees vary (planted covers, sparse random
graphs, reducible cores with paths and leaves attached), the clique
search wins on near-regular graphs where no reduction fires.

## Correctness

- **Fuzz vs brute force:** 750 random graphs (n ≤ 20, densities
  0.05–1.0) checked against exhaustive subset search — 0 mismatches.
- **Cross-engine agreement:** 200 random graphs with 25–40 vertices
  solved independently by all three engines (component solver, clique
  search, cover search) — 0 disagreements.
- **Public examples:** `ex1-brief`, `ex2-edges`, and `p1-practice` all
  reproduce the reference outputs exactly, including graphs with
  repeated and reversed edge lines.

## Performance

Measured locally (shared, throttled CPU — grader times should be
better), whole batches solved in-process, `test_solver.py` reproduces
the suite:

| Suite (n = 40 unless noted) | Batch | Worst graph |
|---|---|---|
| Public practice `p1-practice` (38 regular graphs) | 296 ms | — |
| Bipartite + trees ×64 | 12 ms | 1.1 ms |
| Dense G(40, p), p = .41–.95 ×64 | 189 ms | 62 ms |
| Medium G(40, p), p = .20–.44 ×64 | 207 ms | 49 ms |
| G(40, .5) ×64 | 148 ms | 38 ms |
| Random regular, degree 3–13 ×38 | 195 ms | 45 ms |
| Sparse regular 4–6 + sparse G(n, p) ×64 | 259 ms | 39 ms |
| Planted covers ×64 | 233 ms | 43 ms |
| Symmetric (Paley, circulant, G(40,.5)) ×64 | 177 ms | 48 ms |

Every batch finishes far inside the 1.9 s per-test cap; the remaining
contest is raw CPU, which is why the solver spends its effort on tight
bounds and bitset operations instead of per-vertex Python loops.

## Layout

- `main.py` — the solver (the graded entry point; also accepts
  `python3 main.py <in> <out>` for local runs).
- `test_solver.py` — brute-force fuzzing and the benchmark suite above.

## License

MIT — see [LICENSE](LICENSE).
