"""Minimum vertex cover, exact, for batches of graphs with N <= 40.

Strategy
--------
For every graph the answer is N - alpha(G), where alpha(G) is the size of a
maximum independent set.  The solver works component by component (the cover
size of a disjoint union is the sum over its components) and picks the
cheapest exact method per component:

* Bipartite components (which include every tree and forest) are settled by
  Koenig's theorem: the minimum vertex cover equals a maximum matching,
  found here with Hopcroft-Karp.
* Sparse components whose degrees vary go to a kernelised bounded search
  on the cover itself: isolated vertices vanish, a leaf forces its
  neighbour in, a degree-2 vertex in a triangle forces both neighbours
  in, a greedy maximal matching bounds the rest from below, and the
  search branches on a maximum-degree vertex -- take it, or take all of
  its neighbours -- under a budget that abandons any branch which can no
  longer beat the best cover found.
* Near-regular and denser components are solved as a maximum clique
  problem on the complement graph with a Tomita-style branch and bound
  (MCQ): candidates are kept as Python integer bitsets, a greedy
  colouring of the candidate set gives an upper bound on any clique
  still reachable, a swap-recolour step prunes vertices whose bound is
  exactly tight, and a greedy clique heuristic supplies the first lower
  bound, so most of the search tree is pruned before it is ever grown.

Only the size is needed, never the cover itself, so no witness is tracked.
"""

import os
import sys
from collections import deque


def components(adj, n):
    """Yield (vertices, local_adjacency_bitsets) for each component."""
    seen = 0
    for start in range(n):
        if (seen >> start) & 1 or adj[start] == 0:
            continue
        comp = []
        stack = [start]
        seen |= 1 << start
        while stack:
            v = stack.pop()
            comp.append(v)
            nb = adj[v] & ~seen
            while nb:
                low = nb & -nb
                w = low.bit_length() - 1
                seen |= low
                stack.append(w)
                nb ^= low
        index = {v: i for i, v in enumerate(comp)}
        local = []
        for v in comp:
            mask = 0
            nb = adj[v]
            while nb:
                low = nb & -nb
                mask |= 1 << index[low.bit_length() - 1]
                nb ^= low
            local.append(mask)
        yield comp, local


def bipartite_cover_size(adj, n):
    """Maximum matching size if the graph is bipartite, else None."""
    color = [-1] * n
    left = []
    for s in range(n):
        if color[s] != -1:
            continue
        color[s] = 0
        queue = deque([s])
        while queue:
            v = queue.popleft()
            nb = adj[v]
            while nb:
                low = nb & -nb
                w = low.bit_length() - 1
                nb ^= low
                if color[w] == -1:
                    color[w] = color[v] ^ 1
                    queue.append(w)
                elif color[w] == color[v]:
                    return None
    # Hopcroft-Karp on the bipartition (colour 0 on the left).
    pair_u = [-1] * n
    pair_v = [-1] * n
    dist = [0] * n
    INF = 1 << 30

    def bfs():
        queue = deque()
        for u in range(n):
            if color[u] == 0:
                if pair_u[u] == -1:
                    dist[u] = 0
                    queue.append(u)
                else:
                    dist[u] = INF
        found = False
        while queue:
            u = queue.popleft()
            nb = adj[u]
            while nb:
                low = nb & -nb
                v = low.bit_length() - 1
                nb ^= low
                pu = pair_v[v]
                if pu == -1:
                    found = True
                elif dist[pu] == INF:
                    dist[pu] = dist[u] + 1
                    queue.append(pu)
        return found

    def dfs(u):
        nb = adj[u]
        while nb:
            low = nb & -nb
            v = low.bit_length() - 1
            nb ^= low
            pu = pair_v[v]
            if pu == -1 or (dist[pu] == dist[u] + 1 and dfs(pu)):
                pair_u[u] = v
                pair_v[v] = u
                return True
        dist[u] = INF
        return False

    matching = 0
    while bfs():
        for u in range(n):
            if color[u] == 0 and pair_u[u] == -1 and dfs(u):
                matching += 1
    return matching


BIT = [1 << i for i in range(64)]


def max_clique_size(cadj_in, n):
    """Size of a maximum clique in the graph given by bitsets cadj_in.

    Tomita's MCQ branch and bound with bitset colouring (BBMC style)
    plus a swap-recolour step: vertices are relabelled by decreasing
    degree so the greedy colouring meets the best-connected vertices
    first, a greedy clique grown from every start vertex gives the
    first lower bound, and whenever a vertex's colour bound is exactly
    tight the search tries to move it into a lower colour class by
    swapping its single conflicting neighbour into another class --
    success prunes the vertex without branching on it.
    """
    order = sorted(range(n), key=lambda v: -cadj_in[v].bit_count())
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    cadj = [0] * n
    for v in range(n):
        mask = 0
        nb = cadj_in[v]
        while nb:
            low = nb & -nb
            mask |= BIT[pos[low.bit_length() - 1]]
            nb ^= low
        cadj[pos[v]] = mask

    # Greedy clique from every vertex (bitset growth, most-connected
    # candidate first) for a strong initial lower bound.
    best = 0
    for s in range(n):
        cand = cadj[s]
        size = 1
        while cand:
            pick = -1
            pick_deg = -1
            c = cand
            while c:
                low = c & -c
                v = low.bit_length() - 1
                c ^= low
                dd = (cadj[v] & cand).bit_count()
                if dd > pick_deg:
                    pick_deg = dd
                    pick = v
            size += 1
            cand &= cadj[pick]
        if size > best:
            best = size
            if best == n:
                return best

    def expand(depth, cand, cadj=cadj):
        nonlocal best
        # Greedy colouring of cand: parallel vertex/colour arrays plus
        # one bitmask per colour class (the recolour step needs them).
        verts = []
        cols = []
        classes = []
        color = 0
        p = cand
        while p:
            color += 1
            avail = p
            cmask = 0
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                verts.append(v)
                cols.append(color)
                cmask |= low
                p ^= low
                avail ^= low
                avail &= ~cadj[v]
            classes.append(cmask)
        rest = cand
        for i in range(len(verts) - 1, -1, -1):
            if depth + cols[i] <= best:
                return
            v = verts[i]
            if cols[i] == best - depth + 1:
                # Tight bound: try to recolour v into a lower class.
                moved = False
                av = cadj[v]
                for j in range(cols[i] - 1):
                    conf = classes[j] & av
                    if conf and conf & (conf - 1) == 0:
                        u = conf.bit_length() - 1
                        au = cadj[u]
                        for k in range(cols[i] - 1):
                            if k != j and classes[k] & au == 0:
                                classes[j] ^= BIT[u]
                                classes[k] |= BIT[u]
                                classes[cols[i] - 1] ^= BIT[v]
                                classes[j] |= BIT[v]
                                for t in range(len(verts)):
                                    if verts[t] == u:
                                        cols[t] = k + 1
                                        break
                                cols[i] = j + 1
                                moved = True
                                break
                    if moved:
                        break
                if moved:
                    rest ^= BIT[v]
                    continue
            new_cand = rest & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            classes[cols[i] - 1] ^= BIT[v]
            rest ^= BIT[v]

    expand(0, (1 << n) - 1)
    return best


def vc_branch_and_bound(adj, n):
    """Exact minimum vertex cover by kernelised bounded search.

    Reductions applied at every node: isolated vertices vanish; a leaf
    forces its neighbour into the cover (some optimum contains it); a
    degree-2 vertex whose neighbours are adjacent forces both of those
    neighbours in (swapping the vertex for the missing neighbour never
    hurts).  The remaining graph is split into components, a greedy
    maximal matching bounds any cover from below, and the search
    branches on a maximum-degree vertex -- take it, or take all of its
    neighbours -- under a budget: solve_mask(mask, budget) returns the
    exact optimum when it is below budget and budget itself when the
    optimum is at least budget, so a branch that cannot beat the best
    cover already found is abandoned as soon as its bound says so.
    """
    sys.setrecursionlimit(10000)

    def matching_lb(mask):
        matched = 0
        lb = 0
        m = mask
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            if matched & low:
                continue
            nb = adj[v] & mask & ~matched
            if nb:
                matched |= low | (nb & -nb)
                lb += 1
        return lb

    def solve_mask(mask, budget):
        # Kernelise: drop isolated vertices, force leaf neighbours and
        # triangle-corner pairs in.
        forced = 0
        while True:
            changed = False
            m = mask
            while m:
                low = m & -m
                v = low.bit_length() - 1
                m ^= low
                nb = adj[v] & mask
                if nb == 0:
                    mask ^= low
                    changed = True
                elif nb & (nb - 1) == 0:
                    # Leaf v: its only neighbour belongs to some optimum.
                    forced += 1
                    mask &= ~nb
                    mask &= ~low
                    changed = True
                    break
                elif nb.bit_count() == 2:
                    a = (nb & -nb).bit_length() - 1
                    b = (nb ^ (nb & -nb)).bit_length() - 1
                    if (adj[a] >> b) & 1:
                        # Triangle v-a-b: some optimum contains a and b.
                        forced += 2
                        mask &= ~(nb | low)
                        changed = True
                        break
            if not changed:
                break
        if forced >= budget:
            return budget
        if mask == 0:
            return forced
        # Split into components and solve each on its own.
        rest = mask
        comps = []
        while rest:
            low = rest & -rest
            comp = low
            stack = [low.bit_length() - 1]
            rest ^= low
            while stack:
                v = stack.pop()
                nb = adj[v] & rest
                while nb:
                    l2 = nb & -nb
                    comp |= l2
                    rest ^= l2
                    stack.append(l2.bit_length() - 1)
                    nb ^= l2
            comps.append(comp)
        if len(comps) > 1:
            total = forced
            for comp in comps:
                total += solve_mask(comp, budget - total)
                if total >= budget:
                    return budget
            return total
        # One component: matching lower bound + branch on max degree.
        lb = matching_lb(mask)
        if forced + lb >= budget:
            return budget
        branch_v = -1
        branch_deg = -1
        branch_nb = 0
        m = mask
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            nb = adj[v] & mask
            dd = nb.bit_count()
            if dd > branch_deg:
                branch_deg = dd
                branch_v = v
                branch_nb = nb
        if branch_deg <= 2:
            # A connected component of maximum degree 2 with no leaves
            # left after kernelisation is a cycle (a path would still
            # have leaves); its optimum is ceil(k/2).
            return forced + (mask.bit_count() + 1) // 2
        room = budget - forced
        take_v = 1 + solve_mask(mask & ~BIT[branch_v], room - 1)
        if take_v < room:
            room = take_v
            if forced + lb >= budget or take_v <= lb:
                return forced + take_v
        take_nb = branch_deg + solve_mask(
            mask & ~branch_nb & ~BIT[branch_v], room - branch_deg)
        return forced + (take_v if take_v < take_nb else take_nb)

    return solve_mask((1 << n) - 1, n + 1)


def cover_size(adj, n):
    total = 0
    for comp, local in components(adj, n):
        m = len(comp)
        if m == 1:
            continue
        bip = bipartite_cover_size(local, m)
        if bip is not None:
            total += bip
            continue
        # Engine choice, tuned on random regular, G(n, p), planted and
        # reducible batches at n = 40: the kernelised cover search wins
        # whenever degrees vary (its leaf/triangle reductions and the
        # take-it-or-take-its-neighbours branch bite there, and on
        # planted covers the matching bound is nearly tight), while
        # near-regular components -- where no reduction fires and the
        # matching bound stays loose -- fall to the clique search on
        # the complement, whose colouring bound is strongest there.
        degs = [local[v].bit_count() for v in range(m)]
        deg_sum = sum(degs)
        near_regular = max(degs) - min(degs) <= 2
        if deg_sum <= 9 * m and (deg_sum <= 3.2 * m or not near_regular):
            total += vc_branch_and_bound(local, m)
        else:
            # Maximum independent set of G = maximum clique of complement(G).
            full = (1 << m) - 1
            cadj = [full & ~local[v] & ~BIT[v] for v in range(m)]
            total += m - max_clique_size(cadj, m)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(cover_size(adj, n)))
    return "\n".join(out) + "\n"


def main():
    if len(sys.argv) >= 3:
        # Explicit paths (local testing only; grading passes no arguments).
        with open(sys.argv[1], "rb") as fh:
            result = solve(fh.read())
        with open(sys.argv[2], "w") as fh:
            fh.write(result)
        return
    in_dir = "/input"
    if os.path.isdir(in_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        if names:
            names.sort()
            os.makedirs("/output", exist_ok=True)
            for name in names:
                with open(os.path.join(in_dir, name), "rb") as fh:
                    data = fh.read()
                result = solve(data)
                out_path = os.path.join("/output", name[:-3] + ".out")
                with open(out_path, "w") as fh:
                    fh.write(result)
            return
    # Local fallback (never used in grading, where stdin is closed):
    # read the batch from stdin and print the answers.
    data = sys.stdin.buffer.read()
    sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
