"""Exact minimum vertex cover for batches of graphs (N <= 40, T <= 64).

Reads the batch from the single file in /input and writes one answer per
graph to the matching file in /output, as the bounty requires.  With no
/input directory it falls back to stdin/stdout for local sample checks.

Method, per graph (all exact, deterministic, standard library only):

* Split into connected components and solve each apart.
* A bipartite component is answered by Koenig's theorem: the size of a
  maximum matching (greedy pre-match plus Kuhn augmenting paths), found
  after a bitset BFS two-colouring.  This covers trees and forests too.
* Otherwise kernelise the component: isolated vertices join the
  independent set, leaves join it together with the removal of their
  neighbours (batch form), and a degree-2 vertex whose neighbours are
  non-adjacent is folded with them into one vertex
  (alpha(G) = 1 + alpha(folded G)).
* The remaining core is solved as a maximum clique in the complement
  graph (alpha = omega of the complement, cover = N - alpha) by a
  bitset branch-and-bound (BBMC style): greedy colouring of the
  candidate set gives the bound, vertices branch in reverse colour
  order.  A greedy independent set seeds the incumbent; sparse
  heterogeneous graphs are first relabelled by degree so the colouring
  picks high-degree complement vertices early.

Adjacency is stored as Python int bitmasks throughout.
"""

import os

_BITS = [1 << i for i in range(64)]


def _components(adj, mask):
    """Connected components of `mask` as a list of vertex bitmasks."""
    comps = []
    rest = mask
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nbrs & rest & ~comp
            comp |= frontier
        comps.append(comp)
        rest &= ~comp
    return comps


def _bipartite_cover(n, adj, mask):
    """Minimum vertex cover size if the component is bipartite, else None.

    By Koenig's theorem this equals the maximum matching size.
    """
    colour = [0, 0]
    seen = 0
    rest = mask
    while rest:
        seed = rest & -rest
        frontier = seed
        seen |= seed
        colour[0] |= seed
        side = 0
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            nbrs &= mask
            if nbrs & colour[side]:
                return None
            frontier = nbrs & ~seen
            seen |= frontier
            colour[side ^ 1] |= frontier
            side ^= 1
        rest = mask & ~seen
    if colour[0].bit_count() > colour[1].bit_count():
        colour = [colour[1], colour[0]]
    left_mask, right_mask = colour
    lefts = []
    mm = left_mask
    while mm:
        b = mm & -mm
        lefts.append(b.bit_length() - 1)
        mm ^= b
    lefts.sort(key=lambda v: (adj[v] & right_mask).bit_count())
    match_r = [-1] * n
    match_l = [-1] * n
    matched = 0
    free_right = right_mask
    for v in lefts:  # greedy pre-match
        nb = adj[v] & free_right
        if nb:
            u = (nb & -nb).bit_length() - 1
            match_r[u] = v
            match_l[v] = u
            free_right &= ~(1 << u)
            matched += 1
    seen_arr = [0] * n
    stamp = 0

    def augment(v):
        nb = adj[v] & right_mask
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if seen_arr[u] == stamp:
                continue
            seen_arr[u] = stamp
            w = match_r[u]
            if w < 0 or augment(w):
                match_r[u] = v
                match_l[v] = u
                return True
        return False

    for v in lefts:
        if match_l[v] < 0:
            stamp += 1
            if augment(v):
                matched += 1
    return matched


def _max_clique_complement(adjc, mask, incumbent):
    """Size of a maximum clique in the graph with adjacency `adjc`,
    restricted to `mask`, given a lower bound `incumbent`."""
    best = [incumbent]

    def expand(cands, depth):
        if depth + cands.bit_count() <= best[0]:
            return
        # Greedy colouring: vertices packed as (colour << 6) | vertex,
        # in non-decreasing colour order.
        verts = []
        p = cands
        colour = 0
        while p:
            colour += 64
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                verts.append(colour | v)
                p &= ~b
                avail &= ~(b | adjc[v])
        while verts:
            cv = verts.pop()
            if depth + (cv >> 6) <= best[0]:
                return
            v = cv & 63
            new_cands = cands & adjc[v]
            if new_cands:
                expand(new_cands, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            cands &= ~(1 << v)

    expand(mask, 0)
    return best[0]


def solve_one(n, adj):
    """Size of a minimum vertex cover of the graph (n, adj bitmasks)."""
    if n <= 1:
        return 0
    degs = [a.bit_count() for a in adj]
    avg_deg = sum(degs) / n
    if avg_deg < 9 and max(degs) - min(degs) >= 6:
        # Relabel by increasing degree: colouring the complement then
        # picks its high-degree vertices first.
        order = sorted(range(n), key=degs.__getitem__)
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        relabelled = [0] * n
        for i, v in enumerate(order):
            m = adj[v]
            nm = 0
            while m:
                b = m & -m
                nm |= _BITS[pos[b.bit_length() - 1]]
                m ^= b
            relabelled[i] = nm
        adj = relabelled
        degs = [degs[v] for v in order]
    full = (1 << n) - 1
    adjc = [full ^ adj[v] ^ _BITS[v] for v in range(n)]
    cheap_order = None
    total = 0
    for comp in _components(adj, full):
        csize = comp.bit_count()
        if csize < 3:
            total += csize - 1 if csize == 2 else 0
            continue
        cover = _bipartite_cover(n, adj, comp)
        if cover is not None:
            total += cover
            continue
        # Kernelise: isolated vertices, leaves, degree-2 folding.
        mask = comp
        add = 0
        cadj = adj
        folded = False
        while True:
            iso = 0
            leaves = []
            fold_v = -1
            fold_nb = 0
            fold_a = fold_b = -1
            mm = mask
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                nb = cadj[v] & mask
                d = nb.bit_count()
                if d == 0:
                    iso |= b
                elif d == 1:
                    leaves.append((v, nb))
                elif d == 2 and fold_v < 0:
                    a = (nb & -nb).bit_length() - 1
                    b2 = (nb ^ _BITS[a]).bit_length() - 1
                    if not (cadj[a] >> b2) & 1:
                        fold_v, fold_nb, fold_a, fold_b = v, nb, a, b2
            if iso or leaves:
                removed = iso
                add += iso.bit_count()
                for v, nb in leaves:
                    b = _BITS[v]
                    if not removed & b:
                        add += 1
                        removed |= b | nb
                mask &= ~removed
                if not mask:
                    break
                continue
            if fold_v >= 0:
                if cadj is adj:
                    cadj = adj[:]
                nbset = (cadj[fold_a] | cadj[fold_b]) & mask
                nbset &= ~(fold_nb | _BITS[fold_v])
                cadj[fold_v] = nbset
                mm = nbset
                while mm:
                    b = mm & -mm
                    u = b.bit_length() - 1
                    mm ^= b
                    cadj[u] = (cadj[u] & ~fold_nb) | _BITS[fold_v]
                add += 1
                folded = True
                mask &= ~fold_nb
                if not mask:
                    break
                continue
            break
        if not mask:
            total += csize - add
            continue
        # Greedy independent-set incumbent for the core.
        if avg_deg >= 8:
            if cheap_order is None:
                cheap_order = sorted(range(n), key=degs.__getitem__)
            blocked = 0
            incumbent = 0
            for v in cheap_order:
                b = _BITS[v]
                if mask & b and not blocked & b:
                    incumbent += 1
                    blocked |= cadj[v] | b
        else:
            rest = mask
            incumbent = 0
            while rest:
                bv = -1
                bd = 99
                mm = rest
                while mm:
                    b = mm & -mm
                    v = b.bit_length() - 1
                    mm ^= b
                    d = (cadj[v] & rest).bit_count()
                    if d < bd:
                        bd = d
                        bv = v
                incumbent += 1
                rest &= ~(cadj[bv] | _BITS[bv])
        if folded:
            core_adj = [full ^ cadj[v] ^ _BITS[v] for v in range(n)]
        else:
            core_adj = adjc
        alpha = add + _max_clique_complement(core_adj, mask, incumbent)
        total += csize - alpha
    return total


def solve_batch(data):
    """Solve a whole input batch (bytes) and return the output bytes."""
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    answers = []
    i = 1
    bits = _BITS
    for _ in range(ints[0]):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        seg = ints[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(solve_one(n, adj)))
    return ("\n".join(answers) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            out = solve_batch(f.read())
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        try:
            f = open("/output/" + out_name, "wb")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            f = open("/output/" + out_name, "wb")
        with f:
            f.write(out)
    else:
        os.write(1, solve_batch(open(0, "rb").read()))


if __name__ == "__main__":
    main()
