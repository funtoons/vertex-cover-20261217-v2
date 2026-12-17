import os

BIT = [1 << i for i in range(40)]


def matching_size(adj, side_a, pos_b, nb):
    """Maximum bipartite matching (Kuhn) from side_a vertices.

    pos_b maps a vertex on the other side to its index in range(nb), or -1.
    """
    neighbours = []
    for v in side_a:
        lst = []
        m = adj[v]
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            j = pos_b[u]
            if j >= 0:
                lst.append(j)
        neighbours.append(lst)
    match_b = [-1] * nb
    # Greedy warm start: take any free neighbour first.
    order = sorted(range(len(side_a)), key=lambda i: len(neighbours[i]))
    matched_a = [False] * len(side_a)
    size = 0
    for i in order:
        for j in neighbours[i]:
            if match_b[j] < 0:
                match_b[j] = i
                matched_a[i] = True
                size += 1
                break

    def augment(i, seen):
        for j in neighbours[i]:
            if seen[j]:
                continue
            seen[j] = True
            if match_b[j] < 0 or augment(match_b[j], seen):
                match_b[j] = i
                return True
        return False

    for i in order:
        if not matched_a[i]:
            if augment(i, [False] * nb):
                size += 1
    return size


def mcs_cover(adj, comp, k, deg_hint=None):
    """Minimum vertex cover of one component.

    Maximum clique in the complement graph (bitset branch and bound with a
    greedy-colouring bound); cover = k - alpha. deg_hint, when given, holds
    the degree of each vertex inside comp.
    """
    verts = []
    deg = deg_hint if deg_hint is not None else [0] * 40
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts.append(v)
        if deg_hint is None:
            deg[v] = (adj[v] & comp).bit_count()
    degs = [deg[v] for v in verts]
    if sum(degs) <= 8 * k and max(degs) - min(degs) >= 4:
        # Sparse, irregular core: relabel so low-degree vertices carry the
        # high bits. The colouring below picks the highest set bit first,
        # which then starts each colour class at a low-degree vertex and
        # keeps the colour bound tight on such cores.
        order = sorted(verts, key=deg.__getitem__)
        pos = [0] * 40
        for i, v in enumerate(order):
            pos[v] = k - 1 - i
        new_adj = [0] * k
        new_deg = [0] * 40
        for v in verts:
            pm = 0
            mm = adj[v] & comp
            while mm:
                lsb = mm & -mm
                u = lsb.bit_length() - 1
                mm ^= lsb
                pm |= BIT[pos[u]]
            new_adj[pos[v]] = pm
            new_deg[pos[v]] = deg[v]
        adj = new_adj
        deg = new_deg
        comp = (1 << k) - 1
        verts = list(range(k))
        degs = [deg[v] for v in verts]
    cadj = [0] * 40
    for v in verts:
        cadj[v] = comp ^ adj[v] ^ BIT[v]
    best = 0
    if max(degs) > min(degs):
        # Greedy independent set taking low-degree vertices first.
        cand = comp
        c = 0
        for v in sorted(verts, key=deg.__getitem__):
            if cand >> v & 1:
                c += 1
                cand &= cadj[v]
        best = c
    for mode in range(2):
        cand = comp
        c = 0
        while cand:
            if mode == 0:
                v = cand.bit_length() - 1
            else:
                v = (cand & -cand).bit_length() - 1
            c += 1
            cand &= cadj[v]
        if c > best:
            best = c
    bl = int.bit_length

    def expand(rsize, cand):
        nonlocal best
        # Greedy colouring of the complement: a colour class is a clique
        # of the original graph, so extending it keeps only neighbours.
        lst = []
        colour = 0
        p = cand
        while p:
            colour += 1
            avail = p
            cc = colour << 6
            while avail:
                v = bl(avail) - 1
                lst.append(v | cc)
                p ^= BIT[v]
                avail &= adj[v]
        for x in reversed(lst):
            if rsize + (x >> 6) <= best:
                return
            v = x & 63
            new = cand & cadj[v]
            if new:
                if not new & (new - 1):
                    if rsize + 2 > best:
                        best = rsize + 2
                else:
                    expand(rsize + 1, new)
            elif rsize + 1 > best:
                best = rsize + 1
            cand ^= BIT[v]

    expand(0, comp)
    return k - best


def component_cover(adj, comp, colour_a, colour_b, bipartite, deg_hint=None):
    k = comp.bit_count()
    if k <= 2:
        return k - 1 if k == 2 else 0
    if bipartite:
        # Koenig: minimum vertex cover = maximum matching. On a dense
        # bipartite component the complement search below is cheaper than
        # building matching adjacency lists, so only match when sparse.
        if colour_a.bit_count() > colour_b.bit_count():
            colour_a, colour_b = colour_b, colour_a
        side_a = []
        edges = 0
        m = colour_a
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            side_a.append(v)
            edges += (adj[v] & comp).bit_count()
            m ^= lsb
        if edges <= 4 * k:
            pos_b = [-1] * 40
            idx = 0
            m = colour_b
            while m:
                lsb = m & -m
                pos_b[lsb.bit_length() - 1] = idx
                idx += 1
                m ^= lsb
            return matching_size(adj, side_a, pos_b, idx)
    return mcs_cover(adj, comp, k, deg_hint)


def solve_graph(n, adj):
    active = (1 << n) - 1
    add = 0
    deg = [0] * 40
    # Leaf / isolated reductions: a leaf's neighbour is in some minimum
    # cover; an isolated vertex is in none.
    while True:
        changed = False
        m = active
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if not active & lsb:
                continue
            nb = adj[v] & active
            deg[v] = nb.bit_count()
            if not nb:
                active ^= lsb
                changed = True
            elif not nb & (nb - 1):
                u = nb.bit_length() - 1
                add += 1
                active &= ~(lsb | BIT[u])
                changed = True
        if not changed:
            break
    total = add
    rem = active
    while rem:
        # One frontier walk finds the component and two-colours it; a
        # same-colour edge marks it non-bipartite but the walk continues
        # so the whole component is still collected.
        seed = rem & -rem
        colour_a = seed
        colour_b = 0
        frontier = seed
        seen = seed
        on_a = True
        bipartite = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nb |= adj[v]
            nb &= rem
            if nb & (colour_a if on_a else colour_b):
                bipartite = False
            frontier = nb & ~seen
            seen |= frontier
            if on_a:
                colour_b |= frontier
            else:
                colour_a |= frontier
            on_a = not on_a
        comp = seen
        rem ^= comp
        hint = deg if comp == active else None
        total += component_cover(adj, comp, colour_a, colour_b, bipartite, hint)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for u, v in zip(nums[i:i + 2 * m:2], nums[i + 1:i + 2 * m:2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        i += 2 * m
        answers.append(str(solve_graph(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
