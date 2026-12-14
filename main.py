import os

BIT = [1 << i for i in range(40)]


def clique_cover(adj, mask):
    """Greedy partition into cliques: an upper bound on the independence number."""
    cnt = 0
    while mask:
        cnt += 1
        b = mask & -mask
        mask ^= b
        cand = adj[b.bit_length() - 1] & mask
        while cand:
            b = cand & -cand
            mask ^= b
            cand &= adj[b.bit_length() - 1] & mask
    return cnt


def cover_sparse(n, adj):
    """Branch and bound on the independence number for very sparse graphs.

    Vertices of degree at most one are always taken into the independent
    set; otherwise branch on a vertex of maximum degree (take it, or drop
    it), pruning with the remaining vertex count and a clique-cover bound.
    Returns the minimum vertex cover size, n - alpha.
    """
    full = (1 << n) - 1
    # Greedy minimum-degree independent set as the initial lower bound.
    mask = full
    best = 0
    while mask:
        mm = mask
        bd = 99
        bv = 0
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & mask).bit_count()
            if d < bd:
                bd = d
                bv = v
            if d <= 1:
                break
        best += 1
        mask &= ~(adj[bv] | BIT[bv])
    best = [best]

    def search(mask, cur):
        while mask:
            if cur + mask.bit_count() <= best[0]:
                return
            mm = mask
            mx = -1
            mv = 0
            leaf = -1
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > mx:
                    mx = d
                    mv = v
            if leaf >= 0:
                cur += 1
                mask &= ~(adj[leaf] | BIT[leaf])
                continue
            break
        if not mask:
            if cur > best[0]:
                best[0] = cur
            return
        if cur + clique_cover(adj, mask) <= best[0]:
            return
        search(mask & ~(adj[mv] | BIT[mv]), cur + 1)
        search(mask & ~BIT[mv], cur)

    search(full, 0)
    return n - best[0]


def cover_clique(n, adj, relabel):
    """Maximum clique search (Tomita-style colouring bound) on the complement.

    A minimum vertex cover is the complement of a maximum independent set,
    which is a maximum clique of the complement graph.  Colour classes are
    extracted with bitmask operations; vertices are optionally relabelled
    by increasing degree so the lowest set bit is a good colouring choice.
    Returns the minimum vertex cover size, n - alpha.
    """
    if relabel and n >= 24:
        # Relabelling only pays for itself on larger graphs.
        order = [v for _, v in sorted((adj[v].bit_count(), v) for v in range(n))]
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        nadj = [0] * n
        for i, v in enumerate(order):
            m = adj[v]
            nm = 0
            while m:
                b = m & -m
                m ^= b
                nm |= BIT[pos[b.bit_length() - 1]]
            nadj[i] = nm
        adj = nadj
    full = (1 << n) - 1
    cadj = [full ^ adj[i] ^ BIT[i] for i in range(n)]
    # Greedy minimum-degree independent set as the initial lower bound.
    mask = full
    best = 0
    while mask:
        mm = mask
        bd = 99
        bv = 0
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & mask).bit_count()
            if d < bd:
                bd = d
                bv = v
            if d <= 1:
                break
        best += 1
        mask &= ~(adj[bv] | BIT[bv])
    best = [best]

    def colour(mask):
        out = []
        cols = []
        colour_no = 0
        while mask:
            colour_no += 1
            cand = mask
            while cand:
                b = cand & -cand
                v = b.bit_length() - 1
                out.append(v)
                cols.append(colour_no)
                mask ^= b
                cand &= mask & ~cadj[v]
        return out, cols

    def expand(verts, cols, depth):
        pref = [0] * (len(verts) + 1)
        s = 0
        for i, v in enumerate(verts):
            pref[i] = s
            s |= BIT[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + cols[i] <= best[0]:
                return
            v = verts[i]
            new_mask = pref[i] & cadj[v]
            if new_mask:
                nv, nc = colour(new_mask)
                expand(nv, nc, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1

    verts, cols = colour(full)
    expand(verts, cols, 0)
    return n - best[0]


def cover_component(n, adj):
    avg_deg = sum(a.bit_count() for a in adj) / n
    if avg_deg < 2.6:
        return cover_sparse(n, adj)
    return cover_clique(n, adj, avg_deg < 14)


def cover(n, adj):
    """Minimum vertex cover size, splitting into connected components."""
    mask = 0
    for v in range(n):
        if adj[v]:
            mask |= BIT[v]
    if not mask:
        return 0
    total = 0
    while mask:
        # Flood-fill one component.
        b = mask & -mask
        reach = b
        frontier = b
        while frontier:
            nb = 0
            f = frontier
            while f:
                bb = f & -f
                f ^= bb
                nb |= adj[bb.bit_length() - 1]
            frontier = nb & mask & ~reach
            reach |= frontier
        mask &= ~reach
        if not mask and reach.bit_count() == n:
            return cover_component(n, adj)
        # Extract the component as its own small graph.
        verts = []
        m = reach
        while m:
            b = m & -m
            verts.append(b.bit_length() - 1)
            m ^= b
        pos = [-1] * n
        for i, v in enumerate(verts):
            pos[v] = i
        cadj = [0] * len(verts)
        for i, v in enumerate(verts):
            m = adj[v]
            nm = 0
            while m:
                b = m & -m
                m ^= b
                nm |= BIT[pos[b.bit_length() - 1]]
            cadj[i] = nm
        total += cover_component(len(verts), cadj)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    p = 1
    for _ in range(nums[0]):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[p]
            v = nums[p + 1]
            p += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(cover(n, adj)))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
