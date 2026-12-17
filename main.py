"""Exact minimum vertex cover for batches of small undirected graphs.

Strategy, per connected component:
  * leaf reduction (some optimum cover contains a leaf's neighbour),
  * sparse components: two-colouring test, and Koenig's theorem
    (minimum cover = maximum matching) when bipartite,
  * otherwise a bitset maximum-clique branch-and-bound (MCQ) on the
    complement graph, since cover = n - maximum independent set.
    Colour classes of the complement are cliques of the original
    graph, which gives the pruning bound.
"""
import os
import sys

BIT = [1 << i for i in range(40)]


def matching(adj, left, comp, n):
    """Maximum bipartite matching size; left vertices matched into comp."""
    match_r = [-1] * n
    cnt = 0
    rest = []
    for u in left:
        m = adj[u] & comp
        placed = False
        while m:
            b = m & -m
            v = b.bit_length() - 1
            if match_r[v] < 0:
                match_r[v] = u
                placed = True
                break
            m ^= b
        if placed:
            cnt += 1
        else:
            rest.append(u)
    for u in rest:
        seen = [False] * n

        def aug(x):
            m = adj[x] & comp
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                if seen[v]:
                    continue
                seen[v] = True
                w = match_r[v]
                if w < 0 or aug(w):
                    match_r[v] = x
                    return True
            return False

        if aug(u):
            cnt += 1
    return cnt


def cover_bbmc(adj, core):
    """Minimum vertex cover of the induced subgraph on mask `core`."""
    verts = []
    m = core
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    hadj = [0] * 40  # complement adjacency inside core
    deg = [0] * 40
    for v in verts:
        hadj[v] = core & ~adj[v] & ~BIT[v]
        deg[v] = (adj[v] & core).bit_count()
    # Greedy independent-set incumbent from three vertex orders.
    bydeg = sorted(verts, key=deg.__getitem__)
    best = 0
    for order in (bydeg, verts, bydeg[::-1]):
        chosen = 0
        cnt = 0
        for v in order:
            if not adj[v] & chosen:
                chosen |= BIT[v]
                cnt += 1
        if cnt > best:
            best = cnt
    best_box = [best]

    def expand(p, depth):
        # Colour-sort p in the complement graph: each colour class is
        # a clique of the original graph, so colours bound how many
        # more independent vertices p can still contribute.
        order = []
        colors = []
        pp = p
        color = 0
        while pp:
            color += 1
            q = pp
            while q:
                b = q & -q
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                pp ^= b
                q &= adj[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best_box[0]:
                return
            v = order[i]
            new_p = p & hadj[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best_box[0]:
                best_box[0] = depth + 1
            p ^= BIT[v]

    expand(core, 0)
    return len(verts) - best_box[0]


def solve_mask(adj, mask, n):
    """Minimum vertex cover of the induced subgraph on `mask`."""
    ans = 0
    active = mask
    while active:
        start = active & -active
        comp = 0
        frontier = start
        seen = start
        while frontier:
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & active & ~seen
            seen |= frontier
        active &= ~comp
        size = comp.bit_count()
        if size <= 1:
            continue
        ec = 0
        mindeg = 99
        mm = comp
        while mm:
            b = mm & -mm
            d = (adj[b.bit_length() - 1] & comp).bit_count()
            ec += d
            if d < mindeg:
                mindeg = d
            mm ^= b
        ec //= 2
        if mindeg <= 1:
            # Leaf reduction, then solve what remains (it may split).
            rem = comp
            added = 0
            while True:
                mm = rem
                leaf = -1
                nb = 0
                while mm:
                    b = mm & -mm
                    v = b.bit_length() - 1
                    mm ^= b
                    d = adj[v] & rem
                    if d == 0:
                        rem ^= b
                        leaf = -2
                        break
                    if d & (d - 1) == 0:
                        leaf = v
                        nb = d
                        break
                if leaf == -1:
                    break
                if leaf == -2:
                    continue
                added += 1
                rem &= ~nb & ~BIT[leaf]
            ans += added
            if rem:
                ans += solve_mask(adj, rem, n)
            continue
        if ec * 2 <= size * 3:
            # Sparse: try two-colouring; bipartite means Koenig applies.
            seen_even = start
            seen_odd = 0
            level = start
            parity = 0
            bip = True
            left_mask = start
            while level:
                nxt = 0
                f = level
                while f:
                    b = f & -f
                    nxt |= adj[b.bit_length() - 1]
                    f ^= b
                nxt &= comp
                if parity == 0:
                    if nxt & seen_even:
                        bip = False
                    nxt &= ~seen_odd
                    seen_odd |= nxt
                    parity = 1
                else:
                    if nxt & seen_odd:
                        bip = False
                    nxt &= ~seen_even
                    seen_even |= nxt
                    left_mask |= nxt
                    parity = 0
                level = nxt
            if bip:
                left = []
                mm = left_mask
                while mm:
                    b = mm & -mm
                    left.append(b.bit_length() - 1)
                    mm ^= b
                ans += matching(adj, left, comp, n)
                continue
        ans += cover_bbmc(adj, comp)
    return ans


def solve_graph(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    return solve_mask(adj, active, n)


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(solve_graph(adj, n)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = [x for x in os.listdir("/input") if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = run(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
