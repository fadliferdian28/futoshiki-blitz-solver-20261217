"""Futoshiki solver: bitmask domains, queue propagation, hidden singles, MRV.

Each cell's possible values are a bitmask (bit v set means value v is still
possible).  Inequality chains give every cell a static lower and upper bound
before search starts.  Propagation is queue-driven: a singleton leaves its
row and column, and each inequality trims the smaller cell below the larger
cell's maximum and the larger cell above the smaller cell's minimum.  When
the queue drains, hidden singles in every row and column are assigned, then
search branches on the cell with the fewest remaining values.
"""

FULL = [0] * 9
LT = [0] * 10
GT = [0] * 10
for _n in range(9):
    FULL[_n] = (1 << (_n + 1)) - 2
for _v in range(10):
    LT[_v] = (1 << _v) - 2 if _v >= 2 else 0
    GT[_v] = ~((1 << (_v + 1)) - 1)

_TABLES = {}


def tables(n):
    t = _TABLES.get(n)
    if t is None:
        peers = []
        for r in range(n):
            for c in range(n):
                p = [r * n + cc for cc in range(n) if cc != c]
                p += [rr * n + c for rr in range(n) if rr != r]
                peers.append(p)
        units = [[r * n + c for c in range(n)] for r in range(n)]
        units += [[r * n + c for r in range(n)] for c in range(n)]
        t = (peers, units)
        _TABLES[n] = t
    return t


def propagate(dom, queue, peers, less, greater):
    inq = bytearray(len(dom))
    stack = list(queue)
    for i in stack:
        inq[i] = 1
    while stack:
        i = stack.pop()
        inq[i] = 0
        d = dom[i]
        if d == 0:
            return False
        if d & (d - 1) == 0:
            nd = ~d
            for p in peers[i]:
                pd = dom[p]
                if pd & d:
                    pd &= nd
                    if pd == 0:
                        return False
                    dom[p] = pd
                    if not inq[p]:
                        inq[p] = 1
                        stack.append(p)
        gt = GT[(d & -d).bit_length() - 1]
        for b in less[i]:
            bd = dom[b]
            nb = bd & gt
            if nb != bd:
                if nb == 0:
                    return False
                dom[b] = nb
                if not inq[b]:
                    inq[b] = 1
                    stack.append(b)
        lt = LT[d.bit_length() - 1]
        for a in greater[i]:
            ad = dom[a]
            na = ad & lt
            if na != ad:
                if na == 0:
                    return False
                dom[a] = na
                if not inq[a]:
                    inq[a] = 1
                    stack.append(a)
    return True


def hidden_singles(dom, units, full):
    assigns = []
    for unit in units:
        once = 0
        twice = 0
        assigned = 0
        for i in unit:
            d = dom[i]
            if d & (d - 1) == 0:
                assigned |= d
            twice |= once & d
            once |= d
        if once != full:
            return None
        h = once & ~twice & ~assigned
        while h:
            bit = h & -h
            h ^= bit
            for i in unit:
                if dom[i] & bit:
                    assigns.append((i, bit))
                    break
    return assigns


def search(dom, peers, units, less, greater, full, queue):
    if not propagate(dom, queue, peers, less, greater):
        return None
    while True:
        assigns = hidden_singles(dom, units, full)
        if assigns is None:
            return None
        q = []
        for i, bit in assigns:
            if dom[i] & bit == 0:
                return None
            if dom[i] != bit:
                dom[i] = bit
                q.append(i)
        if not q:
            break
        if not propagate(dom, q, peers, less, greater):
            return None
    best = -1
    bestc = 99
    bestd = 0
    for i, d in enumerate(dom):
        c = d.bit_count()
        if 1 < c < bestc:
            bestc = c
            best = i
            bestd = d
            if c == 2:
                break
    if best < 0:
        return dom
    d = bestd
    while d:
        bit = d & -d
        d ^= bit
        nd = dom[:]
        nd[best] = bit
        r = search(nd, peers, units, less, greater, full, [best])
        if r is not None:
            return r
    return None


def solve(n, grid, ineq):
    m = n * n
    peers, units = tables(n)
    less = [[] for _ in range(m)]
    greater = [[] for _ in range(m)]
    for a, b in ineq:
        less[a].append(b)
        greater[b].append(a)
    lo = [1] * m
    hi = [n] * m
    for _ in range(n):
        changed = False
        for a, b in ineq:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break
    full = FULL[n]
    dom = [0] * m
    for i in range(m):
        g = grid[i]
        if g:
            dom[i] = 1 << g
        else:
            dom[i] = full & GT[lo[i] - 1] & LT[hi[i] + 1]
    return search(dom, peers, units, less, greater, full, range(m))


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, grid, ineq)
        for r in range(n):
            base = r * n
            out.append(" ".join(str(sol[base + c].bit_length() - 1)
                                 for c in range(n)))
    return "\n".join(out) + "\n"


def main():
    import os
    import sys
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for nm in os.listdir(indir):
            if nm.endswith(".in"):
                name = nm
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.write(run(sys.stdin.buffer.read()))
        return
    with open(os.path.join(indir, name), "rb") as f:
        text = run(f.read())
    if not os.path.isdir(outdir):
        os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, name[:-3] + ".out"), "w") as f:
        f.write(text)


if __name__ == "__main__":
    main()
