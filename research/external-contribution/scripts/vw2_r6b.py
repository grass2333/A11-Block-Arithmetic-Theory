# vw2_r6b.py -- independent 3x+k cycle search (odd starts |n| < NMAX), then three-row parse.
# usage: python3 -B vw2_r6b.py [KMAX [NMAX]]   (defaults 1500 30000; notes/W_word_side.md, R6, trajectory search)
# Parse rule: cyclic exponent word; every maximal run of exponents >= 2 must be a bridge
# (2,2)->row0 (needs >=1 preceding 1s), (3)->row1 (>=2), (2,5)->row2 (>=6); t = #1s - a_min.
import sys
from math import gcd
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 30000
BR = {(2, 2): (0, 1), (3,): (1, 2), (2, 5): (2, 6)}


def step(n, k):
    m = 3 * n + k
    e = (m & -m).bit_length() - 1
    return m >> e, e


res = []
for k in range(1, KMAX + 1, 2):
    if k % 3 == 0:
        continue
    seen = set()
    cycles = []
    for n0 in list(range(1, NMAX, 2)) + list(range(-1, -NMAX, -2)):
        if n0 in seen:
            continue
        path = {}
        order = []
        n = n0
        while n not in seen and n not in path and abs(n) < 10 ** 16 and len(order) < 20000:
            path[n] = len(order); order.append(n)
            n, _ = step(n, k)
        if n in path:
            cycles.append(order[path[n]:])
        seen.update(order)
    for cyc in cycles:
        g = 0
        for x in cyc:
            g = gcd(g, x)
        if gcd(g, k) > 1:
            continue
        ex = [step(x, k)[1] for x in cyc]
        L = len(ex)
        if all(e == 1 for e in ex) or all(e >= 2 for e in ex):
            continue
        st = next(i for i in range(L) if ex[i] == 1 and ex[i - 1] >= 2)
        e2 = ex[st:] + ex[:st]
        blocks = []; i = 0; ok = True
        while i < L:
            j = i
            while j < L and e2[j] == 1:
                j += 1
            a = j - i
            b0 = j
            while j < L and e2[j] >= 2:
                j += 1
            br = tuple(e2[b0:j])
            if br not in BR or a < BR[br][1]:
                ok = False; break
            blocks.append((BR[br][0], a - BR[br][1]))
            i = j
        if ok:
            res.append((k, len(blocks), blocks, min(cyc, key=abs)))
for r in sorted(res, key=lambda z: (z[1], z[0])):
    print("k=%d p=%d blocks=%s min|n|=%d" % r)
print("total parsed primitive cycles:", len(res), " max p:", max(r[1] for r in res) if res else None)
