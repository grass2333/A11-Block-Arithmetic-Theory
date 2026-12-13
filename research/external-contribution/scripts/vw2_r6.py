# vw2_r6.py -- integral cycles of the scaled three-row systems J' = k J (k odd, 3 \nmid k, k <= KMAX).
# usage: python3 -B vw2_r6.py           (notes/W_word_side.md, R6, word scan)
# Two independent routes:
#  (I) direct word scan: all cyclic words of p <= PMAX letters (r,t), t <= TMAX; integrality of the
#      scaled system <=> den(w) = |Delta|/gcd(Delta,C_w) divides k.  Cycle values Y = k C_w / Delta.
#      Each cycle is then re-run exactly through the block maps 2^{d+t} Y' = 3^{q+t} Y + 2^t k J.
#  (II) the 3x+k Syracuse picture: n = 4Y - k; check that each block of an integral cycle
#      is an honest 3x+k Syracuse segment (run of 1-exponents of length a = a_min+t then bridge
#      (2,2) / (3) / (2,5)), and conversely parse the classical 3x+1 cycles 1,-1,-5,-17.
import sys, os
from math import gcd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vw2_common import ROWS, letter, Cw, totals

KMAX = 1500; PMAX = 3; TMAX = 20
AMIN = [1, 2, 6]
BR = [(2, 2), (3,), (2, 5)]


def v2(n):
    n = abs(n); c = 0
    while n % 2 == 0:
        n //= 2; c += 1
    return c


def syr_word(Y, r, t, k):
    """exponents of the 3x+k Syracuse orbit of n = 4Y - k for a_min+t+len(bridge) steps"""
    n = 4 * Y - k
    ex = []
    for _ in range(AMIN[r] + t + len(BR[r])):
        m = 3 * n + k
        e = v2(m)
        ex.append(e)
        n = m >> e if m > 0 else -((-m) >> e)
    return ex, n


def canon(rw):
    # canonical rotation of a cyclic word
    rots = [tuple(rw[i:] + rw[:i]) for i in range(len(rw))]
    return min(rots)


letters = [(r, t) for r in range(3) for t in range(TMAX + 1)]
found = {}
import itertools
for p in range(1, PMAX + 1):
    for rw in itertools.product(letters, repeat=p):
        rw = list(rw)
        c = canon(rw)
        if c != tuple(rw):
            continue
        # primitive word (not a power)
        if any(p % s == 0 and rw == rw[:s] * (p // s) for s in range(1, p)):
            continue
        w = [letter(r, t) for r, t in rw]
        Q, D = totals(w)
        Delta = 2 ** D - 3 ** Q
        C = Cw(w)
        den = abs(Delta) // gcd(Delta, C)
        if den > KMAX:
            continue
        for k in range(den, KMAX + 1, den):
            if k % 2 == 0 or k % 3 == 0:
                continue
            # cycle values (all rotations)
            Ys = []
            for i in range(p):
                wi = w[i:] + w[:i]
                Ys.append(k * Cw(wi) // Delta)
                assert (k * Cw(wi)) % Delta == 0
            # exact block re-run
            for i in range(p):
                q, d, J = w[i]
                assert 2 ** d * Ys[(i + 1) % p] == 3 ** q * Ys[i] + J * k
            g = 0
            for y in Ys:
                g = gcd(g, y)
            if gcd(g, k) != 1:
                continue    # non-primitive: multiple of a smaller-k cycle
            # 3x+k Syracuse validity of each block
            ok = True
            for i, (r, t) in enumerate(rw):
                ex, nend = syr_word(Ys[i], r, t, k)
                if ex != [1] * (AMIN[r] + t) + list(BR[r]) or nend != 4 * Ys[(i + 1) % p] - k:
                    ok = False
            found[(k, c)] = (p, Q, D, Delta, min(Ys, key=abs), ok, max(abs(4 * y - k) for y in Ys))
print("direct scan p<=%d, t<=%d, k<=%d (k odd, 3 nmid k), primitive cycles:" % (PMAX, TMAX, KMAX))
for (k, c), (p, Q, D, Delta, ym, ok, nmax) in sorted(found.items(), key=lambda z: (z[1][0], z[0][0])):
    word = " ".join("%d%s" % (r, "^%d" % t if t else "") for r, t in c)
    print("  k=%4d p=%d Q=%d D=%d Delta=%d  minY=%d  [%s]  honest 3x+k orbit: %s  max|n_blockstart|=%d"
          % (k, p, Q, D, Delta, ym, word, ok, nmax))
print("total", len(found), "; with k=1:", sum(1 for (k, c) in found if k == 1))

# classical 3x+1 cycles: exponent words and parse into blocks (maximal runs >= 2 must be bridges)
for n0 in [1, -1, -5, -17]:
    n = n0; ex = []
    while True:
        m = 3 * n + 1
        e = v2(m); ex.append(e)
        n = m >> e if m > 0 else -((-m) >> e)
        if n == n0:
            break
    # cyclic maximal runs of exponents >= 2
    L = len(ex)
    runs = []
    if all(e >= 2 for e in ex) or all(e == 1 for e in ex):
        runs = None
    else:
        st = next(i for i in range(L) if ex[i] >= 2 and ex[i - 1] == 1)
        e2 = ex[st:] + ex[:st]
        cur = []
        for e in e2:
            if e >= 2:
                cur.append(e)
            elif cur:
                runs.append(tuple(cur)); cur = []
        if cur:
            runs.append(tuple(cur))
    parses = runs is not None and all(rr in [tuple(b) for b in BR] for rr in runs)
    print("3x+1 cycle %d: exponents %s ; bridges %s ; parses into three rows: %s" % (n0, ex, runs, parses))
