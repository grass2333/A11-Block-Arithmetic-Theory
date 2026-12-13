# vw2_calib.py -- word side (notes/W_word_side.md): exact calibration at (Q,D) = (41,65) by meet-in-the-middle.
# usage: python3 -B vw2_calib.py        (notes/W_word_side.md, calibration at (41,65))
# Every three-row word with totals (41,65) has D-Q = 24 = 2a + 5b (a = #row0/1 letters, b = #row2),
# so (a,b) in {(12,0),(7,2),(2,4)}, p = a+b, and total t-sum T = 41 - 3a - 8b.
# Split w = u v with |u| = p//2.  C_w = 3^{Q_v} C_u + 2^{D_u} C_v  (C of a word w.r.t. its own totals).
# For each divisor d of Delta count words with d | C_w exactly, by grouping on (Q,D) of halves.
import sys, os, itertools
from collections import Counter, defaultdict
from math import gcd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vw2_common import ROWS, letter, Cw, isprime

Q, D = 41, 65
Delta = 2 ** D - 3 ** Q
PR = [19, 29, 17021, 44835377399]
prod = 1
for l in PR:
    prod *= l
print("Delta =", Delta, " product of claimed primes equal:", prod == Delta,
      " primality:", [isprime(l) for l in PR])


def seqs(L, na, nb, T):
    """all sequences of L letters with exactly na row-0/1 letters, nb row-2 letters, t-sum <= T,
    yielded with (Q,D,C, used_t, na, nb)"""
    out = []

    def rec(pos, w, ca, cb, tt):
        if pos == L:
            out.append((tuple(w), ca, cb, tt))
            return
        for r in range(3):
            if r < 2 and ca >= na:
                continue
            if r == 2 and cb >= nb:
                continue
            for t in range(T - tt + 1):
                w.append(letter(r, t))
                rec(pos + 1, w, ca + (r < 2), cb + (r == 2), tt + t)
                w.pop()
    rec(0, [], 0, 0, 0)
    return out


divs = []
for mask in range(16):
    d = 1
    for i in range(4):
        if mask >> i & 1:
            d *= PR[i]
    divs.append(d)
count_div = Counter()
total = 0
for (a, b) in [(12, 0), (7, 2), (2, 4)]:
    p = a + b
    T = Q - 3 * a - 8 * b
    L1, L2 = p // 2, p - p // 2
    U = seqs(L1, a, b, T)
    V = seqs(L2, a, b, T)
    gu = defaultdict(list)
    for (w, ca, cb, tt) in U:
        qu = sum(x[0] for x in w); du = sum(x[1] for x in w)
        gu[(qu, du)].append(Cw(w))
    gv = defaultdict(list)
    for (w, ca, cb, tt) in V:
        qv = sum(x[0] for x in w); dv = sum(x[1] for x in w)
        gv[(qv, dv)].append(Cw(w))
    ntype = 0
    for (qu, du), CU in gu.items():
        key = (Q - qu, D - du)
        if key not in gv:
            continue
        CV = gv[key]
        qv = Q - qu
        ntype += len(CU) * len(CV)
        for d in divs:
            cv = Counter(c % d for c in CV)
            inv2 = pow(2, -du, d) if d > 1 else 0
            m3 = pow(3, qv, d)
            for c in CU:
                need = (-m3 * c * inv2) % d if d > 1 else 0
                count_div[d] += cv.get(need, 0)
    print("type (a,b)=(%d,%d) p=%d T=%d: |U|=%d |V|=%d words=%d" % (a, b, p, T, len(U), len(V), ntype))
    total += ntype
print("total linear words:", total, " (count with 1|C_w:", count_div[1], ")")
for l in PR:
    print("l=%d: #{l | C_w} = %d  fraction %.6f   1/l = %.6f  ratio %.4f" %
          (l, count_div[l], count_div[l] / total, 1 / l, count_div[l] * l / total))
print("counts for all divisors d of Delta with count>0:")
for d in sorted(divs):
    if count_div[d]:
        print("  d=%d  count=%d  expected(uniform)=%.3f" % (d, count_div[d], total / d))
print("divisors with count 0 (expected count):")
for d in sorted(divs):
    if not count_div[d]:
        print("  d=%d  expected %.4g" % (d, total / d))
mx = max(d for d in divs if count_div[d])
print("max gcd(Delta,C_w) =", mx, " = ", [l for l in PR if mx % l == 0], " den =", Delta // mx)
# exact gcd histogram by inclusion-exclusion over the boolean lattice
exact = {}
for d in sorted(divs, reverse=True):
    s = count_div[d]
    for e in divs:
        if e != d and e % d == 0:
            s -= exact[e]
    exact[d] = s
print("exact gcd histogram:", {d: exact[d] for d in sorted(divs) if exact[d]})
