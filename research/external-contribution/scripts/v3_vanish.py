"""V3: do vanishing windows (X1 = 0 with beta empty, or X2 = 0 with gamma empty) occur for A11 letter triples?
Exhaustive over letters 1,3 = A11 blocks with m<=Mmax, bridges of length<=Lmax with k<=Kmax; letter 2 = all A11 blocks
with v2 = v1 + v3."""
from fractions import Fraction as Fr
import itertools, sys

def a11_block(m, ks):
    K = sum(ks); mp = len(ks); c = 0; part = 0
    for j, k in enumerate(ks, 1):
        c += 3 ** (mp - j) * 2 ** part; part += k
    J = Fr(2) ** (m - 2) * (2 ** K + c - 3 ** mp)
    return (m + mp, m + K, int(J))

def compositions(k, parts, lo=2):
    if parts == 1:
        if k >= lo:
            yield (k,)
        return
    for a in range(lo, k - lo * (parts - 1) + 1):
        for rest in compositions(k - a, parts - 1, lo):
            yield (a,) + rest

def Jset(Q, D):
    s = set()
    for m in range(1, Q):
        mp = Q - m; K = D - m
        if K < 2 * mp:
            continue
        for ks in compositions(K, mp):
            s.add(a11_block(m, ks)[2])
    return s

Mmax, Lmax, Kmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
letters = set()
for m in range(1, Mmax + 1):
    for l in range(1, Lmax + 1):
        for ks in itertools.product(range(2, Kmax + 1), repeat=l):
            letters.add(a11_block(m, ks))
letters = sorted(letters)
cache = {}
hits = []; npairs = 0
for t1 in letters:
    for t3 in letters:
        if t3 == t1: continue
        Q2, D2 = t1[0] + t3[0], t1[1] + t3[1]
        A2, b2 = 3 ** Q2, 2 ** D2
        J13 = t1[2] * 3 ** t3[0] + t3[2] * 2 ** t1[1]; J31 = t3[2] * 3 ** t1[0] + t1[2] * 2 ** t3[1]
        h2 = b2 - A2
        npairs += 1
        # X1(beta empty) = A2 (J13 - J2) + b2 (J2 - J31) = 0  <=>  J2 h2 = b2 J31 - A2 J13
        # X2(gamma empty) = b2 (J13 - J2) + A2 (J2 - J31) = 0 <=> J2 (b2 - A2) = b2 J13 - A2 J31
        for name, num in (("X1(beta=0)", b2 * J31 - A2 * J13), ("X2(gamma=0)", b2 * J13 - A2 * J31)):
            if h2 != 0 and num % h2 == 0 and 0 < num // h2 < b2 // 2:
                if (Q2, D2) not in cache:
                    cache[(Q2, D2)] = Jset(Q2, D2)
                if (num // h2) in cache[(Q2, D2)]:
                    hits.append((name, t1, t3, num // h2))
                else:
                    hits.append((name + " [J2 in range but not an A11 J]", t1, t3, num // h2))
print("letters:", len(letters), "ordered pairs:", npairs, "vanishing hits:", len(hits))
for h in hits[:20]:
    print("  ", h)

