"""Pure row 2, 0/1 increments: which words near a mechanical word lie in the band class Dsc <= W* ?
(A) exhaustive swap-distance neighbourhoods (p = 41, 57); (B) explicit 3-swap words with Dsc ~ 2 at
p = 100003 and 1000003 (so "<= 19 swaps" is NOT contained); (C) exhaustive check of the bound
Dsc < 3 - 2 alpha for every word within two adjacent transpositions of a mechanical word;
(D) the "10 -> 01" family (any set of 10-factors swapped) has Dsc < 2 - alpha; (E) small p with
Tmax/p < (3 - W*)/2.   (notes/R2_band_row2.md, section 7)
usage: python3 -B vb1_swap.py          stdlib only
"""
import math
import random
from fractions import Fraction as Fr
ETA = (13 * math.log(2) - 8 * math.log(3)) / math.log(1.5)
WSTAR = 1 + Fr(1433, 1514)

def mech(p, T):
    return [((j + 1) * T) // p - (j * T) // p for j in range(p)]

def dsc_int(ts, T, p):
    # Dsc * p as integer: d_j p = jT - p T_j
    S = 0; mn = mx = 0
    for j in range(p):
        v = j * T - p * S
        mn = min(mn, v); mx = max(mx, v)
        S += ts[j]
    return mx - mn  # divide by p

def primitive(ts):
    p = len(ts)
    for d in range(1, p):
        if p % d == 0 and all(ts[i] == ts[(i + d) % p] for i in range(p)):
            return False
    return True

# (A) exhaustive BFS, small p
def bfs_max(p, T, depth):
    w0 = tuple(mech(p, T))
    seen = {w0}; frontier = [w0]; out = []
    for k in range(1, depth + 1):
        nf = []
        for w in frontier:
            for i in range(p - 1):
                if w[i] != w[i + 1]:
                    w2 = list(w); w2[i], w2[i + 1] = w2[i + 1], w2[i]; w2 = tuple(w2)
                    if w2 not in seen:
                        seen.add(w2); nf.append(w2)
        frontier = nf
        best = max(frontier, key=lambda w: dsc_int(w, T, p))
        out.append((k, dsc_int(best, T, p) / p, best))
    return out

for p in (41, 57):
    T = math.floor(ETA * p)
    while math.gcd(p, T) != 1: T -= 1
    res = bfs_max(p, T, 4)
    print("p=%d T=%d (alpha=%.4f) mechanical Dsc=%.4f" % (p, T, T / p, dsc_int(mech(p, T), T, p) / p))
    for (k, D, w) in res:
        print("   swap distance %d: max Dsc = %.4f  %s  primitive=%s" % (k, D, "> 1.945 !" if D > 1.945 else "", primitive(list(w))))

# (B) large p: explicit construction. Move ones locally around the extreme points of d.
def local_best(ts, T, p, centers, depth, sign):
    """for each center, BFS swaps inside window [c-8,c+8]; return best (value, word) for d max (sign=+1)
    or d min (sign=-1) at depth exactly <= depth, values in units 1/p."""
    best = {}
    for c in centers:
        a, b = c - 8, c + 8
        if a < 1 or b > p - 2: continue
        Sa = sum(ts[:a])
        base = tuple(ts[a:b])
        seen = {base}; frontier = [base]
        for k in range(1, depth + 1):
            nf = []
            for w in frontier:
                for i in range(len(w) - 1):
                    if w[i] != w[i + 1]:
                        w2 = list(w); w2[i], w2[i + 1] = w2[i + 1], w2[i]; w2 = tuple(w2)
                        if w2 not in seen: seen.add(w2); nf.append(w2)
            frontier = nf
            for w in frontier:
                S = Sa; ext = None
                for i in range(len(w)):
                    j = a + i
                    v = j * T - p * S
                    if ext is None or sign * v > sign * ext: ext = v
                    S += w[i]
                if k not in best or sign * ext > sign * best[k][0]:
                    best[k] = (ext, c, w)
    return best

for p in (100003, 1000003):
    T = math.floor(ETA * p)
    ts = mech(p, T)
    dv = []; S = 0
    for j in range(p):
        dv.append(j * T - p * S); S += ts[j]
    order = sorted(range(p), key=lambda j: dv[j])
    lowc, highc = order[:60], order[-60:]
    up = local_best(ts, T, p, highc, 5, +1)
    dn = local_best(ts, T, p, lowc, 5, -1)
    base_mx, base_mn = max(dv), min(dv)
    print("p=%d T=%d mechanical Dsc=%.6f" % (p, T, (base_mx - base_mn) / p))
    for k in range(1, 6):
        print("   %d swaps near the max: new max d = %.6f ; %d swaps near the min: new min d = %.6f" %
              (k, up[k][0] / p, k, dn[k][0] / p))
    # combos
    found = None
    for k in range(1, 8):
        for k1 in range(0, k + 1):
            k2 = k - k1
            mx = up[k1][0] if k1 > 0 else base_mx
            mn = dn[k2][0] if k2 > 0 else base_mn
            if (mx - mn) / p > 1.945:
                found = (k, k1, k2); break
        if found: break
    print("   minimal combined swap count giving Dsc > 1.945 (disjoint windows):", found)
    if found:
        k, k1, k2 = found
        w = list(ts)
        if k1:
            _, c, ww = up[k1]; w[c - 8:c + 8] = list(ww)
        if k2:
            _, c, ww = dn[k2]; w[c - 8:c + 8] = list(ww)
        D = Fr(dsc_int(w, T, p), p)
        # adjacent-transposition distance between two 0/1 words with equal weight = sum_b |T_b - T'_b|
        S1 = S2 = 0; dist = 0
        for j in range(p):
            S1 += ts[j]; S2 += w[j]; dist += abs(S1 - S2)
        print("   explicit word: p=%d, T=%d, swaps=%d (transposition distance %d), Dsc=%s=%.6f > W*: %s, primitive=%s, sum t=%d" %
              (p, T, k, dist, "%d/%d" % (D.numerator, D.denominator), float(D), D > WSTAR,
               primitive(w) if p < 200000 else "p prime", sum(w)))


# (C) exhaustive: every word within two adjacent transpositions of a mechanical 0/1 word with
#     1/2 < alpha = T/p < 2/3 has Dsc < 3 - 2 alpha (proof in the note; here all rotations, all pairs).
def dsc_lin(w, T, p):
    return Fr(dsc_int(w, T, p), p)


viol = 0; ncheck = 0; worst = Fr(-10)
for p in range(5, 41):
    for T in range(p // 2 + 1, p):
        if not (Fr(1, 2) < Fr(T, p) < Fr(2, 3)) or math.gcd(p, T) != 1:
            continue
        alpha = Fr(T, p)
        base = mech(p, T)
        bound = 3 - 2 * alpha
        for r in range(p):                       # all rotations = all mechanical words of slope T/p
            w0 = base[r:] + base[:r]
            nb = {tuple(w0)}
            for i in range(p - 1):
                if w0[i] != w0[i + 1]:
                    w1 = list(w0); w1[i], w1[i + 1] = w1[i + 1], w1[i]; nb.add(tuple(w1))
                    for j in range(p - 1):
                        if w1[j] != w1[j + 1]:
                            w2 = list(w1); w2[j], w2[j + 1] = w2[j + 1], w2[j]; nb.add(tuple(w2))
            for w in nb:
                D = dsc_lin(list(w), T, p); ncheck += 1
                worst = max(worst, D - bound)
                if D >= bound:
                    viol += 1
print("(C) <= 2 transpositions from mechanical words, 5 <= p <= 40, 1/2 < T/p < 2/3: %d words, "
      "violations of Dsc < 3 - 2 alpha: %d (max of Dsc - (3 - 2 alpha) = %.4f)" % (ncheck, viol, float(worst)))

# (D) any set of '10' factors swapped to '01' (they are pairwise disjoint when alpha > 1/2): Dsc < 2 - alpha
random.seed(5)
viol = 0; nt = 0
for p in (41, 57, 1514, 3001):
    T = math.floor(ETA * p)
    base = mech(p, T)
    sites = [i for i in range(p - 1) if base[i] == 1 and base[i + 1] == 0]
    for rep in range(40):
        w = list(base)
        for i in sites:
            if random.random() < 0.5:
                w[i], w[i + 1] = 0, 1
        nt += 1
        if dsc_lin(w, T, p) >= 2 - Fr(T, p):
            viol += 1
print("(D) random subsets of swapped 10-factors (p = 41, 57, 1514, 3001; up to %d swaps): %d words, "
      "violations of Dsc < 2 - alpha: %d" % (max(len(sites), 0), nt, viol))

# (E) T = Tmax words with alpha = Tmax/p below (3 - W*)/2, where (C) does not give Dsc < W*
thr = (3 - WSTAR) / 2
small = [p for p in range(2, 200) if Fr(math.floor(ETA * p), p) < thr]
print("(E) (3 - W*)/2 = %.6f ; p < 200 with Tmax/p below it: %s" % (float(thr), small))
