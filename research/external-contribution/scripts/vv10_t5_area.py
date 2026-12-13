"""V10 task 5: two-letter factorisation J_S - J_S' = X_xy * P (area polynomial), distinct monomials,
#{t: w[t] != w[t+k]} <= 2 A_k, A_k = column area = sum_t |d(t)|, signed area, det = c |n0 k1 - n1 k0|."""
import sys, random, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vv10_lib import *

rng = random.Random(50505)

def area_poly(s, sp, x, y):
    n0 = s.count(0); n1 = len(s) - n0
    hs, hp = heights(s), heights(sp)
    P = 0; nsq = 0; mons = set(); signed = 0
    for a in range(n0):
        lo, hi = sorted((hs[a], hp[a]))
        sg = 1 if hs[a] < hp[a] else -1      # s passes below sp in this column  => +
        for b in range(lo, hi):
            m = 2 ** (x[1] * a + y[1] * b) * 3 ** (x[0] * (n0 - 1 - a) + y[0] * (n1 - 1 - b))
            P += sg * m; nsq += 1; mons.add(m); signed += sg
    return P, nsq, len(mons), signed

# (1) factorisation for arbitrary S, S' with equal counts; letters affine / A11 / super-letters
bad = 0; n = 0; distinct_bad = 0
for _ in range(3000):
    r = rng.random()
    if r < 0.33: x, y = rand_blk(rng), rand_blk(rng)
    elif r < 0.66: x, y = rand_aff(rng), rand_aff(rng)
    else: x = comp([rand_blk(rng) for _ in range(rng.randint(1, 3))]); y = comp([rand_aff(rng) for _ in range(rng.randint(1, 3))])
    n0, n1 = rng.randint(1, 8), rng.randint(1, 8)
    s = [0] * n0 + [1] * n1; rng.shuffle(s); sp = s[:]; rng.shuffle(sp)
    L = lambda w: [x if c == 0 else y for c in w]
    Xxy = Jw([x, y]) - Jw([y, x])
    P, nsq, nm, _ = area_poly(s, sp, x, y)
    n += 1
    if Jw(L(s)) - Jw(L(sp)) != Xxy * P: bad += 1
    c = x[1] * y[0] - x[0] * y[1]
    if c != 0 and nm != nsq: distinct_bad += 1
print("(1) factorisation: cases", n, "failures", bad, "| c!=0 but repeated monomial:", distinct_bad)

# (2) rotations of cyclic binary words: #diff <= 2A_k ; A_k = sum_t |d(t)| ; signed area ; det formula
st = dict(pairs=0, diff_bad=0, adiag_bad=0, signed_bad=0, det_bad=0, tight=0)
x, y = rowl(0, 0), rowl(0, 1); c = abs(x[1] * y[0] - x[0] * y[1])
for _ in range(4000):
    p = rng.randint(2, 40); n1 = rng.randint(1, p - 1); n0 = p - n1
    w = [0] * n0 + [1] * n1; rng.shuffle(w)
    k = rng.randint(1, p - 1)
    wk = w[k:] + w[:k]
    P, A, _, signed = area_poly(w, wk, x, y)
    nd = sum(1 for t in range(p) if w[t] != wk[t])
    st['pairs'] += 1
    if nd > 2 * A: st['diff_bad'] += 1
    if nd == 2 * A: st['tight'] += 1
    d = 0; S = 0
    for t in range(p):
        d += w[t] - wk[t]; S += abs(d)
    if S != A: st['adiag_bad'] += 1
    k1 = sum(w[:k]); k0 = k - k1
    if abs(signed) != abs(n0 * k1 - n1 * k0): st['signed_bad'] += 1
    Q, D, _ = comp([x if ch == 0 else y for ch in w]); F, E, _ = comp([x if ch == 0 else y for ch in w[:k]])
    if abs(D * F - E * Q) != c * abs(n0 * k1 - n1 * k0): st['det_bad'] += 1
print("(2) rotation pairs:", st)
