"""V10 task 6 (+ sec. 5 spot checks): reversal identity, sigma(y)=xyy example, single-row sandwich, det=0 pairs."""
import sys, random, math
from fractions import Fraction as Fr
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vv10_lib import *
rng = random.Random(60606)

# 5.2 reversal: J_{w^R} = sum_l J_l 3^{Q(before l)} 2^{D(after l)};  -F*(-z) = F^{-1}
bad = 0
for _ in range(2000):
    w = [rand_blk(rng) if rng.random() < .5 else rand_aff(rng) for _ in range(rng.randint(1, 8))]
    tot = 0
    for i, (q, d, j) in enumerate(w):
        Qb = sum(l[0] for l in w[:i]); Da = sum(l[1] for l in w[i + 1:])
        tot += j * 3 ** Qb * 2 ** Da
    if Jw(w[::-1]) != tot: bad += 1
    q, d, j = w[0]; z = Fr(rng.randint(-99, 99), rng.randint(1, 50))
    Fz = Fr(3 ** q * z + j, 2 ** d); Fstar = lambda u: Fr(2 ** d * u + j, 3 ** q)
    if -Fstar(-Fz) != z: bad += 1
print("5.2 reversal + dual-inverse: failures", bad)

# 5.3 P_{x,xyy} = 2^{D_x}(3^{Q_y} + 2^{D_y}):  X_{x,xyy} = X_xy * that
bad = 0
for _ in range(2000):
    x = rand_aff(rng); y = rand_aff(rng)
    lhs = Jw([x] + [x, y, y]) - Jw([x, y, y] + [x])
    Xxy = Jw([x, y]) - Jw([y, x])
    if lhs != Xxy * 2 ** x[1] * (3 ** y[0] + 2 ** y[1]): bad += 1
print("5.3 sigma example: failures", bad)

# 6.1 sandwich on row-0 words: integral => (Delta/gcd(Delta,7)) | P_{0k} => (Delta/g_0k) | W ; and non-integrality
x, y = rowl(0, 0), rowl(0, 1)
st = dict(words=0, det0_pairs=0, frac_D7g=0, chain_bad=0)
for _ in range(3000):
    p = rng.randint(3, 30); n1 = rng.randint(1, p - 1); n0 = p - n1
    w = [0] * n0 + [1] * n1; rng.shuffle(w)
    R = [tuple(w[i:] + w[:i]) for i in range(p)]
    if len(set(R)) < p: continue
    L = [x if c == 0 else y for c in w]
    Q, D, W = comp(L); Dl = 2 ** D - 3 ** Q
    if Dl <= 0: continue
    st['words'] += 1
    for k in range(1, p):
        wk = w[k:] + w[:k]
        Wk = Jw([x if c == 0 else y for c in wk])
        X0k = W - Wk
        P = X0k // 189
        assert P * 189 == X0k
        k1 = sum(w[:k]); k0 = k - k1
        F, E, _ = comp(L[:k]); g = gcd(Dl, abs(2 ** E - 3 ** F))
        if n0 * k1 == n1 * k0: st['det0_pairs'] += 1
        if Dl % (7 * g) != 0: st['frac_D7g'] += 1
        a1 = (W % Dl == 0); a2 = (P % (Dl // gcd(Dl, 7)) == 0); a3 = (W % (Dl // g) == 0)
        if (a1 and not a2) or (a2 and not a3): st['chain_bad'] += 1
print("6.1 row 0:", st, "(frac_D7g = pairs where Delta/(7 g) is not an integer)")
