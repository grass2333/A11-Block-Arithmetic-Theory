"""Pure row 2: tests of the lift lemma (band-window counting), the grid lemma with the refined remainder
count, window counts of genuine cyclic band words, and the band entropy h(W) (numerical, not a proof).
(notes/R2_band_row2.md, sections 5 and 7)
usage: python3 -B vb1_lift.py          stdlib only
"""
import math, random, sys
from fractions import Fraction as Fr

random.seed(12345)
ETA = (13 * math.log(2) - 8 * math.log(3)) / math.log(1.5)

def frac(x):
    return x - math.floor(x)

# ---------- Test 1: exact enumeration of all words of length l with local oscillation <= W ----------
def count_band_words(alpha, W, l):
    """count words (t_0..t_{l-1}), t>=0, whose walk e_k = k alpha - S_k has max-min <= W (exact)."""
    cnt = 0
    tmax = int(math.floor(float(alpha + W))) + 1
    stack = [(0, Fr(0), Fr(0), Fr(0))]  # (k, e_k, min, max)
    while stack:
        k, e, mn, mx = stack.pop()
        if k == l:
            cnt += 1; continue
        for t in range(0, tmax + 1):
            e2 = e + alpha - t
            mn2, mx2 = min(mn, e2), max(mx, e2)
            if mx2 - mn2 <= W:
                stack.append((k + 1, e2, mn2, mx2))
    return cnt

def lift_bound(alpha, W, l):
    """sum over canonical starts u0 (lifts in [0,W] of -k alpha mod 1, k=0..l) of 2^{N(u0)},
    N = #{j=1..l : (u0 + j alpha) mod 1 <= beta}; also 2(l+1) 2^{max N}."""
    beta = W - 1
    starts = set()
    for k in range(l + 1):
        r = (-k * alpha) % 1
        for m in range(3):
            if r + m <= W: starts.add(r + m)
    tot, mxN = 0, 0
    for u0 in starts:
        N = sum(1 for j in range(1, l + 1) if ((u0 + j * alpha) % 1) <= beta)
        tot += 2 ** N; mxN = max(mxN, N)
    return tot, 2 * (l + 1) * 2 ** mxN, mxN

print("Test 1: exact band-word counts vs lift-lemma bounds")
for (T, p) in [(829, 1514), (5475, 9999), (547, 999), (11, 20)]:
    alpha = Fr(T, p)
    for W in [Fr(3, 2), Fr(19, 10), Fr(1945, 1000)]:
        for l in [8, 12, 16]:
            c = count_band_words(alpha, W, l)
            b1, b2, mxN = lift_bound(alpha, W, l)
            flag = "OK" if c <= b1 <= b2 else "VIOLATION"
            print("  alpha=%d/%d W=%s l=%2d: #words=%7d  sum-bound=%8d  2(l+1)2^maxN=%9d  maxN=%d %s" %
                  (T, p, W, l, c, b1, b2, mxN, flag))
    sys.stdout.flush()

# ---------- Test 2: grid lemma: N <= floor(l/q)K + min(l mod q, K) for q a convergent of alpha's neighbourhood
print("Test 2: grid lemma (random starts, alpha = T/p near eta, q in {347,1514})")
viol = 0; worst = -10**9
for trial in range(300):
    p = random.randint(10**6, 10**7); T = math.floor(ETA * p)
    alpha = Fr(T, p)
    for (a, q) in [(190, 347), (829, 1514)]:
        if q * q * abs(alpha - Fr(a, q)) > 1:  # hypothesis q^2|alpha-a/q| <= 1
            continue
        W = Fr(random.randint(1000, 1999), 1000); beta = W - 1
        K = math.floor(beta * q) + 2
        l = random.randint(1, 4 * q)
        c = Fr(random.random())
        N = sum(1 for j in range(1, l + 1) if ((c + j * alpha) % 1) <= beta)
        bound = (l // q) * K + min(l % q, K)
        worst = max(worst, N - bound)
        if N > bound: viol += 1
print("  violations:", viol, " max(N - bound) =", worst)

# ---------- Test 3: genuine cyclic band words: distinct windows vs bound -------------------------
print("Test 3: cyclic words with Dsc <= W: distinct length-l windows <= 2(l+1) 2^maxN")
def random_band_cycle(p, T, W):
    alpha = Fr(T, p)
    for _ in range(2000):
        u0 = (Fr(random.randint(0, p - 1), p)) % 1
        u = u0 + (1 if (u0 + 1 <= W and random.random() < 0.5) else 0)
        us = [u]; ok = True
        for j in range(1, p):
            r = (us[-1] + alpha) % 1
            cands = [r + m for m in range(3) if r + m <= W and r + m <= us[-1] + alpha]
            if not cands: ok = False; break
            us.append(random.choice(cands))
        if not ok: continue
        # close: need u_p = u_0 with t_{p-1} = u_{p-1}+alpha-u_0 >= 0 integer
        tl = us[-1] + alpha - us[0]
        if tl >= 0 and tl.denominator == 1:
            ts = [us[j] + alpha - us[j + 1] for j in range(p - 1)] + [tl]
            ts = [int(x) for x in ts]
            if sum(ts) == T: return ts
    return None

def dsc(ts):
    p = len(ts); T = sum(ts); d = []; S = 0
    for j in range(p):
        d.append(Fr(j * T, p) - S); S += ts[j]
    return max(d) - min(d)

nt = 0
for (p, W) in [(1514, Fr(3, 2)), (1903, Fr(19, 10)), (999, Fr(1945, 1000)), (3001, Fr(1945, 1000))]:
    T = math.floor(ETA * p)
    for rep in range(3):
        ts = random_band_cycle(p, T, W)
        if ts is None: print("  could not build cycle", p, W); continue
        D = dsc(ts)
        for l in [10, 20, 30]:
            wins = set(tuple(ts[(x + i) % p] for i in range(l)) for x in range(p))
            b1, b2, mxN = lift_bound(Fr(T, p), W, l)
            nt += 1
            print("  p=%d T=%d W=%s Dsc=%.4f l=%d: distinct windows=%d  bound2=%d %s" %
                  (p, T, W, float(D), l, len(wins), b2, "OK" if len(wins) <= b2 else "VIOLATION"))
    sys.stdout.flush()

# ---------- Test 4: band entropy h(W) (numerical Lyapunov exponent of the lift cocycle) ----------
print("Test 4: band entropy h(W) bits/letter, alpha = eta (numerical, not a proof)")
def band_entropy(W, alpha=ETA, steps=400000, r0=0.123456):
    # state: counts on lifts r+m (m=0,1,2) of current residue r
    r = r0
    v = [1.0 if r + m <= W else 0.0 for m in range(3)]
    logs = 0.0
    for _ in range(steps):
        r2 = frac(r + alpha)
        w = [0.0, 0.0, 0.0]
        for m in range(3):
            if v[m] == 0: continue
            u = r + m
            for m2 in range(3):
                u2 = r2 + m2
                if u2 <= W and u2 <= u + alpha + 1e-15:
                    w[m2] += v[m]
        s = w[0] + w[1] + w[2]; logs += math.log2(s); v = [x / s for x in w]; r = r2
    return logs / steps
for W in [1.0001, 1.2, 1.5, 1.8, 1.945, 2.0, 2.2]:
    hs = [band_entropy(W, steps=150000, r0=x) for x in (0.1, 0.5)]
    print("  W=%.4f  h ~ %.4f / %.4f   (lift-lemma rate bound beta = %.4f)" % (W, hs[0], hs[1], W - 1))
    sys.stdout.flush()
