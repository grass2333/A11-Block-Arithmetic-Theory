"""vv8_hier.py -- V8 checks of C5 sec. 3: constants, c_d recursion, a_d, Cor 3.6 bound, and random tests of
Lemma 3.2 / Lemma 3.3 bound / Theorem 3.4 with an own implementation of G."""
import random
from math import gcd, log2
from mpmath import mp, mpf, log
mp.dps = 50
TH = log(3, 2) - 1
print("(1-th)/2 =", mp.nstr((1 - TH) / 2, 8), " (5-th)/2 =", mp.nstr((5 - TH) / 2, 8), " (1-th)/(4th) =",
      mp.nstr((1 - TH) / (4 * TH), 8))
A_, B_ = (1 - TH) / 2, (5 - TH) / 2
def step(c):
    mu = min(mpf(1) / 2, c / (2 * TH), (1 - TH) / (4 * TH))
    K = (B_ + c * mu) / A_
    c2 = c * mu / K
    assert abs((A_ - B_ / K) - c2) < mpf(10) ** -40
    return c2, K
c = mpf(1); cs = [c]
for d in range(1, 31):
    c, K = step(c); cs.append(c)
    a = TH / ((1 + TH / c) ** (2 * d) - 1)
    la = -log(a, 2)
    if d <= 6 or d % 5 == 0:
        print("d=%2d c_d=%s K=%s log10 a_d=%s log2(1/a_d)=%s  9.7 d 2^d=%s ok=%s" % (
            d, mp.nstr(c, 4), mp.nstr(K, 5), mp.nstr(log(a, 10), 5), mp.nstr(la, 6), 9.7 * d * 2 ** d, la <= 9.7 * d * 2 ** d))
    assert la <= 9.7 * d * 2 ** d

# ---------------- random tests -----------------
L3 = log2(3); th = L3 - 1
def block(l, ks):
    H = 0; s = 0
    for k in ks: H = 3 * H + (2 ** (k - 1) - 1) * 2 ** s; s += k
    return (l + len(ks), l + s)
def christ(a, b):
    n = a + b; return [((i + 1) * b) // n - (i * b) // n for i in range(n)]

def G(word):
    """word = list of (Q,D) ; G = max(0, max_{V at i<j} D_V - Psi(S[0,j)))"""
    n = len(word); lam = [q * L3 - d for (q, d) in word]
    PP = [0.0] * (n + 1); cur = best = 0.0
    for t in range(n):
        cur = max(0.0, cur + lam[t]); best = max(best, cur); PP[t + 1] = best
    SD = [0] * (n + 1)
    for t in range(n): SD[t + 1] = SD[t] + word[t][1]
    g = 0.0
    nxt = [0] * (n + 2)
    for s in range(1, n):  # j = i + s
        run = 0
        for i in range(n - s - 1, -1, -1):
            run = run + 1 if word[i] == word[i + s] else 0
            if run:
                l = min(run, n - (i + s))
                v = SD[i + l] - SD[i] - PP[i + s]
                if v > g: g = v
    return g

class Node:
    def __init__(s, word, depth, kids=None, c=None): s.word, s.depth, s.kids, s.c = word, depth, kids, c

def rand_leaf(rng):
    if rng.random() < 0.3: return Node([block(rng.randint(4, 14), (2,))], 0)
    if rng.random() < 0.3: return Node([block(1, (rng.randint(4, 9),))], 0)
    return Node([block(rng.randint(1, 6), tuple(rng.randint(2, 5) for _ in range(rng.randint(1, 3))))], 0)

def rand_node(rng, depth, maxlen):
    if depth == 0: return rand_leaf(rng)
    Y = rand_node(rng, rng.randint(0, depth - 1), maxlen // 3)
    Z = rand_node(rng, depth - 1, maxlen // 3)
    for _ in range(50):
        a = rng.randint(1, 7); b = rng.randint(1, 7)
        if rng.random() < 0.3: a = 1
        if gcd(a, b) == 1 and a * len(Y.word) + b * len(Z.word) <= maxlen: break
    else:
        a, b = 1, 1
    cw = christ(a, b); r = rng.randint(0, len(cw) - 1); cw = cw[r:] + cw[:r]
    w = []
    for x in cw: w += (Y.word if x == 0 else Z.word)
    return Node(w, max(Y.depth, Z.depth) + 1, (Y, Z), cw)

rng = random.Random(808)
nseg = bad32 = bad33 = 0; minmarg = 1e9
nroot = bad34 = 0
for trial in range(700):
    d = rng.randint(1, 4)
    X = rand_node(rng, d, 300)
    if X.depth == 0: continue
    Y, Z = X.kids; y = sum(t[1] for t in Y.word); z = sum(t[1] for t in Z.word); M = max(y, z)
    n = len(X.c); dmax = max(t[1] for t in X.word)
    cdX = float(cs[X.depth])
    for _ in range(6):  # random segments: cyclic factor of c_X with 1 <= r <= n letters
        r = rng.randint(1, n); st = rng.randint(0, n - 1)
        f = [X.c[(st + u) % n] for u in range(r)]
        S = []
        for x in f: S += (Y.word if x == 0 else Z.word)
        DS = sum(t[1] for t in S); g = G(S); nseg += 1
        if r >= 3:
            marg = g - ((1 - th) / 2 * DS - (5 - th) / 2 * M)
            minmarg = min(minmarg, marg)
            if marg < -1e-9: bad32 += 1
        if g < cdX * DS - dmax - 1e-9: bad33 += 1
    # Theorem 3.4 at the root (cyclic word), if primitive and Delta > 0
    w = X.word; p = len(w)
    Q = sum(t[0] for t in w); D = sum(t[1] for t in w)
    if 2 ** D <= 3 ** Q or any(w == w[s:] + w[:s] for s in range(1, p) if p % s == 0): continue
    lam = [q * L3 - dd for (q, dd) in w]
    pre = [0.0]
    for t in lam[:-1]: pre.append(pre[-1] + t)
    a = min(range(p), key=lambda t: pre[t])
    U = w[a:] + w[:a]
    dd = X.depth
    ad = float(TH / ((1 + TH / cs[dd]) ** (2 * dd) - 1))
    nroot += 1
    if G(U) < ad * D - dmax - 1e-9: bad34 += 1
print("segments", nseg, "Lemma3.2 violations", bad32, "min margin", round(minmarg, 3), "| Lemma3.3 (c_d) violations", bad33,
      "| roots", nroot, "Thm3.4 violations", bad34)
