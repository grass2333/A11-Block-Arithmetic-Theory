"""vv11_lib.py -- V11 own helpers (no import of c6_* / c4_* / c5_*).
lambda values are represented as SCALED INTEGERS: lam_int(Q,D) = Q*LOGI - D*SC, LOGI = floor(log2(3)*SC), SC = 10^40.
Sums of < 10^5 terms have error < 10^-35 while distinct exact values (Q log2 3 - D, Q < 10^6) differ by >> 10^-30,
and equal (Q,D)-sums give identical integers, so all comparisons are exact for our sizes."""
from math import gcd, log2
from fractions import Fraction as Fr
import random

SC = 10 ** 40
def log2_3_digits(nd):
    """floor(log2(3) * 10^nd) via binary expansion: log2 3 = 1 + log2(1.5); repeated squaring on rationals truncated."""
    # compute bits of log2(3/2) using x in [1,2): square, if >=2 bit=1 and halve. Keep x as integer scaled by 2^P.
    P = 4 * nd + 64
    x = 3 << (P - 1)  # 1.5 * 2^P
    one = 1 << P; two = 2 << P
    bits = []
    for _ in range(int(nd * 3.33) + 20):
        x = (x * x) >> P
        if x >= two:
            bits.append(1); x >>= 1
        else:
            bits.append(0)
    # value = 1 + sum bits[i] 2^{-(i+1)}
    num = 0
    for b in bits:
        num = 2 * num + b
    den = 1 << len(bits)
    return (10 ** nd) + (num * 10 ** nd) // den

LOGI = log2_3_digits(40)          # floor(log2 3 * 10^40) (up to 1 ulp)
THI = LOGI - SC                   # theta scaled
THETA = LOGI / SC - 1.0

def lam_i(b):
    return b[0] * LOGI - b[1] * SC

def tof(x):
    return x / SC

def block(l, ks):
    """A11 block (Q, D, J) from ascent l >= 1 and bridge ks (k >= 2); 2^D y' = 3^Q y + J (paper H recursion)."""
    H = 0; s = 0
    for k in ks:
        H = 3 * H + (2 ** (k - 1) - 1) * 2 ** s; s += k
    r = len(ks)
    J = 2 ** (l - 1) * H
    return (l + r, l + s, J)

def compose(word):
    Q = D = J = 0
    for (q, d, j) in word:
        J = 3 ** q * J + (j << D); Q += q; D += d
    return Q, D, J

def integral(word):
    Q, D, J = compose(word)
    Dl = (1 << D) - 3 ** Q
    return Dl > 0 and J % Dl == 0

def delta(word):
    Q = sum(b[0] for b in word); D = sum(b[1] for b in word)
    return (1 << D) - 3 ** Q, Q, D

def L0_of(word):
    Dl, Q, D = delta(word)
    p = len(word)
    return log2(p / 2) + (D - log2(Dl))

def primitive(ids):
    p = len(ids)
    for d in range(1, p):
        if p % d == 0 and all(ids[i] == ids[(i + d) % p] for i in range(p)):
            return False
    return True

def heights_brute(li):
    """h_k = max over 0 <= m < p of sum li[k-m .. k-1] (cyclic), brute force O(p^2)."""
    p = len(li); h = []
    for k in range(p):
        best = 0; s = 0
        for m in range(1, p):
            s += li[(k - m) % p]
            if s > best: best = s
        h.append(best)
    return h

def heights_fast(li):
    """same definition via sliding-window minimum on the doubled prefix sums (cross-checked against brute)."""
    from collections import deque
    p = len(li)
    P = [0]
    for x in li + li: P.append(P[-1] + x)
    h = []
    dq = deque()
    # window for k: indices k+1 .. k+p of P ; value h_k = P[k+p] - min(window)
    for idx in range(1, p + 1):
        while dq and P[dq[-1]] >= P[idx]: dq.pop()
        dq.append(idx)
    for k in range(p):
        h.append(P[k + p] - P[dq[0]])
        # slide: remove k+1, add k+p+1
        if dq[0] == k + 1: dq.popleft()
        nid = k + p + 1
        if nid <= 2 * p:
            while dq and P[dq[-1]] >= P[nid]: dq.pop()
            dq.append(nid)
    return h

def heights(li):
    return heights_brute(li) if len(li) <= 150 else heights_fast(li)

def argmin_prefix(li):
    S = 0; best = 0; arg = 0
    for t in range(len(li)):
        if S < best:
            best = S; arg = t
        S += li[t]
    return arg

def c_r(r):
    return ((1 + THETA) ** (r + 1) - 1) / THETA

def rand_letter(rng):
    u = rng.random()
    if u < 0.25:
        return block(rng.randint(3, 30), (2,))               # strongly expanding (m;2)
    if u < 0.5:
        return block(1, (rng.randint(3, 12),))               # contracting (1;K)
    l = rng.randint(1, 6)
    return block(l, tuple(rng.randint(2, 5) for _ in range(rng.randint(1, 3))))

def rand_letter_mild(rng):
    """small-weight letters (to make D/(L0+Var+dmax) large)."""
    u = rng.random()
    if u < 0.5:
        return block(1, (rng.randint(2, 4),))
    return block(rng.randint(1, 3), tuple(rng.randint(2, 3) for _ in range(rng.randint(1, 2))))

if __name__ == '__main__':
    # self tests
    print('LOGI/SC =', LOGI / SC, ' theta =', THETA)
    import math
    assert abs(LOGI / SC - math.log2(3)) < 1e-15
    # second independent check of LOGI: 2^(LOGI) vs 3^(SC) impossible; check with 60-digit run consistency
    L60 = log2_3_digits(60)
    assert L60 // 10 ** 20 in (LOGI, LOGI + 1), (L60, LOGI)
    # block sanity: Q < D, g < 1/2; compare with C4-style closed formula J = 2^{m-2}(2^K + c - 3^{m'})
    rng = random.Random(1)
    for _ in range(2000):
        l = rng.randint(1, 9); ks = tuple(rng.randint(2, 7) for _ in range(rng.randint(1, 4)))
        Q, D, J = block(l, ks)
        assert Q < D and 2 * J < 2 ** D
        mp = len(ks); K = sum(ks); c = 0; Kp = 0
        for j, k in enumerate(ks, 1):
            c += 3 ** (mp - j) * 2 ** Kp; Kp += k
        J2 = Fr(2 ** K + c - 3 ** mp) * Fr(2) ** (l - 2)
        assert J2 == J, (l, ks, J, J2)
    print('block self-test ok; c_r:', [round(c_r(r), 3) for r in range(0, 9)])
