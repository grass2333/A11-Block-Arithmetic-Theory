"""Segments: rigorous (mpmath.iv) evaluation of the Theorem SEG bound (module; notes/SEG_segments.md).

Bound (3.1):  p <= R/g01 + min(R/|g21|, n- (log2 3 + (C+R)/ln 64)),
   R = Cs (e^W - 1),  Cs = max(C + ln5, 5.85),  W = n01 w01 + n2 w2(Cs).
All returned numbers are rigorous UPPER bounds (interval upper ends).
"""
from mpmath import iv, mpf
iv.dps = 60

L2, L3 = iv.log(iv.mpf(2)), iv.log(iv.mpf(3))
g01 = 5 * L2 - 3 * L3
g2 = 13 * L2 - 8 * L3
g21 = 9 * L3 - 14 * L2                 # |gain| of (2,1)
g01_1 = 6 * L2 - 4 * L3                # gain of (0,1),(1,1) (negative)
th01 = g01 / (5 * L2)
th2 = g2 / (13 * L2)
w01 = -iv.log(1 - th01)
LOG23 = L3 / L2
L5 = iv.log(iv.mpf(5))
L64 = 6 * L2
LN326 = iv.log(iv.mpf(1631) / 5)
DMAX = iv.mpf(43253) / 16495
ETA2 = g2 / (L3 - L2)


def Cstar(C):
    x = C + L5
    lo = max(x.a, mpf('5.85'))
    hi = max(x.b, mpf('5.85'))
    return iv.mpf([lo, hi])


def w2(Cs):
    return -iv.log(1 - th2 * (1 + LN326 / Cs))


def Fsplit(C, n01, n2, nm):
    """upper bound of (3.1) for a given split; C an iv (upper bound for ln S + Lambda)."""
    Cs = Cstar(C)
    W = n01 * w01 + (n2 * w2(Cs) if n2 else 0)
    R = Cs * (iv.exp(W) - 1)
    a = R / g01
    if nm == 0:
        return mpf(a.b)
    b1 = R / g21
    b2 = nm * (LOG23 + (C + R) / L64)
    return mpf(a.b) + min(mpf(b1.b), mpf(b2.b))


def Fm(m, C, K=80, include_zero=False):
    """max over n- in [1, m-1] (n2 = 0 worst) ; tail n- > K bounded by R_{K+1}(1/g01+1/g21)."""
    best = mpf(0)
    for nm in range(1, min(m - 1, K) + 1):
        v = Fsplit(C, m - nm, 0, nm)
        if v > best:
            best = v
    if m - 1 > K:
        Cs = Cstar(C)
        R = Cs * (iv.exp((m - K - 1) * w01) - 1)
        v = mpf((R / g01 + R / g21).b)
        if v > best:
            best = v
    if include_zero:
        v = Fsplit(C, m, 0, 0)
        if v > best:
            best = v
    return best


def slope(m, K=80, include_zero=False):
    """global upper bound for dF/dC (F is a max of mins of functions with these C-slopes;
    Cs has C-slope <= 1)."""
    s = mpf(0)
    for nm in range(1, min(m - 1, K) + 1):
        e = iv.exp((m - nm) * w01)
        v = mpf(((e - 1) / g01).b) + max(mpf(((e - 1) / g21).b), mpf((nm * e / L64).b))
        s = max(s, v)
    if m - 1 > K:
        e = iv.exp((m - K - 1) * w01)
        s = max(s, mpf(((e - 1) * (1 / g01 + 1 / g21)).b))
    if include_zero:
        s = max(s, mpf(((iv.exp(m * w01) - 1) / g01).b))
    return s


def Lam_CF(p):
    """Lambda <= ln Q + 13.824 + 1/4, Q <= 8.5476 p  (Theorem G(a), Q < 10^150510.9)."""
    return iv.log(iv.mpf('8.5476') * p) + iv.mpf('14.074')


def Lam_Laurent(p):
    Q = iv.mpf('8.5476') * p
    a = iv.log(4 * Q) + iv.mpf('0.38')
    if a.a < 10:
        a = iv.mpf(10)
    return 28 * a * a + iv.mpf('0.25')


def C_of(m, Lam):
    return iv.log(DMAX * m) + Lam


