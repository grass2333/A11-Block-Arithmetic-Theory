# vv6_boot.py -- V6 independent bootstrap G* for mixed rows {0,1,2}, arbitrary defects (B4 MIX-TOP).
# Setting (B4 1.1-1.5, re-derived by V6):
#   y_c in (K G e^{H_c}, K G e^{H_c} e^delta], K = 1/(e^delta - 1), G = sum_x omega_x e^{-H_x}, omega <= 2016/8192.
#   P_h = {c : H_c <= h}: distinct integers in a half-open interval of length V(h) = K G (e^{delta+h} - 1).
#   Classes: right factor u (y == mod 2^{D_u}) or left factor w (y == mod 3^{Q_w}); node holds <= floor(V/X)+1.
#   Admissibility: letter (a,t) read at a position of depth <= Hn: t + v2(J_a) <= lK + Hn/ln2, lK = log2(K G e^delta);
#   ballot: depth upper bound Hn >= 0.  R: Hn = h - sum g + i eps (eps <= eps_max);  L: Hn = h + sum g.
#   Worst case over delta >= dlo: V, lK at dlo (both decreasing in delta); eps_max = min(dhi, ln(8192/6561)).
# Bootstrap: G <= Gamma(G) = omega_max sum_n e^{-psi(n)};  grid h_i = i*st: n in (C_i, C_{i+1}] has weight <= e^{-h_i}.
# Tail (h >= H0): N(h) <= f(h) = 6 (tau1+1)(k1/5+1) 2^{alpha k1},  k1 = 1 + lK + h/ln2,
#   tau1 = lK + (h + k1 ln(3/2) + k1 eps/5)/ln2  (prefix code at M = 2^ceil(log2 V), <= 2 per leaf, <= 2^{alpha k} nodes per
#   level, <= k/5+1 levels, <= 3(tau+1) children; alpha >= root of (2*2^{-5a}+2^{-13a})/(1-2^{-a}) = 1).
#   sum_{i>=I}(C'_{i+1}-C'_i)e^{-h_i} <= (e^{st}-1) sum_{i>I} max(C_I, f(h_i)) e^{-h_i}; f(h)e^{-h} has a decreasing
#   ratio (product of affine factors with positive slope times e^{-(1-alpha)h}), so the remainder is geometric.
import math, sys
from math import log, exp, floor, ceil
LN2, LN3 = log(2.0), log(3.0); LMU = LN3 - LN2
LL01 = log(32 / 27); LL2 = log(8192 / 6561)
OMAX = 2016 / 8192
TOL = 1e-9

def root_alpha():
    S = lambda a: (2 * 2 ** (-5 * a) + 2 ** (-13 * a)) / (1 - 2 ** (-a))
    lo, hi = 0.3, 0.9
    for _ in range(100):
        m = (lo + hi) / 2
        if S(m) > 1: lo = m
        else: hi = m
    a = hi + 1e-7
    assert S(a) <= 1
    return a
ALPHA = root_alpha()
# letters by class: (di01, di2, LL, v2)
KIDS = [(1, 0, LL01, 0), (1, 0, LL01, 1), (0, 1, LL2, 5)]

def cap(V, lK, h, eps, mode):
    V = V * (1 + 1e-12)
    if V < 1: return 1
    if mode == 'R': w01, w2, lb = 5, 13, LN2
    else: w01, w2, lb = 3, 8, LN3
    FL = int(floor(log(V) / lb + 1e-12))
    while lb and exp(FL * lb) > V * (1 + 1e-13) and FL > 0: FL -= 1   # make sure X <= V for D <= FL (else harmless)
    cost = {}
    for i01 in range(FL // w01, -1, -1):
        for i2 in range((FL - w01 * i01) // w2, -1, -1):
            smax = FL - w01 * i01 - w2 * i2
            arr = [0] * (smax + 1)
            for s in range(smax + 1):
                Sg = i01 * LL01 + i2 * LL2 - s * LMU
                if mode == 'R': Hn = h - Sg + (i01 + i2) * eps
                else: Hn = h + Sg
                tot = 0
                for (d1, d2, LLa, v2) in KIDS:
                    if mode == 'R':
                        tmin = max(0, ceil((LLa - eps - Hn) / LMU - TOL))
                        tau = floor(lK - v2 + Hn / LN2 + TOL)
                    else:
                        tmin = 0
                        t1 = floor((Hn + LLa) / LMU + TOL)
                        t2 = floor((lK - v2 + (Hn + LLa) / LN2) / (1 + LMU / LN2) + TOL)
                        tau = min(t1, t2)
                    if tau < tmin: continue
                    key = (i01 + d1, i2 + d2)
                    child = cost.get(key)
                    lo, hi = s + tmin, s + tau
                    if child is None:
                        tot += hi - lo + 1
                    else:
                        cs, cpre = child
                        m = len(cs) - 1
                        if lo <= m:
                            tot += cpre[min(hi, m) + 1] - cpre[lo]
                        if hi > m:
                            tot += hi - max(lo, m + 1) + 1
                own = int(V / exp((w01 * i01 + w2 * i2 + s) * lb)) + 1
                arr[s] = min(own, tot)
            pre = [0]
            for c in arr: pre.append(pre[-1] + c)
            cost[(i01, i2)] = (arr, pre)
    return cost[(0, 0)][0][0]

def f_tail(lK, h, eps):
    k1 = 1 + lK + h / LN2
    tau1 = lK + (h + k1 * LMU + k1 * eps / 5) / LN2
    return 6 * (tau1 + 1) * (k1 / 5 + 1) * 2 ** (ALPHA * k1)

def gamma_up(G, dlo, eps, modes, st=0.02, H0=25.0):
    em = math.expm1(dlo)
    lK = log(G * exp(dlo) / em) / LN2 + 1e-12
    V = lambda h: G * math.expm1(dlo + h) / em * (1 + 1e-12)
    I = int(round(H0 / st))
    C = []
    prev = 0
    for i in range(I + 1):
        h = i * st
        c = min(cap(V(h), lK, h, eps, m) for m in modes)
        c = max(c, prev); C.append(c); prev = c
    tot = C[0] + sum((C[i + 1] - C[i]) * exp(-i * st) for i in range(I))
    # tail
    CI = C[-1]
    assert lK + H0 / LN2 > 0
    tail = 0.0; i = I + 1; last = None
    while True:
        h = i * st
        term = max(CI, f_tail(lK, h, eps)) * exp(-h)
        tail += term
        if f_tail(lK, h, eps) >= CI and last is not None:
            r = (f_tail(lK, h + st, eps) * exp(-h - st)) / (f_tail(lK, h, eps) * exp(-h))
            if r < 0.999 and term < 1e-12 * (tot + tail):
                tail += term * r / (1 - r)
                break
        last = term; i += 1
        if i > 10**7: raise RuntimeError('tail')
    tail *= math.expm1(st)
    return OMAX * (tot + tail) * (1 + 1e-9), C

def gstar(dlo, eps, modes, G0=None, **kw):
    if G0 is None:
        G0 = 10.0
        while gamma_up(G0, dlo, eps, modes, **kw)[0] >= G0: G0 *= 3
    hist = [G0]
    G = G0
    for _ in range(100):
        g, C = gamma_up(G, dlo, eps, modes, **kw)
        g = min(g, G); hist.append(g)
        if G - g < 1e-5 * G: G = g; break
        G = g
    return G, hist

if __name__ == '__main__':
    modes = tuple(sys.argv[1])
    print('alpha (right, rows 0,1,2 any t) =', ALPHA, flush=True)
    for arg in sys.argv[2:]:
        dlo_s, dhi_s = arg.split(',')
        dlo = LMU if dlo_s == 'lnmu' else float(dlo_s)
        dhi = math.inf if dhi_s == 'inf' else (LMU if dhi_s == 'lnmu' else float(dhi_s))
        eps = min(dhi, LL2)
        G, hist = gstar(dlo, eps, modes)
        Y1 = G * exp(dlo) / math.expm1(dlo) * (1 + 1e-9)
        print('modes %s delta in [%.6g, %s]: eps<=%.4g  G* <= %.5f  Y1 = K e^delta G* <= %.5f  iterates %s'
              % (''.join(modes), dlo, dhi_s, eps, G, Y1, ['%.4f' % x for x in hist]), flush=True)
