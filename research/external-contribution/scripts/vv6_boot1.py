# vv6_boot1.py -- V6 bootstrap for ONE row (B4 STEP 5), letters (a,t), 0 <= t <= tcap (tcap = None: unbounded).
# Same scheme as vv6_boot.py (right 2-adic + left 3-adic optimal-cut classes, grid, rigorous analytic tail).
# Tail majorant: prefix code at 2^k >= V: <= (k/d+1) levels, <= 2^{alpha k} nodes per level (alpha: sum_t 2^{-alpha(d+t)} <= 1),
#   <= (min(tau1,tcap)+1) children each, <= 2 positions per leaf.
import math, sys
from math import log, exp, floor, ceil
LN2, LN3 = log(2.0), log(3.0); LMU = LN3 - LN2
TOL = 1e-9
ROWS = {0: (3, 5, 7, 0), 1: (3, 5, 6, 1), 2: (8, 13, 2016, 5)}

class Row:
    def __init__(self, a, tcap):
        self.q, self.d, self.J, self.v2 = ROWS[a]
        self.LL = self.d * LN2 - self.q * LN3
        self.tcap = tcap
        self.omax = self.J / 2 ** self.d
        S = lambda al: sum(2 ** (-al * (self.d + t)) for t in range(tcap + 1)) if tcap is not None \
            else 2 ** (-al * self.d) / (1 - 2 ** (-al))
        lo, hi = 0.01, 0.999
        for _ in range(100):
            m = (lo + hi) / 2
            if S(m) > 1: lo = m
            else: hi = m
        self.alpha = hi + 1e-7
        assert S(self.alpha) <= 1

def cap(R, V, lK, h, eps, mode):
    V = V * (1 + 1e-12)
    if V < 1: return 1
    w, lb = (R.d, LN2) if mode == 'R' else (R.q, LN3)
    FL = int(floor(log(V) / lb + 1e-12))
    while exp(FL * lb) > V * (1 + 1e-13) and FL > 0: FL -= 1
    cost = {}
    for i in range(FL // w, -1, -1):
        smax = FL - w * i
        arr = [0] * (smax + 1)
        child = cost.get(i + 1)
        for s in range(smax + 1):
            Sg = i * R.LL - s * LMU
            if mode == 'R':
                Hn = h - Sg + i * eps
                tmin = max(0, ceil((R.LL - eps - Hn) / LMU - TOL))
                tau = floor(lK - R.v2 + Hn / LN2 + TOL)
            else:
                Hn = h + Sg
                tmin = 0
                tau = min(floor((Hn + R.LL) / LMU + TOL),
                          floor((lK - R.v2 + (Hn + R.LL) / LN2) / (1 + LMU / LN2) + TOL))
            if R.tcap is not None: tau = min(tau, R.tcap)
            tot = 0
            if tau >= tmin:
                lo, hi = s + tmin, s + tau
                if child is None:
                    tot = hi - lo + 1
                else:
                    cs, cpre = child; m = len(cs) - 1
                    if lo <= m: tot += cpre[min(hi, m) + 1] - cpre[lo]
                    if hi > m: tot += hi - max(lo, m + 1) + 1
            own = int(V / exp((w * i + s) * lb)) + 1
            arr[s] = min(own, tot)
        pre = [0]
        for c in arr: pre.append(pre[-1] + c)
        cost[i] = (arr, pre)
    return cost[0][0][0]

def f_tail(R, lK, h, eps):
    k1 = 1 + lK + h / LN2
    tau1 = lK + (h + k1 * LMU + k1 * eps / R.d) / LN2
    nch = (tau1 + 1) if R.tcap is None else (R.tcap + 1)
    return 2 * nch * (k1 / R.d + 1) * 2 ** (R.alpha * k1)

def gamma_up(R, G, dlo, eps, modes=('R', 'L'), st=0.05, H0=55.0):
    em = math.expm1(dlo)
    lK = log(G * exp(dlo) / em) / LN2 + 1e-12
    V = lambda h: G * math.expm1(dlo + h) / em * (1 + 1e-12)
    I = int(round(H0 / st))
    C = []; prev = 0
    for i in range(I + 1):
        h = i * st
        c = min(cap(R, V(h), lK, h, eps, m) for m in modes)
        c = max(c, prev); C.append(c); prev = c
    tot = C[0] + sum((C[i + 1] - C[i]) * exp(-i * st) for i in range(I))
    CI = C[-1]
    tail = 0.0; i = I + 1; last = None
    while True:
        h = i * st
        fh = f_tail(R, lK, h, eps)
        term = max(CI, fh) * exp(-h)
        tail += term
        if fh >= CI and last is not None:
            r = (f_tail(R, lK, h + st, eps) * exp(-h - st)) / (fh * exp(-h))
            if r < 0.999 and term < 1e-12 * (tot + tail):
                tail += term * r / (1 - r)
                break
        last = term; i += 1
        if i > 10 ** 7: raise RuntimeError('tail')
    tail *= math.expm1(st)
    return R.omax * (tot + tail) * (1 + 1e-9)

if __name__ == '__main__':
    a = int(sys.argv[1]); tcap = None if sys.argv[2] == 'inf' else int(sys.argv[2])
    L3 = float(sys.argv[3]); R = Row(a, tcap)
    print('row %d tcap %s alpha %.5f omax %.5f' % (a, tcap, R.alpha, R.omax), flush=True)
    for arg in sys.argv[4:]:
        dlo, dhi = [float(x) for x in arg.split(',')]
        eps = min(dhi, R.LL)
        G0 = 0.97 * L3 * (-math.expm1(-dlo))
        g = gamma_up(R, G0, dlo, eps)
        print('  [%.3g, %.3g]: G0 = %.5g (Y1 = %.4g), Gamma_up(G0) = %.5g -> %s' % (dlo, dhi, G0, G0 / (-math.expm1(-dlo)), g,
              'G <= G0, Y1 < L3: EXCLUDED' if g < G0 else 'FAILS'), flush=True)
        G = min(g, G0); hist = [G]
        for _ in range(40):
            g2 = min(gamma_up(R, G, dlo, eps), G); hist.append(g2)
            if G - g2 < 1e-4 * G: G = g2; break
            G = g2
        print('     iterated G* <= %.5g, Y1 <= %.5g  (iterates %s)' % (G, G / (-math.expm1(-dlo)) * (1 + 1e-9),
              ['%.4g' % x for x in hist]), flush=True)
