"""Pure row 2: Kraft count of merged 3-adic classes, Theorem BO-G constants, CF(eta_2), and the
BO-ALL tail scan for p >= 10^150509 (Rhin regime) with the original ceil count and with the refined count.
(notes/R2_band_row2.md, sections 4 and 6)
usage: python3 -B vb1_bo.py [quick]      ("quick" skips the per-q threshold table)
stdlib + mpmath; no numpy.
"""
import math
import sys
from fractions import Fraction as F

import mpmath as mp
from mpmath import iv

mp.mp.dps = 80
iv.dps = 80
ln2, ln3 = mp.log(2), mp.log(3)
L = ln3 - ln2
g0 = 13 * ln2 - 8 * ln3
eta = g0 / L
om = mp.mpf(63) / 256

LN2, LN3, LL, ETA = math.log(2), math.log(3), float(L), float(eta)
LNOM = math.log(63 / 256)
X0 = 150509 * math.log(10)          # ln p at the start of the Rhin regime
ETAm = ETA - 1e-12                  # 8 + alpha >= 8 + eta - 1/p  (T = Tmax)


def Nrec(M):
    """N(m): bound for the number of residues y mod 3^m reachable in the backward row-2 tree."""
    N = [0] * (M + 1)
    for m in range(1, M + 1):
        N[m] = 1 if m <= 8 else 1 + sum(N[1:m - 7])
    return N


def exact_R(M):
    R = {}
    for m in range(1, M + 1):
        mod = 3 ** m
        inv2 = pow(2, -1, mod)
        S = set()
        S.add((2016 * pow(inv2, 13, mod)) % mod)      # latest letter with 8 + t >= m (merged leaf)
        for t in range(0, m - 8):                    # 8 + t < m
            k = m - 8 - t
            for r in R[k]:
                S.add((pow(3, 8 + t) * r + pow(2, t) * 2016) * pow(inv2, 13 + t, mod) % mod)
        R[m] = S
    return R


# ------------------------------------------------------------------ BO-ALL tail (Rhin regime)
def consts(W):
    """ln M* <= 14.3 X + C  (X = ln p), Rhin: ln(1/delta) < 13.3 ln Q + 6.1256, Q < (8+eta) p.
    1/(1 - e^{-delta}) <= 1/delta + 1 < R + 1 with R = e^{6.1256} Q^{13.3}; ln(R + 1) - ln R < 1/R (in the 1e-9)."""
    return LNOM + LL * float(W) + 13.3 * math.log(8 + ETA) + 6.1256 + 1e-9


def Kof(W, q):
    beta = W - 1
    if isinstance(W, F):
        return math.ceil(beta * q) + 1          # exact grid-lemma count
    return math.floor(beta * q) + 2             # float form (>= the exact count)


def scan(W, q, mode, need_detail=True):
    """All p >= 10^150509 with T = Tmax: exact scan over the step values of l, then a convex smooth
    bound with a positive derivative.  Margin = log2 p - (1 + log2(l+1) + N), N the band-window count:
       mode 'ceil'   : N <= ceil(l/q) K                       (original count)
       mode 'refined': N <= floor(l/q) K + min(l mod q, K)     (exact remainder block)."""
    K = Kof(W, q)
    C = consts(W)
    Wf = float(W)
    extra = K if mode == 'ceil' else K * (q - K) / q
    c1 = 14.3 / (LN3 * (8 + ETAm))

    def ll_of(X):
        return ((14.3 * X + C) / LN3 + 1 + Wf) / (8 + ETAm) + 1

    def smooth(X):
        ll = ll_of(X)
        return X / LN2 - (1 + math.log2(ll + 1) + ll * K / q + extra)

    def dsmooth(X):
        return 1 / LN2 - c1 * (1 / ((ll_of(X) + 1) * LN2) + K / q)

    Xend = X0
    while not (smooth(Xend) > 0 and dsmooth(Xend) > 0):
        Xend *= 1.02
        if Xend > 4e6:
            return dict(ok=False, K=K, tail='no smooth tail')
    n0 = math.floor((14.3 * X0 + C) / LN3) + 1
    l0 = math.ceil((n0 + Wf) / (8 + ETAm))
    n1 = math.floor((14.3 * Xend + C) / LN3) + 1
    l1 = math.ceil((n1 + Wf) / (8 + ETAm))
    best = None
    nfail = 0
    first = None
    for l in range(l0, l1 + 1):
        nmin = math.floor((l - 1) * (8 + ETAm) - Wf) + 1
        XL = max(X0, ((nmin - 1) * LN3 - C) / 14.3)
        if mode == 'ceil':
            N = -(-l // q) * K
        else:
            N = (l // q) * K + min(l % q, K)
        marg = XL / LN2 - (1 + math.log2(l + 1) + N)
        if best is None or marg < best[0]:
            best = (marg, XL)
        if marg <= 0:
            nfail += 1
            if first is None:
                first = XL
            if not need_detail:
                return dict(ok=False, K=K)
    return dict(ok=(nfail == 0), K=K, nfail_l=nfail, minmarg=best[0], log10p_at_min=best[1] / math.log(10),
                first_fail_log10p=(None if first is None else first / math.log(10)),
                smooth_tail_from_log10p=Xend / math.log(10))


def wstar(q, mode, iters=32):
    lo, hi = 1.0, 1.9999999
    if not scan(lo + 1e-9, q, mode, False)['ok']:
        return None
    for _ in range(iters):
        mid = (lo + hi) / 2
        if scan(mid, q, mode, False)['ok']:
            lo = mid
        else:
            hi = mid
    return lo


def convergents(n=25):
    x = eta
    cf = []
    for _ in range(n):
        a = int(mp.floor(x))
        cf.append(a)
        x = 1 / (x - a)
    convs = []
    h0, k0, h1, k1 = 1, 0, cf[0], 1
    convs.append((h1, k1))
    for a in cf[1:]:
        h0, k0, h1, k1 = h1, k1, a * h1 + h0, a * k1 + k0
        convs.append((h1, k1))
    return cf, convs


def main():
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    print("eta_2 =", mp.nstr(eta, 30), " L = ln(3/2) =", mp.nstr(L, 20), " g0 =", mp.nstr(g0, 20))

    print("\n--- Kraft count of merged 3-adic classes")
    Nv = Nrec(400)
    R = exact_R(34)
    print("exact |R(m)| <= N(m) for m <= 34:", all(len(R[m]) <= Nv[m] for m in R),
          " samples (m, |R(m)|, N(m)):", [(m, len(R[m]), Nv[m]) for m in (9, 17, 25, 34)])
    rstar = mp.findroot(lambda r: r ** 8 - r ** 7 - 1, 1.23)
    print("root r* of r^8 = r^7 + 1:", mp.nstr(rstar, 20), " s* = log3 r* =", mp.nstr(mp.log(rstar) / ln3, 15))
    rq = F(1232055, 1000000)
    assert rq ** 8 - rq ** 7 >= 1, "rational r not admissible"
    s_cert = iv.log(iv.mpf(rq.numerator) / rq.denominator) / iv.log(3)
    s_up = mp.mpf(s_cert.b)
    print("rational r =", rq, " r^8 - r^7 - 1 =", float(rq ** 8 - rq ** 7 - 1), " s = log3 r <=", mp.nstr(s_up, 15))
    print("N(m) <= r^(m-1) for m <= 400:", all(F(Nv[m]) <= rq ** (m - 1) for m in range(1, 401)),
          "(general proof by induction: N(m) <= 1 + (r^(m-8) - 1)/(r - 1) <= r^(m-1))")
    s_lo = mp.mpf('0.18996')
    Phi = iv.power(3, -8 * iv.mpf('0.18996')) / (1 - iv.power(3, -iv.mpf('0.18996')))
    print("Phi(0.18996) = 3^(-8s)/(1-3^(-s)) <= 1:", Phi.b <= 1, mp.nstr(mp.mpf(Phi.b), 12))

    print("\n--- Theorem BO-G constants (p primitive, p < 10^150509, Theorem G(a))")
    # p <= N(n) <= r^(n-1) <= M*^s,  n = floor(log3 M*) + 1;
    # M* = om p e^{L Dsc}/(1 - e^{-delta}) <= om p e^{L Dsc} (1/delta + 1) <= om p e^{L Dsc} e^{cG} (8+eta) p
    # (1/(1 - e^{-x}) <= 1/x + 1 for x > 0; note 1/(1 - e^{-x}) = 1/x + 1/2 + x/12 - ... exceeds 1/x + 1/2)
    A = (1 / s_up - 2) / L
    for cG in ('13.824', '13.8237'):
        B = (mp.log(om * (8 + eta)) + mp.mpf(cG)) / L
        print("  with ln(1/delta + 1) < ln Q + %s:  Dsc > %s ln p - %s" % (cG, mp.nstr(A, 12), mp.nstr(B, 12)))
    Bsh = (mp.log(om * (8 + eta)) + mp.mpf('13.8237')) / L
    absorb = 8 * (mp.e ** mp.mpf('13.8237') - mp.e ** mp.mpf('13.82365424'))
    print("  +1 absorbed: Q (e^13.8237 - e^13.82365424) >= 8 (...) =", mp.nstr(absorb, 6), "> 1:", absorb > 1)
    print("  stated form Dsc > 8.0512236 ln p - 35.928129 valid:", mp.mpf('8.0512236') <= A and mp.mpf('35.928129') >= Bsh)
    Ax = (1 / s_lo - 2) / L
    Bx = (mp.log(3 ** 8 * om * (8 + eta)) + mp.mpf('13.824')) / L
    print("  looser form (3^(s(n+7)), s = 0.18996): Dsc > %s ln p - %s" % (mp.nstr(Ax, 12), mp.nstr(Bx, 12)))
    for p in ['1e12', '1e20', '1e100', '1e150509']:
        lp = mp.log(mp.mpf(p))
        print("   p = %-9s  stated bound %-14s  looser form %s" % (p, mp.nstr(mp.mpf('8.0512236') * lp - mp.mpf('35.928129'), 10),
                                                       mp.nstr(Ax * lp - Bx, 10)))

    print("\n--- CF of eta_2 and convergents a/q")
    cf, convs = convergents()
    print("CF(eta_2) =", cf)
    for (a, q) in convs[:18]:
        print("   %d/%d  q^2|eta - a/q| = %s" % (a, q, mp.nstr(q * q * abs(eta - mp.mpf(a) / q), 6)))

    print("\n--- BO-ALL tail, all p >= 10^150509, T = Tmax (Rhin as quoted)")
    W1, q1 = 1.9451783, 1514
    for mode in ('ceil', 'refined'):
        print("W=%.7f q=%d mode=%-7s:" % (W1, q1, mode), scan(W1, q1, mode))
    K1 = Kof(W1, q1)
    print("slope ratio (bits per bit of p) at W=%.7f: with K/q = %.6f ; with beta = %.6f" %
          (W1, K1 / q1 * 14.3 * LN2 / (LN3 * (8 + ETA)), (W1 - 1) * 14.3 * LN2 / (LN3 * (8 + ETA))))
    Wst = 1 + F(1433, 1514)
    for W in (F(389, 200), Wst):
        print("exact W = %s (= %.10f), q = 1514, refined:" % (W, float(W)), scan(W, 1514, 'refined'))
    for K in (1434, 1435):
        print("  asymptotic rate K/q * 14.3 ln2/(ln3 (8+eta)) for K = %d: %.6f (< 1 needed)" %
              (K, K / 1514 * 14.3 * LN2 / (LN3 * (8 + ETA))))
    print("asymptotic ceiling for any q: W < 1 + (8+eta) ln3/(14.3 ln2) = %.6f" % (1 + (8 + ETA) * LN3 / (14.3 * LN2)))
    print("W* (ceil count), q = 1514: %.7f" % wstar(1514, 'ceil'))
    if not quick:
        for (a, q) in convs:
            if 300 <= q <= 120000:
                print("q=%6d  W*(refined count, all p >= 10^150509) = %.7f" % (q, wstar(q, 'refined')), flush=True)


if __name__ == '__main__':
    main()
