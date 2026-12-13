"""Theorem BO-ALL: the p-ranges join without a gap, using only Theorem G(a) (p < 10^150509) and Rhin's
bound as quoted (p >= 10^150509).  No result of the form "every cycle has p >= P0" is used.
(notes/R2_band_row2.md, section 6)
  (i)   p = 1;
  (ii)  T <= Tmax - 1, every p >= 2: Theorem CX + Kraft count with delta >= ln(3/2);
  (iii) T = Tmax, 2 <= p <= 110: Theorem CX + exact Kraft count N(n) with the exact delta;
  (iv)  111 <= p < 10^150509: Theorem BO-G, Dsc > 8.0512236 ln p - 35.928129 > W*;
  (v)   T = Tmax, p >= 10^150509: lift lemma + refined count + Rhin (scan imported from vb1_bo).
Also an exhaustive cross-check: no pure row-2 word with p <= 12 and T <= Tmax is integral.
usage: python3 -B vb1_join.py
"""
import itertools
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
from mpmath import iv

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vb1_bo import Nrec, scan

iv.dps = 60
mp.mp.dps = 60
L = iv.log(iv.mpf(3) / 2)
ETA = (13 * iv.log(iv.mpf(2)) - 8 * iv.log(iv.mpf(3))) / L
OM = iv.mpf(63) / 256
S_UP = iv.log(iv.mpf(1232055) / 1000000) / iv.log(iv.mpf(3))     # s = log3 r, r^8 - r^7 >= 1
WSTAR = F(2947, 1514)                                            # 1 + 1433/1514
W = iv.mpf(WSTAR.numerator) / WSTAR.denominator
NV = Nrec(200)


def n_of(Mup):
    """n = floor(log3 M*) + 1 >= the true n, from an upper bound Mup (interval) for M*."""
    x = mp.mpf(Mup.b)
    n = int(mp.floor(mp.log(x) / mp.log(3))) + 1
    while mp.mpf(3) ** n <= x:
        n += 1
    return n


def integral_row2(ts):
    D = sum(13 + t for t in ts)
    Q = sum(8 + t for t in ts)
    Dl = 2 ** D - 3 ** Q
    if Dl <= 0:
        return False
    C = 0
    Dp = 0
    Qp = 0
    for t in ts:
        Qp += 8 + t
        C += 2016 * 2 ** t * 2 ** Dp * 3 ** (Q - Qp)
        Dp += 13 + t
    if C % Dl:
        return False
    y = C // Dl
    for t in ts:
        n = 3 ** (8 + t) * y + 2016 * 2 ** t
        if n % 2 ** (13 + t):
            return False
        y = n // 2 ** (13 + t)
    return True


def main():
    print("W* = 1 + 1433/1514 =", WSTAR, "=", float(WSTAR))
    # (i)
    print("(i)   p = 1: Tmax = floor(eta_2) = 0, single fixed point y = 2016/1631 =", F(2016, 1631), "not an integer")
    # (ii)
    c2 = OM * iv.exp(L * W) / (1 - iv.exp(-L))          # M* <= c2 p when delta >= ln(3/2)
    pmin = iv.exp(iv.log(c2) * S_UP / (1 - S_UP))
    print("(ii)  T <= Tmax-1: delta >= ln(3/2), M* <= c p with c = %s; contradiction p > N(n) <= (c p)^s for p > %s"
          % (mp.nstr(mp.mpf(c2.b), 8), mp.nstr(mp.mpf(pmin.b), 8)))
    ok2 = True
    for p in range(2, 5000):
        if not NV[n_of(c2 * p)] < p:
            ok2 = False
    print("      exact check p = 2..4999 with N(n): all N(n) < p:", ok2, "; analytic for larger p:", pmin.b < 2)
    # (iii)
    worst = None
    ok3 = True
    for p in range(2, 111):
        T = int(mp.floor(mp.mpf(ETA.a) * p))
        assert (ETA * p - T).a > 0 and (ETA * p - T).b < 1
        delta = (ETA * p - T) * L
        Mup = OM * p * iv.exp(L * W) / (1 - iv.exp(-delta))
        n = n_of(Mup)
        Nn = NV[n]
        if not Nn < p:
            ok3 = False
            print("      FAIL p =", p)
        r = Nn / p
        if worst is None or r > worst[0]:
            worst = (r, p, T, mp.nstr(mp.mpf(delta.a), 6), n, Nn)
    print("(iii) T = Tmax, 2 <= p <= 110: all p > N(n):", ok3, "; worst N(n)/p = %.4f at p=%d (T=%d, delta=%s, n=%d, N(n)=%d)" % worst)
    # (iv)
    A, B = mp.mpf('8.0512236'), mp.mpf('35.928129')
    p0 = mp.e ** ((B + mp.mpf(WSTAR.numerator) / WSTAR.denominator) / A)
    print("(iv)  BO-G bound 8.0512236 ln p - 35.928129 exceeds W* for p > %s; at p = 111 it is %s"
          % (mp.nstr(p0, 8), mp.nstr(A * mp.log(111) - B, 8)))
    # (v)
    for Wt in (F(389, 200), WSTAR):
        r = scan(Wt, 1514, 'refined')
        print("(v)   tail p >= 10^150509, T = Tmax, W = %s, q = 1514, K = %d: ok=%s, min margin %.2f bits"
              % (Wt, r['K'], r['ok'], r['minmarg']))
    allok = ok2 and pmin.b < 2 and ok3 and p0 < 111 and scan(WSTAR, 1514, 'refined')['ok']
    print("BO-ALL ranges join with no gap (p = 1 | T <= Tmax-1 | 2..110 | 111..10^150509 | >= 10^150509):", allok)
    # cross-check: exhaustive integrality for small p (all increments, T <= Tmax)
    cnt = 0
    integral = 0
    for p in range(1, 13):
        Tm = int(mp.floor(mp.mpf(ETA.a) * p))
        for T in range(0, Tm + 1):
            for cuts in itertools.combinations(range(T + p - 1), p - 1):
                prev = -1
                ts = []
                for c in cuts + (T + p - 1,):
                    ts.append(c - prev - 1)
                    prev = c
                cnt += 1
                integral += integral_row2(ts)
    print("cross-check: all %d pure row-2 words with p <= 12, T <= Tmax: integral = %d" % (cnt, integral))


if __name__ == '__main__':
    main()
