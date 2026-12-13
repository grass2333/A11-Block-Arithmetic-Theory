"""vv9_open.py -- V9: list ALL Farey (Stern-Brocot upper-record) intervals left open by
height / sharp-height / BAND witnesses, at given lgN and P range.  Own code, mpmath interval arithmetic.
Records: Stern-Brocot walk towards lam = log2 3 with run lengths certified by interval arithmetic.
Interval of record (c,d): Q in [d, d_next-1], delta >= g = (c - d lam) ln2 (paper Lemma farey).
Witnesses (all comparisons interval-certified; 'certainly true' required to close):
  HEIGHT : 2P/(N-2) < g
  SHARPj : paper form, integer j minimal with 2P/(2^j-2) < g and Hex(P,N,d) >= j   (Hex with exact lam)
  SHARPr : real form 2P/(2^Hex - 2) < g (also valid; reported separately)
  BAND   : exists M>N (grid) : n = floor(v)+1, v = (g-P f(M))/(f(N)-f(M)); n>P or
           (2-lam)d - P f(N)/ln2 > n(lgM-1) + (lgM-b)S_{P-n} + (b-1)(P-n)
usage: python -I vv9_open.py lgN Pmin Pmax [gridstep_inv] [span]
"""
import sys
from mpmath import mp, mpf, iv
mp.dps = 50
iv.dps = 160
LAM = iv.log(3) / iv.log(2); LN2 = iv.log(2); B = iv.mpf(12) / 5

def cert_lt(x, y): return x.b < y.a

def records(Qmax):
    lo = (1, 1); hi = (2, 1); recs = [hi]
    while True:
        # move hi: hi_t = hi + t*lo is > lam while t < (hi_c - lam hi_d)/(lam lo_d - lo_c)
        r = (iv.mpf(hi[0]) - LAM * hi[1]) / (LAM * lo[1] - lo[0])
        t = int(mpf(r.a)); assert int(mpf(r.b)) == t and mpf(r.a) != t, "uncertain floor"
        for s in range(1, t + 1):
            recs.append((hi[0] + s * lo[0], hi[1] + s * lo[1]))
        hi = recs[-1]
        # move lo: lo_t = lo + t*hi < lam while t < (lam lo_d - lo_c)/(hi_c - lam hi_d)
        r = (LAM * lo[1] - lo[0]) / (iv.mpf(hi[0]) - LAM * hi[1])
        t = int(mpf(r.a)); assert int(mpf(r.b)) == t and mpf(r.a) != t, "uncertain floor"
        lo = (lo[0] + t * hi[0], lo[1] + t * hi[1])
        if recs[-1][1] > Qmax and lo[1] + hi[1] > Qmax * 10: break
    # sanity: every record above lam, consecutive det = 1 with lower neighbour
    for (c, d) in recs: assert cert_lt(LAM * d, iv.mpf(c))
    return recs

def f(z): return 2 / (z - 2)
def Cp(P): return sum(LAM ** j for j in range(P))
def S(m): return sum(LAM ** j for j in range(1, m + 1))
def Hex(P, N, Q): return B + ((2 - LAM) * Q - (B - 1) * P - 2 * P / ((N - 2) * LN2)) / Cp(P)

def band(P, N, d, g, lgN, step, span):
    need = (2 - LAM) * d - P * f(N) / LN2
    best = None
    for k in range(1, int(span * step)):
        lgM = iv.mpf(lgN) + iv.mpf(k) / step
        M = iv.mpf(2) ** lgM
        v = (g - P * f(M)) / (f(N) - f(M))
        n = int(mp.floor(mpf(v.a))) + 1          # n_s >= floor(v)+1 certainly if v.a used (n_s > v >= v.a)
        if n < 1: continue
        if n > P: return ('n>P', mpf(lgM.a), n, None)
        m = P - n
        ub = n * (lgM - 1) + (lgM - B) * S(m) + (B - 1) * m
        sl = need - ub
        if best is None or mpf(sl.a) > best[0]: best = (mpf(sl.a), mpf(lgM.a), n)
        if sl.a > 0: return ('slack', mpf(lgM.a), n, mpf(sl.a))
    return (None, best)

def main():
    lgN = int(sys.argv[1]); P0 = int(sys.argv[2]); P1 = int(sys.argv[3])
    step = int(sys.argv[4]) if len(sys.argv) > 4 else 64
    span = int(sys.argv[5]) if len(sys.argv) > 5 else 90
    N = iv.mpf(2) ** lgN
    QT = 10 ** 40
    recs = records(QT)
    ivs = []
    for i in range(len(recs) - 1):
        (c, d), (c2, d2) = recs[i], recs[i + 1]
        assert d2 > d
        ivs.append((c, d, d2 - 1, (c - d * LAM) * LN2))
        if d2 - 1 >= QT: break
    assert ivs[0][1] == 1 and ivs[-1][2] >= QT
    for i in range(len(ivs) - 1): assert ivs[i + 1][1] == ivs[i][2] + 1
    print("records: %d intervals tiling Q in [1, %d]" % (len(ivs), ivs[-1][2]))
    for P in range(P0, P1 + 1):
        cnt = {'height': 0, 'sharpj': 0, 'sharpr': 0, 'band': 0}
        opens = []
        for (c, d, R, g) in ivs:
            if R < 2 * P:      # Q >= 2p >= 2? only p = ... ; we do NOT skip: report but treat as needing witness
                pass
            if cert_lt(2 * P / (N - 2), g): cnt['height'] += 1; continue
            j = 2
            while not cert_lt(2 * P / (iv.mpf(2) ** j - 2), g): j += 1
            H = Hex(P, N, iv.mpf(d))
            if H.a >= j: cnt['sharpj'] += 1; continue
            if H.a > 1 and cert_lt(2 * P / (iv.mpf(2) ** H.a - 2), g): cnt['sharpr'] += 1; continue
            bb = band(P, N, iv.mpf(d), g, lgN, step, span)
            if bb[0] is not None: cnt['band'] += 1; continue
            opens.append((c, d, R, mp.nstr(mpf(g.a), 8), j, mp.nstr(mpf(H.a), 8), bb[1]))
        # tail as in V8 (Theorem G(a) to 10^150511, Rhin beyond)
        ht = Hex(P, N, iv.mpf(QT))
        okG = ht.a > (iv.log(2 * P * iv.exp(iv.mpf('13.824')) * QT + 2) / LN2).b and \
              ((2 - LAM) / Cp(P)).a > (1 / (QT * LN2)).b
        QR = iv.mpf(10) ** 150511
        okR = Hex(P, N, QR).a > (iv.log(2 * P * iv.exp(iv.mpf('6.1256')) * QR ** iv.mpf('13.3') + 2) / LN2).b and \
              ((2 - LAM) / Cp(P)).a > (iv.mpf('13.3') / (QR * LN2)).b
        print("P=%d: %s tail=%s OPEN=%d" % (P, cnt, okG and okR, len(opens)))
        for o in opens:
            print("    OPEN (D,Q)=(%d,%d) Qhi=%d g=%s j=%d Hex=%s best band (slack,lgM,n)=%s"
                  % (o[0], o[1], o[2], o[3], o[4], o[5], None if o[6] is None else tuple(mp.nstr(x, 6) for x in o[6])))
        sys.stdout.flush()

if __name__ == '__main__':
    main()
