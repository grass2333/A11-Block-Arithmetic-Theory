"""vv8_cert.py -- V8 independent re-computation of A3's certificate (Theorem A3-1).
Own code. Upper records of lam = log2 3 generated from the continued fraction (semiconvergents),
optionally cross-checked against the rigorous CF table written by vv6_cf.py (.work/ext7/vv6_cf_1M.json, key 'x'); determinants/sides checked exactly / with interval arithmetic.
Witnesses (all in mpmath interval arithmetic):
  HEIGHT : 2P/(N-2) < g
  SHARP  : integer j>=2, 2P/(2^j-2) < g, Hex(P,N,L) >= j, Hex = b + ((2-lam)Q - (b-1)P - 2P/((N-2)ln2))/C_P(lam)
           (paper's H with exact lam; also report paper's rational-lambdabar H).
  BAND   : M > N, v = (g - P f(M))/(f(N)-f(M)), n = floor(v)+1 (>=1), need n <= P else excluded;
           excluded if (2-lam)L - P f(N)/ln2 > n(log2M - 1) + (log2M - b) S_{P-n} + (b-1)(P-n).
usage: python -I vv8_cert.py lgN Pmax
"""
import sys, os, json
from mpmath import mp, mpf, iv, floor as mfloor
mp.dps = 60
iv.dps = 150

LAM = iv.log(3) / iv.log(2)
LN2 = iv.log(2)
B = iv.mpf(12) / 5
lam_f = mp.log(3) / mp.log(2)

def cf_lam(nterms):
    out = []
    with mp.workdps(600):
        x = mp.log(3) / mp.log(2)
        for _ in range(nterms):
            a = int(mp.floor(x)); out.append(a); x = 1 / (x - a)
    return out

def upper_records(a, Qmax):
    # convergents p_k/q_k ; upper records = p_{k-1} + t p_k for k even, t = 0..a_{k+1}
    p = [a[0], a[0] * a[1] + 1]; q = [1, a[1]]
    for k in range(2, len(a)):
        p.append(a[k] * p[-1] + p[-2]); q.append(a[k] * q[-1] + q[-2])
    recs = []
    k = 0
    while True:
        # k even: p_k below; upper p_{k-1}
        if k == 0:
            pm1, qm1 = 1, 0  # p_{-1}/q_{-1} = 1/0
            ts = range(1, a[1] + 1)  # skip 1/0
        else:
            pm1, qm1 = p[k - 1], q[k - 1]; ts = range(0, a[k + 1] + 1)
        for t in ts:
            c, d = pm1 + t * p[k], qm1 + t * q[k]
            if not recs or (c, d) != recs[-1]:
                recs.append((c, d))
        if q[k + 1] > Qmax * 10: break
        k += 2
    return recs

def lt(x, y):  # certainly x < y
    return x.b < y.a

def f(z): return 2 / (z - 2)

def Cp(P): return sum(LAM ** j for j in range(P))

def S(m): return LAM * (LAM ** m - 1) / (LAM - 1) if m > 0 else iv.mpf(0)

def Hex(P, N, Q):
    return B + ((2 - LAM) * Q - (B - 1) * P - 2 * P / ((N - 2) * LN2)) / Cp(P)

def Hpaper(P, N, Q):
    lb = iv.mpf(125573666586150569315490533899) / iv.mpf(2) ** 96
    l2 = iv.mpf(6931471805599453) / 10 ** 16  # rational lower bound for ln 2
    assert l2.b < LN2.a and lb.a > LAM.b
    Cb = sum(lb ** j for j in range(P))
    return B + ((2 - lb) * Q - (B - 1) * P - 2 * P / ((N - 2) * l2)) / Cb

def band_try(P, N, L, g, lgM):
    M = iv.mpf(2) ** lgM
    v = (g - P * f(M)) / (f(N) - f(M))
    n = int(mfloor(mpf(v.a))) + 1
    if n < 1: return None
    if n > P: return (mpf('inf'), n)
    m = P - n
    need = (2 - LAM) * L - P * f(N) / LN2
    ub = n * (lgM - 1) + (lgM - B) * S(m) + (B - 1) * m
    sl = need - ub
    return (mpf(sl.a), n)

def band_best(P, N, L, g, lgN):
    # coarse float search then interval confirm
    best = None
    for k in range(1, 64 * 70):
        lgM = mpf(lgN) + mpf(k) / 64
        r = band_try(P, N, L, g, iv.mpf(lgM))
        if r is None: continue
        if best is None or r[0] > best[0]: best = (r[0], lgM, r[1])
        if r[0] == mpf('inf'): break
    return best

def main():
    lgN = int(sys.argv[1]); Pmax = int(sys.argv[2]); Pmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    N = iv.mpf(2) ** lgN
    a = cf_lam(120)
    ref_path = os.path.join('.work', 'ext7', 'vv6_cf_1M.json')   # optional cross-check (written by vv6_cf.py)
    assert a[0] == 1, "CF mismatch"
    if os.path.exists(ref_path):
        with open(ref_path) as fh:
            ref = json.load(fh)['x']
        assert a[:110] == ref[:110], "CF mismatch"
        print("CF cross-check against", ref_path, "on 110 terms: ok")
    else:
        print("CF cross-check skipped (", ref_path, "not found)")
    QT = 10 ** 40
    recs = upper_records(a, QT)
    # verify chain: record > lam, lower neighbour (c'-c, d'-d) < lam, det = 1, first d = 1
    assert recs[0] == (2, 1)
    ivs = []
    for i in range(len(recs) - 1):
        (c, d), (c2, d2) = recs[i], recs[i + 1]
        aa, bb = c2 - c, d2 - d
        assert bb * c - aa * d == 1 and bb >= 1
        assert lt(LAM * d, iv.mpf(c)) and lt(iv.mpf(aa), LAM * bb)
        g = (c - d * LAM) * LN2
        ivs.append((c, d, d2 - 1, g))
        if d2 - 1 >= QT: break
    assert ivs[-1][2] >= QT
    print("CF ok; intervals:", len(ivs), "cover Q in [1, %d]" % ivs[-1][2])
    for P in range(Pmin, Pmax + 1):
        nh = ns = nb = 0; fail = None; bandlist = []
        for (c, d, R, g) in ivs:
            if lt(2 * P / (N - 2), g): nh += 1; continue
            j = 2
            while not lt(2 * P / (iv.mpf(2) ** j - 2), g): j += 1
            if Hex(P, N, d).a >= j: ns += 1; continue
            bb = band_best(P, N, iv.mpf(d), g, lgN)
            if bb is not None and bb[0] > 0:
                nb += 1; bandlist.append((d, mp.nstr(bb[0], 4), mp.nstr(bb[1], 6), bb[2], mp.nstr(mpf((2 - LAM).a) * d, 4)))
                continue
            fail = (c, d, R, g, j, Hex(P, N, d), Hpaper(P, N, d), bb); break
        # tail Q >= QT : Theorem G(a) up to 10^150510.9, Rhin beyond
        h_t = Hex(P, N, QT)
        okG = h_t.a > (iv.log(2 * P * iv.exp(iv.mpf('13.824')) * QT + 2) / LN2).b
        okd = ((2 - LAM) / Cp(P)).a > (1 / (QT * LN2)).b
        QR = iv.mpf(10) ** 150511
        okR = Hex(P, N, QR).a > (iv.log(2 * P * iv.exp(iv.mpf('6.1256')) * QR ** iv.mpf('13.3') + 2) / LN2).b
        okRd = ((2 - LAM) / Cp(P)).a > (iv.mpf('13.3') / (QR * LN2)).b
        tail = okG and okd and okR and okRd
        if fail is None:
            print("P=%d: ALL EXCLUDED  height=%d sharp=%d band=%d tail=%s" % (P, nh, ns, nb, tail))
            if bandlist and P in (Pmax, 27, 82, 32, 89): print("    band intervals:", bandlist)
        else:
            c, d, R, g, j, he, hp, bb = fail
            print("P=%d: FAIL at (D,Q)=(%d,%d) R=%d g=%s j=%d Hex=%s Hpaper=%s band=%s ; tail=%s"
                  % (P, c, d, R, mp.nstr(mpf(g.a), 8), j, mp.nstr(mpf(he.a), 8), mp.nstr(mpf(hp.a), 8),
                     None if bb is None else (mp.nstr(bb[0], 5), mp.nstr(bb[1], 6), bb[2]), tail))
            print("    (passed before failure: height=%d sharp=%d band=%d)" % (nh, ns, nb))
            break
        sys.stdout.flush()

if __name__ == '__main__':
    main()
