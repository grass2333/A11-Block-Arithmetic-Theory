# vv6_mindelta.py -- min over 1 <= p < P of delta(p,Tmax) = {p eta} ln(3/2), from V6's eta CF (one-sided best
# approximations from below: p = q_n + j q_{n+1}, n even, 0 <= j <= a_{n+2}); brute-force cross-check for p < 10^6.
import json, math, os, sys
from mpmath import mp, mpf, log, floor, frac
mp.dps = 400
CF_JSON = sys.argv[1] if len(sys.argv) > 1 else os.path.join('.work', 'ext7', 'vv6_cf_1M.json')  # written by vv6_cf.py
with open(CF_JSON) as fh:
    D = json.load(fh)
def eta_of(row):
    return (5 * log(2) - 3 * log(3)) / log(mpf(3) / 2) if row < 2 else (13 * log(2) - 8 * log(3)) / log(mpf(3) / 2)

def cands(a, Pmax):
    ps, qs = [a[0], a[1] * a[0] + 1], [1, a[1]]
    while qs[-1] < Pmax * 10:
        n = len(qs); ps.append(a[n] * ps[-1] + ps[-2]); qs.append(a[n] * qs[-1] + qs[-2])
    out = []
    for n in range(0, len(qs) - 2, 2):
        for j in range(0, a[n + 2] + 1):
            p = qs[n] + j * qs[n + 1]
            if p < Pmax * 10: out.append(p)
    return sorted(set(out))

def mind(row, P, eta, cl):
    best = None
    for p in cl:
        if p >= P: break
        d = frac(p * eta) * log(mpf(3) / 2)
        if best is None or d < best[0]: best = (d, p)
    return best

for row, nm, Ps in ((0, 'eta01', [748445381835876705272758754269, 2714391114450346577]),
                    (2, 'eta2', [47172871759150132042440751496818824637523709079760664317674240139361307918903545])):
    eta = eta_of(row); a = D[nm]
    cl = cands(a, max(Ps))
    # brute-force cross-check of the candidate method
    bm = (10, 0); recs = []
    e = float(eta)
    for p in range(1, 10 ** 6):
        f = (p * e) % 1.0
        if f < bm[0]: bm = (f, p); recs.append(p)
    rec_c = []; cm = 10
    for p in cl:
        if p >= 10 ** 6: break
        f = float(frac(p * eta))
        if f < cm: cm = f; rec_c.append(p)
    print('row %d: brute records p<1e6 == candidate records: %s (%d records)' % (row, recs == rec_c, len(recs)))
    for P in Ps:
        d, p = mind(row, P, eta, cl)
        dP = frac(P * eta) * log(mpf(3) / 2)
        print('  P = %d (%.4g): min_{p<P} delta(p,Tmax) = %s at p = %d ;  delta(P) = %s'
              % (P, P, mp.nstr(d, 6), p, mp.nstr(dP, 6)))
