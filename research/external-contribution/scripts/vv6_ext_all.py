# vv6_ext_all.py -- every p <= 10^5: CF-bound margins for ext5, ext6 (3p/4 and floor), with mpmath interval arithmetic.
import json, math, os, sys
from mpmath import iv, mp
iv.dps = 30
CF_JSON = sys.argv[1] if len(sys.argv) > 1 else os.path.join('.work', 'ext7', 'vv6_cf_1M.json')  # written by vv6_cf.py
with open(CF_JSON) as fh:
    D = json.load(fh)
ROWS = {0: (27, 32, 7, 7, 'eta01'), 1: (27, 32, 6, 1, 'eta01'), 2: (6561, 8192, 2016, 7, 'eta2')}
lnlnmu = iv.log(iv.log(iv.mpf(3) / 2))
for r, (A, b, J, j, nm) in ROWS.items():
    a = D[nm]
    qs = [1]; qm, q = 0, 1
    while q < 10**6:
        qm, q = q, a[len(qs)] * q + qm; qs.append(q)
    lA, lb, lj, lJ = iv.log(A), iv.log(b), iv.log(j), iv.log(J)
    n = 0; m5 = (1e9, 0); m6 = (1e9, 0); m6f = (1e9, 0); fails = []
    for p in range(1, 100001):
        while not (qs[n] <= p < qs[n + 1]): n += 1
        rhs = iv.log(qs[n] + qs[n + 1]) - lnlnmu
        if p >= 3:
            v = (p - 1) * lA - lJ - rhs
            if not v.a > 0: fails.append(('5', p))
            if float(v.a) < m5[0]: m5 = (float(v.a), p)
        v = p * lA - (iv.mpf(3) * p / 4 - 1) * lb - lj - rhs
        if not v.a > 0: fails.append(('6', p))
        if float(v.a) < m6[0]: m6 = (float(v.a), p)
        if p >= 2:
            v = p * lA - ((3 * p) // 4 - 1) * lb - lj - rhs
            if not v.a > 0: fails.append(('6f', p))
            if float(v.a) < m6f[0]: m6f = (float(v.a), p)
    print('row %d, p <= 1e5: min margins (lower interval end) ext5 (p>=3) %s ; ext6 3p/4 %s ; ext6 floor (p>=2) %s ; failures %s'
          % (r, m5, m6, m6f, fails[:10]), flush=True)
