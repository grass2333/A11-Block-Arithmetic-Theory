# vv6_gconst.py -- exact sup over n (q_n < 10^E) of ln((q_n + q_{n+1})/q_n) - ln ln 2  (Theorem G uniform constant)
import json, math, os, sys
from mpmath import mp, mpf, log
mp.dps = 40
CF_JSON = sys.argv[1] if len(sys.argv) > 1 else os.path.join('.work', 'ext7', 'vv6_cf_1M.json')  # written by vv6_cf.py
with open(CF_JSON) as fh:
    a = json.load(fh)['x']
qm, q = 0, 1      # q_{-1}, q_0
best = (0, None); E = 499
n = 0
while True:
    qn1 = a[n + 1] * q + qm          # q_{n+1}
    if q.bit_length() > 1700: break  # q_n > 10^511
    val = mpf(q + qn1) / q
    if q < 10 ** E and val > best[0]: best = (val, n)
    qm, q = q, qn1; n += 1
v, n = best
print('sup over q_n < 10^499 of (q_n+q_{n+1})/q_n = %s at n = %d (a_{n+1} = %d)' % (mp.nstr(v, 15), n, a[n + 1]))
print('   => constant ln(.) - ln ln 2 = %s   (L states 8.471; a*+2 form gives %s)' %
      (mp.nstr(log(v) - log(log(2)), 12), mp.nstr(log(a[n + 1] + 2) - log(log(2)), 12)))
