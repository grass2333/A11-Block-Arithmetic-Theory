"""mixed rows: delta(n01,n2,Tmax) = {k z} ln mu with k = 2 n01 + 5 n2, z = ln3/ln(3/2)
(eta_0 = 2z - 5, eta_2 = 5z - 13).  Records of {k z} via semiconvergents (exact, mpmath 300 digits);
smallest p = n01 + n2 over representations of k; first p with delta < thr.
usage: python -B b4_mixfirst2.py thr ..."""
import sys
import mpmath as mp
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from b4_cf import records
mp.mp.dps = 300
LMU = mp.log(mp.mpf(3) / 2); z = mp.log(3) / LMU
recs = records(z, mp.mpf(10)**40)
def pmin(k):
    best = None
    for n2 in range(k // 5, -1, -1):
        r = k - 5 * n2
        if r % 2 == 0:
            p = r // 2 + n2
            if best is None or p < best: best = p
            break
    return best
# all k (not only records) matter for p; but delta(k) < thr needs {kz} < thr/ln mu, and the smallest such k is a record
for thr in sys.argv[1:]:
    t = mp.mpf(thr) / LMU
    # scan records in increasing k; the first record below t gives the smallest k; p is ~k/5, so also check larger
    # records whose pmin could be smaller (impossible: pmin(k) >= k/5 is increasing in k up to bounded error)
    ks = [(q, f) for q, f in recs if f < t]
    k0 = ks[0][0]
    cands = [(pmin(q), q, f) for q, f in recs if f < t and q <= 3 * k0]
    p0 = min(c[0] for c in cands if c[0] is not None)
    print("thr %s: smallest k = %d ({kz} ln mu = %s), smallest p = %d" % (thr, k0, mp.nstr(ks[0][1] * LMU, 5), p0))
    print("   min delta over k < k0: %s" % mp.nstr(min(f for q, f in recs if q < k0) * LMU, 5))
