"""V5 task 4a: K2 thresholds (own code).
Criterion (Theorem R, genuine A11 blocks): dmin * L(p) >= log2(jb p) + psi + log2(1/eps), L(p) = max{L: (L+1)^3 < p}
(P(L) <= (L+1)^3 < p forces a repeat of L blocks), psi = |log2 r_u - log2 r_w|.
Exact for p <= PMAX over every (n_u,n_w) (gcd 1, Delta > 0); tail p > PMAX via own CF table (to Q ~ 1e45) + Laurent."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv5_lib import *
from vv5_cf import cf_table, delta_lower
from math import log, gcd, expm1
from fractions import Fraction as Fr

PAIRS = [((3, 5), (4, 6)), ((3, 5), (7, 11)), ((3, 5), (8, 13)), ((8, 13), (9, 14)), ((3, 5), (5, 8)), ((3, 5), (6, 10))]
_, TAB = cf_table()

def Lcube(p):
    L = 0
    while (L + 2) ** 3 < p:
        L += 1
    return L          # max L with (L+1)^3 < p   (L=0 if p <= 8)

def Le_bound(Qmax):
    d = delta_lower(Qmax, TAB)
    return -log(-expm1(-d), 2)

def laurent_Le(Q):
    x = max(log(4 * Q) + 0.38, 10.0)
    return 28 * x * x / log(2) + 0.02      # log2(1/eps) <= log2(1/delta) + tiny

def analyze(u, w, PMAX=1200):
    Bu = blocks_with_vector(*u); Bw = blocks_with_vector(*w)
    jbF = max(Fr(b[2], 2 ** b[1]) for _, b in Bu + Bw); jb = float(jbF)
    lu = u[0] * LOG2_3 - u[1]; lw = w[0] * LOG2_3 - w[1]
    psi = abs(lu - lw); dmin = min(u[1], w[1])
    fails = []
    for p in range(2, PMAX + 1):
        L = Lcube(p)
        for nu in range(1, p):
            nw = p - nu
            if gcd(nu, nw) != 1:
                continue
            D = nu * u[1] + nw * w[1]; Q = nu * u[0] + nw * w[0]
            dl = D * 0.6931471805599453 - Q * 1.0986122886681098
            if dl < -1e-7:
                continue
            if dl > 1e-6:
                Le = -log(-expm1(-dl), 2)
            else:
                Dl = 2 ** D - 3 ** Q
                if Dl <= 0:
                    continue
                Le = D - log2_int(Dl)
            if dmin * L < log(jb * p, 2) + psi + Le + 1e-9:
                fails.append((p, nu, nw))
    p0 = max(f[0] for f in fails) if fails else 1
    # tail: worst point of each L-plateau is its right end p = (L+2)^3 (RHS increasing in p)
    qmax = max(u[0], w[0])
    # Laurent alone: where does it start to suffice (for comparison with C3's cut at Q = 6.5e10)?
    # beyond L = 3e5 the difference is increasing (derivative dmin - O(log L / L) > 0).
    L = Lcube(PMAX + 1); last_bad = None
    while L < 3 * 10 ** 5:
        pend = (L + 2) ** 3
        if dmin * L < log(jb * pend, 2) + psi + laurent_Le(pend * qmax):
            last_bad = pend
        L += 1
    tail_ok = True; L = Lcube(PMAX + 1); firstbad = None
    cf_end = None
    while True:
        pend = (L + 2) ** 3
        Qm = pend * qmax
        if last_bad is not None and (L + 1) ** 3 + 1 > last_bad:
            cf_end = (L + 1) ** 3; break
        if last_bad is None:
            cf_end = PMAX; break
        Le = Le_bound(Qm)
        if dmin * L < log(jb * pend, 2) + psi + Le:
            tail_ok = False; firstbad = (L, pend); break
        L += 1
    return dict(classes=(u, w), nblocks=(len(Bu), len(Bw)), jb=round(jb, 5), psi=round(psi, 4), dmin=dmin,
                nfail=len(fails), p0=p0, fails=fails, tail_cf_ok=tail_ok, tail_firstbad=firstbad,
                cf_covers_p_upto=cf_end, laurent_alone_fails_upto_p=last_bad)

if __name__ == "__main__":
    lines = []
    for (u, w) in PAIRS:
        r = analyze(u, w)
        s = "%s|%s blocks=%s jb=%s psi=%s dmin=%d: failing (n_u,n_w) %d, p0 = %d; tail via CF ok=%s (CF table covers p <= %.3g); Laurent alone insufficient up to p = %.3g (Q ~ %.3g)" % (
            u, w, r['nblocks'], r['jb'], r['psi'], r['dmin'], r['nfail'], r['p0'], r['tail_cf_ok'],
            r['cf_covers_p_upto'], r['laurent_alone_fails_upto_p'] or 0, (r['laurent_alone_fails_upto_p'] or 0) * max(u[0], w[0]))
        print(s); lines.append(s)
        lines.append("   failing (p,n_u,n_w): " + repr(r['fails']))
    open(os.path.join(os.makedirs(os.path.join('.work', 'ext7'), exist_ok=True) or os.path.join('.work', 'ext7'), "vv5_k2thr_out.txt"), "w").write("\n".join(lines) + "\n")
