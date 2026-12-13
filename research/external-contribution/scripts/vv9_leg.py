"""vv9_leg.py -- V9 independent re-implementation of A4's window (Xmax), Lemma LEG-1 (Tmin, ranges),
the Legendre/CF candidate enumeration and the exact orbit (budget) checks.  Interval arithmetic (mpmath iv).
usage: python -I vv9_leg.py lgN P D Q [gridinv] [span]
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv9_lib import a11_return, convergents_both
from mpmath import mp, mpf, iv
mp.dps = 50
iv.dps = 120
LAM = iv.log(3) / iv.log(2); LN2 = iv.log(2); B = iv.mpf(12) / 5

def f(z): return 2 / (z - 2)
_C = {}
def C(n):
    if n not in _C: _C[n] = sum(LAM ** j for j in range(n)) if n > 0 else iv.mpf(0)
    return _C[n]
def S(m): return C(m + 1) - 1
def lg(n): return iv.log(iv.mpf(n)) / LN2

def xmax(P, lgN, d, g, gridinv, span):
    """rigorous upper bound for log2 Z.  For grid M: nmax = largest n not certainly band-infeasible
    (RHS decreasing in n); require P f(M) < g certainly (excludes n_s = 0, i.e. Z > M) and den > 0."""
    N = iv.mpf(2) ** lgN
    need0 = (2 - LAM) * d - P * f(N) / LN2
    best = None
    triv = iv.log(2 * P / g + 2) / LN2
    for k in range(1, span * gridinv):
        lgM = iv.mpf(lgN) + iv.mpf(k) / gridinv
        M = iv.mpf(2) ** lgM
        if not (P * f(M)).b < g.a: continue
        nmax = 0
        for n in range(1, P + 1):
            m = P - n
            rhs = n * (lgM - 1) + (lgM - B) * S(m) + (B - 1) * m
            if rhs.b < need0.a: break            # certainly infeasible; all larger n too
            nmax = n
        if nmax == 0: return ('n_s>=1 impossible and n_s=0 impossible: interval excluded', None)
        den = g - (P - nmax) * f(M)
        if not den.a > 0: continue
        X = iv.log(2 * nmax / den + 2) / LN2
        if best is None or X.b < best[0]: best = (mpf(X.b), mpf(lgM.a), nmax)
    return best, mpf(triv.b)

def params(P, lgN, d, g, Xmax):
    N = iv.mpf(2) ** lgN
    dmax = P * f(N)
    X = iv.mpf(Xmax)
    R0 = C(P) * (X - B) + (B - 1) * P - (2 - LAM) * d + dmax / LN2
    eps = 2 / ((N - 2) * LN2)
    k0 = (LAM - 1) * (B - 1)
    c0 = k0 - (2 - LAM)
    K2 = (LAM - 1) * C(P - 2) + 1
    Tmin = LAM * X + B * (1 - LAM) - 1 - R0 / K2 - 2 * C(P - 2) * (c0 + eps) / K2
    A = (R0 + C(P - 1) * (c0 + eps)) / ((LAM - 1) * C(P - 1) + 1)
    r0max = int(mp.floor(mpf(((R0 / C(P - 1) + k0 + eps) / (2 - LAM)).b)))
    s0max = 0
    for r0 in range(1, r0max + 1):
        E0 = (R0 - C(P - 1) * ((2 - LAM) * r0 - k0 - eps)) / (C(P - 1) + 1)
        if E0.b >= 0: s0max = max(s0max, 2 * r0 + int(mp.floor(mpf(E0.b))))
    x1max = LAM * X + B * (1 - LAM)
    l0max = int(mp.floor(mpf((X - 1).b)))
    l1max = int(mp.floor(mpf((x1max - 1).b)))
    Tint = int(mp.floor(mpf(Tmin.a)))
    Amax = int(mp.floor(mpf((iv.mpf(2) ** A).b)))
    return dict(R0=R0, Bud=R0 / C(P), c0=c0, k0=k0, eps=eps, Tmin=Tmin, A=A, Amax=Amax, r0max=r0max,
                s0max=s0max, l0max=l0max, l1max=l1max, Q0max=l0max + r0max,
                emin=2 + max(Tint, 0), emax=s0max + l1max, Tint=Tint, dmax=dmax)

def gen(Qlo, Qhi, elo, ehi, Amax, Tint):
    cands = set(); nprob = 0
    for Q in range(Qlo, Qhi + 1):
        t3 = 3 ** Q
        for e in range(elo, ehi + 1):
            nprob += 1
            lim = 1 << (e - Tint)
            for (p, k) in convergents_both(t3, 1 << e):
                if k % 2 == 0 or k > Amax: continue
                F = (p << e) - t3 * k
                if F <= 0: continue
                g = 1
                while g * k <= Amax:
                    if g * g * k * F < lim: cands.add((g * k, Q, e, g, k, p))
                    else: break      # increasing in g
                    g += 2
    return cands, nprob

def budget(z0, P, d, dmax, kmax=3):
    """exact orbit; Phi_k (lower bound of identity LHS) vs R(x0) (upper bound of RHS). interval-certified."""
    x0 = lg(z0)
    Rx0 = C(P) * (x0 - B) + (B - 1) * P - (2 - LAM) * d + dmax / LN2
    Phi = iv.mpf(0); z = z0; steps = []
    for j in range(kmax):
        ret = a11_return(z)
        if ret is None: return ('reaches 1', j, None, Rx0, steps)
        z1, l, q, r, s, H = ret
        steps.append((l, q, r, s))
        if z1 < z0: return ('below z0', j, None, Rx0, steps)
        Lj = B + LAM * (lg(z) - B) - lg(z1)
        Phi = Phi + C(P - 1 - j) * Lj + lg(q) + (s - 2 * r)
        z = z1
        q1 = z >> ((z & -z).bit_length() - 1)
        if (Phi + lg(q1)).a > Rx0.b: return ('budget', j + 1, Phi + lg(q1), Rx0, steps)
    return ('SURVIVES', kmax, Phi, Rx0, steps)

def main():
    lgN = int(sys.argv[1]); P = int(sys.argv[2]); D = int(sys.argv[3]); d = int(sys.argv[4])
    gridinv = int(sys.argv[5]) if len(sys.argv) > 5 else 64
    span = int(sys.argv[6]) if len(sys.argv) > 6 else 120
    g = (D - d * LAM) * LN2
    t0 = time.time()
    xb, triv = xmax(P, lgN, d, g, gridinv, span)
    print("P=%d lgN=%d (D,Q)=(%d,%d) g=%s  trivial log2(2P/g+2)=%s" % (P, lgN, D, d, mp.nstr(mpf(g.a), 8), mp.nstr(triv, 8)))
    print("Xmax=%s at lgM=%s nmax=%d  (P f(M) < g checked)" % (mp.nstr(xb[0], 10), mp.nstr(xb[1], 8), xb[2]))
    pr = params(P, lgN, d, g, xb[0])
    Xcrit = B + ((2 - LAM) * d - (B - 1) * P - pr['dmax'] / LN2) / C(P)
    print("Xcrit=%s Bud=%s Tmin=[%s,%s] A=%s Amax=%d r0max=%d s0max=%d l0max=%d l1max=%d Q0 in [2,%d] e in [%d,%d] c0=%s k0=%s"
          % (mp.nstr(mpf(Xcrit.a), 8), mp.nstr(mpf(pr['Bud'].b), 6), mp.nstr(mpf(pr['Tmin'].a), 8), mp.nstr(mpf(pr['Tmin'].b), 8),
             mp.nstr(mpf(pr['A'].b), 8), pr['Amax'], pr['r0max'], pr['s0max'], pr['l0max'], pr['l1max'], pr['Q0max'],
             pr['emin'], pr['emax'], mp.nstr(mpf(pr['c0'].a), 8), mp.nstr(mpf(pr['k0'].a), 8)))
    # fractional distances of floored quantities
    print("frac checks: Tmin %s, A-> 2^A %s" % (mp.nstr(mpf(pr['Tmin'].a) - pr['Tint'], 5), mp.nstr(mpf((iv.mpf(2) ** pr['A']).b) - pr['Amax'], 5)))
    if pr['Tmin'].a < 1:
        print("Tmin < 1: Legendre step not available"); return
    cands, nprob = gen(2, pr['Q0max'], pr['emin'], pr['emax'], pr['Amax'], pr['Tint'])
    qset = sorted(set((c[0], c[1]) for c in cands))
    print("CF problems %d; candidate tuples %d; distinct (q0,Q0) %d; distinct q0 %d  [%.1fs]"
          % (nprob, len(cands), len(qset), len(set(c[0] for c in cands)), time.time() - t0))
    for c in sorted(cands): print("   cand q0=%d Q0=%d e=%d g=%d k=%d p=%d" % c)
    zlo = 1 << lgN; zhi = int(mp.floor(mpf(2) ** xb[0])) + 1
    starts = set()
    for (q0, Q0) in qset:
        for l0 in range(1, Q0):
            z0 = q0 << (l0 + 1)
            if zlo <= z0 <= zhi: starts.add(z0)
    print("starts z0 in [2^%d, 2^Xmax]: %d" % (lgN, len(starts)))
    surv = 0
    for z0 in sorted(starts):
        why, k, Phi, Rx0, steps = budget(z0, P, d, pr['dmax'])
        if why == 'SURVIVES': surv += 1
        q0 = steps[0][1] if steps else None
        print("   z0=q0*2^%d q0=%s x0=%s: %s after %d returns; Phi/C_P=%s R/C_P=%s margin(bits abs)=%s steps=%s"
              % ((z0 & -z0).bit_length() - 1, q0, mp.nstr(mpf(lg(z0).a), 7), why, k,
                 None if Phi is None else mp.nstr(mpf((Phi / C(P)).a), 6), mp.nstr(mpf((Rx0 / C(P)).b), 6),
                 None if Phi is None else mp.nstr(mpf((Phi - Rx0).a), 5), [(s[0], s[2], s[3]) for s in steps]))
    print("SURVIVORS: %d   total %.1fs" % (surv, time.time() - t0))

if __name__ == '__main__':
    main()
