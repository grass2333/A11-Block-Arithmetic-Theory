"""V7 task 1: Theorem F3 (C4 sec. 2) independent check.
mode A: rows 0,1 vacuity;  mode B: 43 contracting letters, s0(c), tail grid;  mode C: exhaustive s <= smax."""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv7_lib import *
from math import log2, gcd, ceil, floor
from decimal import Decimal, getcontext

# ---------------- CF table & E_k ---------------
X, TERMS = cf_log2_3(1100)
CONV = convergents(TERMS)
getcontext().prec = 1100
LN2 = Decimal(2).ln()
EK = []   # (q_k, E_k) ; E_k bounds log2(1/eps) for q_k <= Q < q_{k+1}
for k, (pk, qk) in enumerate(CONV):
    if qk > 10 ** 250:
        break
    e = abs(Decimal(pk) - Decimal(qk) * X)          # |p - q x|, log2 units
    eps = 1 - (-(LN2 * e)).exp()
    E = float(-(eps.ln() / LN2))
    EK.append((qk, E))
# optional sanity check: compare with the rigorous CF table written by vv6_cf.py (not required)
try:
    with open(os.path.join('.work', 'ext7', 'vv6_cf_1M.json')) as fh:
        Lterms = json.load(fh)['x']
    nchk = sum(1 for a, b in zip(TERMS[:len(EK) + 2], Lterms) if a == b)
    print("CF agreement with vv6_cf_1M.json on first", nchk, "terms (table uses", len(EK), "convergents)")
except Exception as ex:
    print("optional CF cross-check skipped:", ex)

def ell_selfconsistent(Dcap):
    """largest admissible CF interval: q_k <= Dcap(E_k)/alpha; returns E_kmax (rigorous bound for log2(1/eps))."""
    best = None
    qlim = Dcap(EK[-1][1]) / ALPHA        # Dcap increasing in E, E_k increasing in k
    for k in range(len(EK) - 1):
        qk, E = EK[k]
        if qk > qlim:
            break
        if qk <= Dcap(E) / ALPHA:
            best = k
    assert best is not None and best < len(EK) - 2, "table too short"
    return EK[best][1]

# ---------------- Part A ---------------
def partA(smax=120):
    nsplit = 0; bad = 0
    for a in (0, 1):
        for s in range(smax + 1):
            Q2, D2, J2 = row_block(a, s)
            assert (Q2, D2) == (3 + s, 5 + s)
            for Q1 in range(1, Q2):
                for D1 in range(1, D2):
                    Q3, D3 = Q2 - Q1, D2 - D1
                    # existence: Q>=2, e>=1 (m'=1, K=e+1>=2 works)
                    ex1 = Q1 >= 2 and D1 - Q1 >= 1
                    ex3 = Q3 >= 2 and D3 - Q3 >= 1
                    if not (ex1 and ex3):
                        continue
                    nsplit += 1
                    if Q1 * ALPHA - D1 < 0 or Q3 * ALPHA - D3 < 0:
                        bad += 1
    return nsplit, bad

# ---------------- Part B ---------------
def contracting_letters():
    out = []
    for Q in range(2, 30):
        for e in range(1, 5):
            D = Q + e
            for sh, t in blocks_vec(Q, D):
                if lam(t) < 0:
                    out.append((sh, t))
    return out

def lam2(s):
    return (8 + s) * ALPHA - (13 + s)

def tail(c, s, ell):
    Qc, Dc, Jc = c
    gc = Jc / 2 ** Dc
    lc = -lam(c)
    lx = lam2(s) + lc
    kap = Qc * ALPHA / Dc
    G = log2(gc + 0.5)
    T1 = max(lx + 1 + G + ell, (1 + lc + ell) / kap)
    T2 = max(1 + ell, (1 + G + lc + ell) / kap)
    lhs = (2 * lx / lc - 2) * Dc
    return lhs, T1 + T2

def tail_ok(c, s):
    D2 = 13 + s
    ell = ell_selfconsistent(lambda E: 2 * D2 + tail(c, s, E)[1])
    lhs, T = tail(c, s, ell)
    return lhs - T, ell

def partB():
    L = contracting_letters()
    print("contracting letters with e<=4:", len(L))
    qs = sorted(set(t[0] for _, t in L)); print("  Q values:", qs, " min D/|lam| = %.4f" % min(t[1] / -lam(t) for _, t in L))
    res = {}
    for sh, c in L:
        last_fail = 0
        s = 1
        while s <= last_fail + 2000:
            m, ell = tail_ok(c, s)
            if m <= 0:
                last_fail = s
            s += 1
        res[(sh, c)] = last_fail + 1
    s0s = sorted(set(res.values()))
    print("s0 values:", s0s, " max s0 =", max(res.values()), "at", [k for k, v in res.items() if v == max(res.values())])
    for k, v in res.items():
        print("   ", k, "s0 =", v)
    # log grid
    worst = None
    for sh, c in L:
        x = 3.0
        while x < 1e197:
            s = int(x)
            m, ell = tail_ok(c, s)
            if m <= 0:
                print("GRID FAIL", sh, c, s)
            if worst is None or m / s < worst[0]:
                worst = (m / s, sh, s, ell)
            x *= 1.1
    print("log grid s in [3,1e197] (ratio 1.1): min margin/s = %.4f at %s s=%.3g ell=%.2f" % worst)
    return res

# ---------------- Part C ---------------
def iet_itin(n1, n2, n3):
    p = n1 + n2 + n3; x = 0; it = []; seen = 0
    for i in range(p):
        if x < n1:
            it.append(1); x += n2 + n3
        elif x < n1 + n2:
            it.append(2); x += n3 - n1
        else:
            it.append(3); x -= n1 + n2
        if x == 0 and i < p - 1:
            return None
    return it if x == 0 else None

def ell_uniform(Qcap):
    """max over 1 <= Q <= Qcap of log2(1/eps_min(Q)), eps_min exact (smallest D with 2^D > 3^Q)."""
    best = 0.0; arg = None
    for Q in range(1, Qcap + 1):
        A = 3 ** Q; D = A.bit_length()
        eps = Fr((1 << D) - A, 1 << D)
        v = -log2(float(eps)) if eps > Fr(1, 10 ** 300) else None
        if v > best:
            best = v; arg = (Q, D)
    return best, arg

def window_L(c_kap, c_one, kap, eps):
    """max integer d >= 0 with c_kap 2^{-kap d} + c_one 2^{-d} >= eps (safety factor); -1 if none."""
    epsl = eps * (1 - 1e-9)
    d = -1
    while c_kap * 2.0 ** (-kap * (d + 1)) + c_one * 2.0 ** (-(d + 1)) >= epsl:
        d += 1
        if d > 10000:
            raise RuntimeError
    return d

def triple_Dmax(t1, t2, t3, ell):
    (Q1, D1, J1), (Q2, D2, J2), (Q3, D3, J3) = t1, t2, t3
    A1, b1, A2, b2, A3, b3 = 3 ** Q1, 2 ** D1, 3 ** Q2, 2 ** D2, 3 ** Q3, 2 ** D3
    J13 = A3 * J1 + b1 * J3; J31 = A1 * J3 + b3 * J1
    ap = J13 - J2; bp = J2 - J31
    a1 = abs(ap) / b2; a2 = abs(bp) / b2; r2 = A2 / b2
    kap = min(1.0, min(t[0] * ALPHA / t[1] for t in (t1, t2, t3)))
    eps = 2.0 ** (-ell)
    Lg = window_L(a1 / r2, a2, kap, eps)   # X1 controls gamma
    Lb = window_L(a2 / r2, a1, kap, eps)   # X2 controls beta
    # vanishing possibility (exact divisibility, weakest case beta/gamma empty): X1=0 needs b2|a', A2|b'
    van = []
    if ap == 0 or bp == 0:
        van.append('zero')
    if ap != 0 and bp != 0:
        if ap % b2 == 0 and bp % A2 == 0:
            van.append('X1')
        if bp % b2 == 0 and ap % A2 == 0:
            van.append('X2')
    return 2 * D2 + max(Lb, 0) + max(Lg, 0), (Lb, Lg), van

def partC(smax, ell, slack=0):
    st = dict(vecpairs=0, letterpairs=0, cand_vec=0, cand_tri=0, integral=0, maxgcd=1, maxDmax=0, vanish=0,
              nonsingle_skipped=0, gcd_mismatch=0)
    t0 = time.time()
    for s in range(smax + 1):
        t2 = row_block(2, s)
        Q2, D2, J2 = t2
        assert (Q2, D2, J2) == (8 + s, 13 + s, 2016 << s)
        for Q1 in range(2, Q2 - 1):
            for D1 in range(Q1 + 1, D2):
                Q3, D3 = Q2 - Q1, D2 - D1
                if D3 - Q3 < 1:
                    continue
                B1 = blocks_vec(Q1, D1); B3 = blocks_vec(Q3, D3)
                if not B1 or not B3:
                    continue
                l1 = Q1 * ALPHA - D1; l3 = Q3 * ALPHA - D3
                if l1 > 0 and l3 > 0:
                    continue        # all letters expand -> Delta < 0
                st['vecpairs'] += 1
                pairs = [(x[1], y[1]) for x in B1 for y in B3]
                st['letterpairs'] += len(pairs)
                dm = {}
                for (t1, t3) in pairs:
                    if ell is None:   # C4-style self-consistent two-sided CF ell per triple
                        ellt = ell_selfconsistent(lambda E: triple_Dmax(t1, t2, t3, E)[0])
                    else:
                        ellt = ell
                    Dm, LL, van = triple_Dmax(t1, t2, t3, ellt)
                    dm[(t1, t3)] = Dm + slack
                    if van:
                        st['vanish'] += 1
                        print("VANISH-POSSIBLE", s, t1, t3, van)
                Dmax = max(dm.values())
                st['maxDmax'] = max(st['maxDmax'], Dmax)
                # all codings with D <= Dmax: N1 = n1+n2, N3 = n2+n3
                for N1 in range(2, Dmax // D1 + 1):
                    for N3 in range(2, (Dmax - N1 * D1) // D3 + 1):
                        D = N1 * D1 + N3 * D3
                        Q = N1 * Q1 + N3 * Q3
                        Dl = (1 << D) - 3 ** Q
                        if Dl <= 0:
                            continue
                        for n2 in range(1, min(N1, N3)):
                            n1, n3 = N1 - n2, N3 - n2
                            it = iet_itin(n1, n2, n3)
                            if (it is not None) != (gcd(N1, N3) == 1):
                                st['gcd_mismatch'] += 1
                            if it is None:
                                st['nonsingle_skipped'] += 1
                                continue
                            st['cand_vec'] += len(pairs)
                            for (t1, t3) in pairs:
                                if D <= dm[(t1, t3)]:
                                    st['cand_tri'] += 1
                                lett = {1: t1, 2: t2, 3: t3}
                                Qw, Dw, W = compose([lett[c] for c in it])
                                assert Qw == Q and Dw == D
                                r = W % Dl
                                if r == 0:
                                    st['integral'] += 1
                                    print("INTEGRAL", s, t1, t3, n1, n2, n3)
                                g = gcd(r, Dl)
                                st['maxgcd'] = max(st['maxgcd'], g)
        print("s=%d %s (%.0fs)" % (s, st, time.time() - t0)); sys.stdout.flush()
    return st

if __name__ == "__main__":
    mode = sys.argv[1]
    if 'A' in mode:
        print("Part A:", partA(120))
    if 'B' in mode:
        partB()
    if 'C' in mode:
        smax = int(sys.argv[2]); Qcap = int(sys.argv[3]); slack = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        if Qcap > 0:
            ell, arg = ell_uniform(Qcap)
            print("uniform ell for Q <= %d: %.4f (at Q,D = %s)" % (Qcap, ell, arg))
        else:
            ell = None; Qcap = 10 ** 9
            print("per-triple self-consistent CF ell (C4 style)")
        st = partC(smax, ell, slack)
        print("FINAL", st, " consistency: maxDmax/alpha = %.1f < Qcap %d" % (st['maxDmax'] / ALPHA, Qcap))
