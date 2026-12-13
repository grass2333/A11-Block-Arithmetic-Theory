"""V3: independent rigorous tail for the defect-count corollary: for ALL p > PF and all k <= K,
every word with k defects is excluded by the size method (chain recursion, Theorem 4).

Only T = T_max(p) = floor(eta p) matters (all bounds monotone in T; T < T_max gives delta >= log mu).
kappa <= min(k, kbal) <= K, so one recursion with C_K = log(jK) + Lam_hi dominates every k <= K:
its partial sums Z_k bound Z*(k); infeasibility at step i excludes all k >= i (r_i < 0) resp. k > i (H < 0).
Floats: every operation rounded in the conservative direction by margin 1e-9 (values <= 1e6 in size,
double rounding error <= 1e-9 * 1e-3), so the computed sequence dominates the true greedy sequence.

Stage 2 (PF < p <= P2): {eta p} from a 200-bit rigorous eta interval (fixed point), delta_lo, Lam_hi.
   If the crude C_K recursion fails at some p, redo per k with kappa = kbal(T,k) (also conservative floats).
Stage 3 (P2 < p < 10^500+): for q_n <= p < q_(n+1): delta >= log(mu) |q_n eta - p_n| (best approximation);
   Lam <= log(1/d) + d/2; check max(P2+1,q_n) - K > Z_K.  (log of huge rationals via bit lengths.)
Stage 4 (p >= 10^500): paper's Laurent specialization log delta > -28 max(log(4Q)+19/50,10)^2 (ASSUMED from
   the paper), closed bound Z* <= C ((1+th)^K - 1)/(th log A), th = log lambda/log A.
usage: python -I v3_tail.py ROW K PF P2
"""
import sys, os, math, time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vlog

ROWS = {0: (27, 32, 7, 3, 5), 1: (27, 32, 1, 3, 5), 2: (6561, 8192, 7, 8, 13)}  # A b j q d0
M = 1e-9


def kbal_f(T, k):
    q, r = divmod(T, k)
    return (k - r) * (1 - (2 / 3) ** q) + r * (1 - (2 / 3) ** (q + 1))


def chain(C, K, LA, Ll, Lm):
    """conservative greedy recursion.  returns (kfeas, Zlist): kfeas = largest k for which the recursion
    is still feasible through step k (all k > kfeas are excluded), Zlist[k-1] = partial sum Z_k."""
    H, Z, Zs = 0.0, 0, []
    for i in range(1, K + 1):
        r = math.floor((C + H) / LA + M) - 1
        if r < 0:
            return i - 1, Zs
        Z += r
        Zs.append(Z)
        if i < K:
            H = H + r * Ll - (Lm - Ll) + M
            if H < -M:
                return i, Zs
            H = max(H, 0.0)
    return K, Zs


def excluded(p, kf, Zs):
    return all(p - k > Zs[k - 1] for k in range(1, kf + 1))


def main():
    row, K, PF, P2 = map(int, sys.argv[1:5])
    A, b, j, q, d0 = ROWS[row]
    L2, Lm_, L3 = vlog.logs(400)
    LA = float(q * L3[1]) * (1 - 1e-15)       # lower (conservative: bigger r)
    Ll = float(d0 * L2[1] - q * L3[0]) * (1 + 1e-15)  # upper
    Lm = float(Lm_[0]) * (1 - 1e-15)          # lower (gamma = Lm - Ll lower)
    t0 = time.time()
    # ---------------- stage 2
    P = 200
    elo, ehi = vlog.eta_interval(row, 400)
    Elo = (elo.numerator << P) // elo.denominator
    Ehi = -((-ehi.numerator << P) // ehi.denominator)
    ONE = 1 << P
    MASK = ONE - 1
    alo = ahi = 0
    bad, refined, minmarg = [], 0, None
    CK0 = math.log(j * K) + 1e-12
    lmu_lo = Lm
    for p in range(1, P2 + 1):
        alo += Elo
        ahi += Ehi
        if p <= PF:
            continue
        T = alo >> P
        if (ahi >> P) != T:
            raise SystemExit("eta precision insufficient at p=%d" % p)
        fr = (alo & MASK) / ONE * (1 - 1e-15)   # lower bound of {eta p}
        if fr <= 0:
            raise SystemExit("frac underflow p=%d" % p)
        d = fr * lmu_lo
        Lam = -math.log(-math.expm1(-d)) * (1 + 1e-13) + 1e-13
        kf, Zs = chain(CK0 + Lam, K, LA, Ll, Lm)
        if excluded(p, kf, Zs):
            continue
        refined += 1
        okp = True
        for k in range(1, min(K, T) + 1):
            Ck = math.log(j * kbal_f(T, k) * (1 + 1e-12)) + Lam + 1e-12
            kf2, Zs2 = chain(Ck, k, LA, Ll, Lm)
            if kf2 == k and p - k <= Zs2[k - 1]:
                okp = False
                bad.append((p, k))
                break
        if not okp and len(bad) > 50:
            break
    print("row %d K %d stage 2 (%d < p <= %d): crude bound insufficient at %d p (refined per k); failures: %s  [%.0fs]"
          % (row, K, PF, P2, refined, bad[:20], time.time() - t0), flush=True)
    # ---------------- stage 3
    elo, ehi = vlog.eta_interval(row, 4000)
    cf = vlog.cf_common(elo, ehi)
    conv = vlog.convergents(cf)
    bad3 = []
    n_used = 0
    covered_to = None
    for n in range(len(conv) - 1):
        pn, qn = conv[n]
        qn1 = conv[n + 1][1]
        if qn1 <= P2:
            continue
        if len(str(qn)) > 501:
            break
        start = max(P2 + 1, qn)
        lo_v, hi_v = qn * elo - pn, qn * ehi - pn
        assert lo_v * hi_v > 0
        dist = min(abs(lo_v), abs(hi_v))
        dlo = dist * Lm_[0]
        # Lam_hi = log(1/dlo) + dlo/2
        Lam = vlog.log_int_hi(1 / dlo, None) + float(dlo) / 2 + 1e-9
        kf, Zs = chain(math.log(j * K) + 1e-12 + Lam, K, LA, Ll, Lm)
        n_used += 1
        covered_to = qn1
        if not excluded(start, kf, Zs):
            bad3.append((n, qn))
    print("row %d K %d stage 3: %d CF intervals, covers p < q (%d digits); failures %s [%.0fs]"
          % (row, K, n_used, len(str(covered_to)), bad3[:10], time.time() - t0), flush=True)
    # ---------------- stage 4  (p >= covered_to >= 10^500)
    lp = (len(str(covered_to)) - 1) * math.log(10)  # log p >= lp
    th = Ll / LA
    s = ((1 + th) ** K - 1) / (th * LA)
    Lfac = math.log(4 * (q + 1)) + 0.38
    # C(p) <= log(jK) + log 2 + 28 (log p + Lfac)^2 ; need p - K > s C(p) for all p >= covered_to
    Cp = math.log(j * K) + math.log(2) + 28 * (lp + Lfac) ** 2
    ok4 = math.log(s * Cp + K) < lp - 5 and 56 * s * (lp + Lfac) < math.exp(min(lp, 700)) / 10
    print("row %d K %d stage 4 (p >= 10^%d, Laurent assumed): s=%.3g, Z* <= %.3g << p : %s"
          % (row, K, len(str(covered_to)) - 1, s, s * Cp, ok4))


if __name__ == "__main__":
    main()
