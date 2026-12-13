"""V4: A's uniform single-run Theorem S constants.
 (r+1) log b >= log j + T log mu + Lam  (=> nonintegral), and T log mu + Lam <= p log lambda + log(1/delta),
 delta >= log mu / ((a_(n+1)+2) q_n) >= log mu / ((a*+2) p)   for q_n <= p < q_(n+1), q_n < 10^499.
 => r+1 >= theta_0 p + (log p + log j + log(a*+2) - log log mu)/log b  suffices.
All constants as rigorous rational upper bounds (own log intervals).  Cross-check with the exact s*(p).
"""
import sys, os, json, math
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vlog

ROWS = {0: (3, 5, 7), 1: (3, 5, 1), 2: (8, 13, 7)}
L2, Lm, L3 = vlog.logs(600)


def log_hi(x):  # rigorous upper bound of log of a positive rational (series via log(x)=2atanh)
    x = Fr(x)
    e = 0
    while x >= 2:
        x /= 2; e += 1
    while x < 1:
        x *= 2; e -= 1
    z = (x - 1) / (x + 1)  # 0 <= z < 1/3
    s, term, n = Fr(0), z, 0
    while n < 60:
        s += term / (2 * n + 1); term *= z * z; n += 1
    s += term / ((2 * n + 1) * (1 - z * z))
    return 2 * s + (e * L2[1] if e >= 0 else e * L2[0])


def main():
    # optional: directory holding the exact s*(p) tables s33_r01.json / s25_r2.json (not shipped, > 1 MB)
    base = sys.argv[1] if len(sys.argv) > 1 else None
    for row, (q, d0, j) in ROWS.items():
        lo, hi = vlog.eta_interval(row, 4000)
        cf = vlog.cf_common(lo, hi)
        conv = vlog.convergents(cf)
        idx = [n for n in range(len(conv) - 1) if len(str(conv[n][1])) <= 499]
        astar = max(cf[n + 1] for n in idx)
        nst = [n for n in idx if cf[n + 1] == astar][0]
        assert len(str(conv[idx[-1] + 1][1])) >= 500  # the CF reaches beyond 10^499
        lb_lo = d0 * L2[0]
        th0_hi = (d0 * L2[1] - q * L3[0]) / lb_lo
        lmu_lo = Lm[0]
        c_hi = (log_hi(j) + log_hi(astar + 2) + log_hi(1 / lmu_lo)) / lb_lo
        sl_hi = 1 / lb_lo
        print("row %d: a* = %d (at q_n=%s); r+1 >= %.10f p + %.8f ln p + %.8f suffices (upper bounds)"
              % (row, astar, str(conv[nst][1])[:12], float(th0_hi), float(sl_hi), float(c_hi)))
        f = os.path.join(base, "s33_r01.json" if row < 2 else "s25_r2.json") if base else None
        if f is None or not os.path.exists(f):
            print("    exact-front cross-check skipped (s*(p) table not supplied)")
            continue
        with open(f) as fh:
            data = json.load(fh)[str(row)]
        worst, bad = -1e9, 0
        for p, T, s in data:
            if T == 0:
                continue
            need = p - s  # exact: runs >= need are excluded at T_max; runs need-1 are not (by that criterion)
            bound = float(th0_hi) * p + float(sl_hi) * math.log(p) + float(c_hi)
            # Theorem S excludes r iff r >= ceil(bound - 1); exact front excludes r iff r >= need.
            # consistency (Theorem S weaker than s*):  ceil(bound - 1) >= need  <=>  bound > need
            if not bound > need + 1e-9:
                bad += 1
            worst = max(worst, need - float(th0_hi) * p)
        print("    exact front p<=%d: violations of (p - s*(p) + 1 <= bound) = %d ; max (p - s*(p) - theta0 p) = %.4f"
              % (data[-1][0], bad, worst))


if __name__ == "__main__":
    main()
