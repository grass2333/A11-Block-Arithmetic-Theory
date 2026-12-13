# vw2_r4.py -- word counts N3(Q,D) by an independent DP (generating function in (x,y)),
# usage: python3 -B vw2_r4.py           (notes/W_word_side.md, R4)
# Syracuse counts, ratios at record-small positive gaps, and the asymptotic growth exponent along
# D/Q = log2(3) from the saddle point of 1/(1-L(x,y)), L = (2 x^3 y^5 + x^8 y^13)/(1 - x y).
import sys, os
from math import comb, log, log2
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

QM, DM = 310, 490
# DP over the "letter" GF: words = sequences of letters; letter = (r,t).  Use auxiliary array
# S[Q][D] = sum_{t>=0} N[Q-t][D-t]  (so that sum over t is O(1)).
N = [[0] * (DM + 1) for _ in range(QM + 1)]
S = [[0] * (DM + 1) for _ in range(QM + 1)]  # S[Q][D] = N[Q][D] + S[Q-1][D-1]
for Qv in range(QM + 1):
    for Dv in range(DM + 1):
        if Qv == 0 and Dv == 0:
            n = 1
        else:
            n = 0
            # row 0 and row 1: (3+t, 5+t): sum_t N[Q-3-t][D-5-t] = S[Q-3][D-5]
            if Qv >= 3 and Dv >= 5:
                n += 2 * S[Qv - 3][Dv - 5]
            if Qv >= 8 and Dv >= 13:
                n += S[Qv - 8][Dv - 13]
        N[Qv][Dv] = n
        S[Qv][Dv] = n + (S[Qv - 1][Dv - 1] if Qv >= 1 and Dv >= 1 else 0)

l23 = log(3) / log(2)
best = []
for Qv in range(1, QM + 1):
    Dv = int(Qv * l23) + 1
    if Dv > DM:
        break
    dl = Dv * log(2) - Qv * log(3)
    if all(dl < b[2] for b in best):
        best.append((Qv, Dv, dl))
print("%5s %5s %10s %10s %10s %9s %9s %9s %9s" % ("Q", "D", "delta", "log2Dlt", "log2N3", "N3/D", "log2E3", "log2Esyr", "log2N3/D"))
for (Qv, Dv, dl) in best:
    Delta = 2 ** Dv - 3 ** Qv
    n3 = N[Qv][Dv]
    ns = comb(Dv - 1, Qv - 1)
    lD = log2(Delta)
    print("%5d %5d %10.3e %10.2f %10s %9s %9s %9.2f %9s" % (
        Qv, Dv, dl, lD, "%.2f" % log2(n3) if n3 else "-inf", "", "%.2f" % (log2(n3) - lD) if n3 else "-inf",
        log2(ns) - lD, "%.4f" % (log2(n3) / Dv) if n3 else "-"))
print("check N3(41,65) =", N[41][65], " N3(17,27) =", N[17][27], " N3(3,5) =", N[3][5])

# Saddle point: growth exponent per unit D along Q = D / log2(3):
# N(Q,D) ~ exp(D * min_{x,y>0, L(x,y)=1} [ -(Q/D) ln x - ln y ])  (convex large-deviation bound).
alpha = 1 / l23   # Q/D
from fractions import Fraction


def L(x, y):
    return (2 * x ** 3 * y ** 5 + x ** 8 * y ** 13) / (1 - x * y)


def solve_y(x):
    # L(x,y) = 1 has unique y in (0, 1/x) (L increasing in y)
    lo, hi = 0.0, 1 / x
    for _ in range(200):
        m = (lo + hi) / 2
        if m * x >= 1 or L(x, m) > 1:
            hi = m
        else:
            lo = m
    return (lo + hi) / 2


best_val = None
for i in range(1, 4000):
    x = 0.05 + i * 0.001
    y = solve_y(x)
    v = -alpha * log(x) - log(y)
    if best_val is None or v < best_val[0]:
        best_val = (v, x, y)
print("saddle: min over L=1 of -(Q/D)ln x - ln y = %.5f nats/D = %.5f bits per unit D at x=%.4f y=%.4f"
      % (best_val[0], best_val[0] / log(2), best_val[1], best_val[2]))
# Syracuse: binary entropy H(Q/D)
H = -(alpha * log2(alpha) + (1 - alpha) * log2(1 - alpha))
print("Syracuse growth: H(Q/D) = %.5f bits per unit D  -> margin %.4f per 2-adic digit" % (H, H - 1))
print("three-row margin per 2-adic digit: %.4f" % (best_val[0] / log(2) - 1))
