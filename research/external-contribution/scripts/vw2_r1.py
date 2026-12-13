# vw2_r1.py -- R1: one-variable form and number-field restatement, exact checks;
# usage: python3 -B vw2_r1.py           (notes/W_word_side.md, R1)
# heuristic norm size measured exactly on random words.
import sys, os, random
from math import gcd, log, log2
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vw2_common import ROWS, letter, Cw, egcd, totals

random.seed(20261213)
V2 = [0, 1, 5]   # v2(7), v2(6), v2(2016)
V3 = [0, 1, 2]
JJ = [7, 1, 7]   # 6-free parts
for r in range(3):
    assert ROWS[r][2] == JJ[r] * 2 ** V2[r] * 3 ** V3[r]


def randword(p):
    w = []
    for _ in range(p):
        r = random.choice([0, 0, 1, 1, 2])
        t = 0 if random.random() < 0.6 else random.randint(1, 3)
        w.append((r, t))
    return w


nchk = 0; nskip = 0
for trial in range(3000):
    p = random.randint(1, 40)
    rw = randword(p)
    w = [letter(r, t) for r, t in rw]
    Q, D = totals(w)
    Delta = 2 ** D - 3 ** Q
    if gcd(Q, D) != 1 or abs(Delta) <= 1:
        nskip += 1
        continue
    M = abs(Delta)
    g, x, y = egcd(Q, D)
    assert g == 1 and x * Q + y * D == 1
    T = pow(2, x, M) * pow(3, y, M) % M
    assert pow(T, Q, M) == 2 % M and pow(T, D, M) == 3 % M
    # exponents e_k = Q (D_<k + t_k + v2 J_r) + D (Q_>k + v3 J_r)
    Dp = 0; Qp = 0; es = []; S = 0
    for (r, t), (q, d, J) in zip(rw, w):
        Qp += q
        e = Q * (Dp + t + V2[r]) + D * (Q - Qp + V3[r])
        es.append(e)
        S += JJ[r] * pow(T, e, M)
        # normalised form: e = DQ + lambda_k + Q t_k + c_r, lambda_k = Q D_<k - D Q_<=k, c_r = Q v2 + D v3
        lam = Q * Dp - D * Qp
        assert e == D * Q + lam + Q * t + Q * V2[r] + D * V3[r]
        Dp += d
    assert (S - Cw(w)) % M == 0
    assert len(set(es)) == len(es)
    nchk += 1
print("R1 one-variable form: %d random words checked exactly (skipped %d with gcd(Q,D)>1 or |Delta|<=1)" % (nchk, nskip))
print("   note: the normalised exponent needs the extra term Q*t_k: e_k = DQ + lambda_k + Q t_k + c_r")


# Exact resultant Res(X^Q - 2, X^D - 3) = prod_{alpha^Q=2} (alpha^D - 3) = N(theta^D - 3)
def norm_poly(coeffs, Q):
    """N_{Q(theta)/Q}(sum c_i theta^i), theta^Q = 2: determinant of multiplication matrix (exact, Bareiss)."""
    # reduce coefficients to degree < Q
    red = [0] * Q
    for i, c in enumerate(coeffs):
        if c:
            red[i % Q] += c * 2 ** (i // Q)
    # matrix of multiplication by a = sum red_i theta^i on basis theta^j
    Mx = [[0] * Q for _ in range(Q)]
    for j in range(Q):
        for i in range(Q):
            k = i + j
            if k < Q:
                Mx[k][j] += red[i]
            else:
                Mx[k - Q][j] += 2 * red[i]
    # Bareiss
    n = Q; A = [row[:] for row in Mx]; sign = 1; prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    sw = i; break
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


for (Q, D) in [(3, 5), (5, 8), (7, 11), (12, 19), (17, 27), (29, 46), (41, 65)]:
    coeffs = [0] * (D + 1); coeffs[D] = 1; coeffs[0] = -3
    Nm = norm_poly(coeffs, Q)
    print("N(theta^D - 3) for (Q,D)=(%d,%d): %d ; 2^D-3^Q = %d ; equal up to sign: %s" %
          (Q, D, Nm, 2 ** D - 3 ** Q, abs(Nm) == abs(2 ** D - 3 ** Q)))


# Heuristic norm comparison: exact N(F_w(theta)) for random three-row words at a fixed (Q,D);
# F_w normalised by the unit theta^{-min e} (theta is a unit of Z[1/6][theta]) and its 6-part removed.
def six_free(n):
    n = abs(n)
    while n % 2 == 0: n //= 2
    while n % 3 == 0: n //= 3
    return n


def words_with_totals(Q, D, tries=200000):
    out = []
    for _ in range(tries):
        w = []; q = 0; d = 0
        while q < Q and d < D:
            r = random.choice([0, 0, 1, 1, 2])
            t = 0 if random.random() < 0.7 else random.randint(1, 2)
            w.append((r, t)); q += ROWS[r][0] + t; d += ROWS[r][1] + t
        if q == Q and d == D:
            out.append(w)
            if len(out) >= 6:
                break
    return out


print("heuristic norm sizes (exact norms):  log2 |N(F_w)| (6-free part) vs log2 Delta; (Q/2)log2 p")
for (Q, D) in [(17, 27), (41, 65), (94, 149)]:
    Delta = 2 ** D - 3 ** Q
    for rw in words_with_totals(Q, D):
        w = [letter(r, t) for r, t in rw]
        Dp = 0; Qp = 0; es = []
        for (r, t), (q, d, J) in zip(rw, w):
            Qp += q
            es.append((Q * (Dp + t + V2[r]) + D * (Q - Qp + V3[r]), JJ[r]))
            Dp += d
        e0 = min(e for e, _ in es)
        coeffs = [0] * (max(e for e, _ in es) - e0 + 1)
        for e, j in es:
            coeffs[e - e0] += j
        Nm = norm_poly(coeffs, Q)
        nf = six_free(Nm)
        C = Cw(w)
        print("  (Q,D)=(%d,%d) p=%2d: log2|N|=%.1f  log2(6-free N)=%.1f  log2 Delta=%.1f  (Q/2)log2 p=%.1f  Delta|N: %s  Delta|C_w: %s"
              % (Q, D, len(rw), log2(abs(Nm)), log2(nf) if nf > 0 else float('-inf'), log2(Delta),
                 Q / 2 * log2(len(rw)), Nm % Delta == 0, C % Delta == 0))
