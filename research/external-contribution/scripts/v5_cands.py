"""V5: independent complete search for words (row, p, T, k) on which the size method fails at EVERY cut
(needed for A's K=26 (row 0, p=74) and K=68 (row 1, p=284) claims).

Necessary conditions used (all proved in the report, re-derived in REPORT_V):
  c_1 = a defect maximising the drift-corrected walk; going backwards c_1, c_2, ..., c_k:
  H_1 = 0, H_(i+1) = H_i + (r_i + 1) log(lambda) - t_(i+1) log(mu) >= 0 (r_i = zero run just before c_i);
  S := sum_l e^(-H_l) w_l,  w = 1 - (2/3)^t;  failure at c_i => S >= need_i := A^(r_i+1)(1-e^-delta) e^(-H_i)/j.
  Upper bound for S along the search: S_known + kbal(remaining mass, remaining defects) (non-increasing).
  Capacity: greedy dominating recursion with that bound must absorb the remaining zeros.
Floats with PERMISSIVE margin EPS (the candidate set is a superset); every candidate is then checked
EXACTLY (F_c by its definition, and integrality Delta | W by direct cycle computation).
usage: python -I v5_cands.py ROW p kmin kmax [T]
"""
import sys, math, time
from fractions import Fraction as Fr

ROWS = {0: (27, 32, 7, 7, 5), 1: (27, 32, 6, 1, 5), 2: (6561, 8192, 2016, 7, 13)}  # A b J j lb
EPS = 1e-9
sys.setrecursionlimit(10000)


def kbal(m, c):
    if c == 0:
        return 0.0 if m == 0 else None
    if m < c:
        return None
    q, r = divmod(m, c)
    return (c - r) * (1 - (2 / 3) ** q) + r * (1 - (2 / 3) ** (q + 1))


def exact_F(word, c, A, b):
    """F_c (extension6 F for the cut at defect c): rotate to start at c, drop the trailing zero run r_c,
    F = sum_{i<s} (3^t_i - 2^t_i) b^i A^(s-1-i) 2^P_i 3^(T-P_i-t_i)."""
    p = len(word)
    w = word[c:] + word[:c]
    T = sum(w)
    r = 0
    while w[p - 1 - r] == 0:
        r += 1
    s = p - r
    F, P = 0, 0
    for i in range(s):
        t = w[i]
        if t:
            F += (3 ** t - 2 ** t) * b ** i * A ** (s - 1 - i) * 2 ** P * 3 ** (T - P - t)
        P += t
    return F


def W_of(word, A, b, J):
    """Delta * y_0 = W for the cycle y_(i+1) = (A_i y_i + J_i)/b_i."""
    num, a1n, den = 0, 1, 1  # y_i = (a1n * y0 + num)/den
    for t in word:
        Ai, bi, Ji = A * 3 ** t, b * 2 ** t, J * 2 ** t
        num = Ai * num + Ji * den
        a1n *= Ai
        den *= bi
    # y0 = (a1n y0 + num)/den  => y0 (den - a1n) = num
    return den - a1n, num


def search(row, p, k, T):
    A, b, J, j, lb = ROWS[row]
    D = (b ** p) * 2 ** T - A ** p * 3 ** T
    assert D > 0
    N0 = lb * p + T
    sh = max(D.bit_length() - 64, 0)
    log_om = math.log(D >> sh) + (sh - N0) * math.log(2)  # log(1 - e^-delta)
    Ll, Lm, LA = math.log(b / A), math.log(1.5), math.log(A)
    gam = Lm - Ll
    lom = log_om - math.log(j)  # log need = (r+1) LA - H + lom

    def rmax(H, Sup):
        if Sup <= 0:
            return -1
        return math.floor((math.log(Sup) - lom + H) / LA + EPS) - 1

    out = []
    nodes = [0]
    rs, ts = [], []

    def dfs(i, H, zleft, mleft, Sk, lnmax):
        nodes[0] += 1
        kb = kbal(mleft, k - i + 1)
        if kb is None:
            return
        Sup = Sk + kb
        if lnmax > math.log(Sup) + EPS:
            return
        rm = min(rmax(H, Sup), zleft)
        if rm < 0:
            return
        if i == k:
            r = zleft
            ln = (r + 1) * LA - H + lom
            if mleft >= 1 and Sk + (1 - (2 / 3) ** mleft) >= math.exp(max(lnmax, ln)) * (1 - EPS):
                out.append((list(rs) + [r], list(ts), mleft))
            return
        # capacity (greedy dominating sequence from H, with the same Sup)
        Hc, G = H, 0
        for l in range(i, k + 1):
            r2 = rmax(Hc, Sup)
            if r2 < 0:
                return
            G += r2
            if G >= zleft:
                break
            Hc = Hc + r2 * Ll - gam + EPS
            if l < k and Hc < -EPS:
                return
            Hc = max(Hc, 0.0)
        if G < zleft:
            return
        tmax = mleft - (k - i)  # leave >= 1 for t_(i+2..k) and t_1
        for r in range(rm, -1, -1):
            ln = max(lnmax, (r + 1) * LA - H + lom)
            Hb = H + (r + 1) * Ll
            for t in range(1, tmax + 1):
                Hn = Hb - t * Lm
                if Hn < -EPS:
                    break
                Hn = max(Hn, 0.0)
                rs.append(r); ts.append(t)
                dfs(i + 1, Hn, zleft - r, mleft - t, Sk + math.exp(-Hn) * (1 - (2 / 3) ** t), ln)
                rs.pop(); ts.pop()

    dfs(1, 0.0, p - k, T, 0.0, -1e300)
    words = set()
    for rl, tl, t1 in out:
        tt = [t1] + tl
        rev = []
        for i in range(k):
            rev.append(tt[i])
            rev += [0] * rl[i]
        w = rev[::-1]
        assert len(w) == p and sum(w) == T and sum(1 for x in w if x) == k
        words.add(min(tuple(w[c:] + w[:c]) for c in range(p)))
    allfail, integral = 0, 0
    for w in words:
        w = list(w)
        Dw, W = W_of(w, A, b, J)
        assert Dw == D
        if W % D == 0:
            integral += 1
            print("INTEGRAL", row, w)
        if all(j * exact_F(w, c, A, b) >= D for c in range(p) if w[c]):
            allfail += 1
    return len(words), allfail, integral, nodes[0]


def main():
    row, p, kmin, kmax = map(int, sys.argv[1:5])
    A, b, J, j, lb = ROWS[row]
    if len(sys.argv) > 5:
        T = int(sys.argv[5])
    else:
        T = 0
        while b ** p * 2 ** (T + 1) > A ** p * 3 ** (T + 1):
            T += 1
    for k in range(kmin, min(kmax, T) + 1):
        t0 = time.time()
        nc, af, ig, nodes = search(row, p, k, T)
        print("row %d p %d T %d k %d: distinct candidates %d, all-fail (exact) %d, integral %d, nodes %d, %.1fs"
              % (row, p, T, k, nc, af, ig, nodes, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
