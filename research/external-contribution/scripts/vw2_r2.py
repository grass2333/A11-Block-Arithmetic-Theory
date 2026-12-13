# vw2_r2.py -- Theorem LS: exact swap additivity and the subset-sum covering bound, incl. composite M.
# usage: python3 -B vw2_r2.py           (notes/W_word_side.md, Theorem LS)
# Independent code.  For disjoint adjacent sites i_1<...<i_K (i_{j+1} >= i_j+2, w[i] != w[i+1]):
#   C_{w_S} = C_w - sum_{j in S} u_j X_j,  u_j = 2^{D(w[0,i_j))} 3^{Q(w[i_j+2:])},
#   X_{xy} = J_y h_x - J_x h_y,  h = 2^d - 3^q.
# Covering: if b_j = u_j X_j are units mod M then |{C_{w_S} mod M}| >= min(M, K+1)
# (elementary: A + {0,b} = A with b a unit forces A = Z/M; this is the K-fold Chowla bound).
import sys, os, random
from math import gcd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vw2_common import ROWS, letter, Cw, totals

random.seed(7)
# commutators of the 4-letter alphabet U=(1,1,0), B0,B1,B2
alph = {'U': (1, 1, 0), 'B0': ROWS[0], 'B1': ROWS[1], 'B2': ROWS[2]}


def X(x, y):
    hx = 2 ** x[1] - 3 ** x[0]
    hy = 2 ** y[1] - 3 ** y[0]
    return y[2] * hx - x[2] * hy


for a, b in [('U', 'B0'), ('U', 'B1'), ('U', 'B2'), ('B0', 'B1'), ('B0', 'B2'), ('B1', 'B2')]:
    print("X_{%s,%s} = %d" % (a, b, X(alph[a], alph[b])))
# commutators for general letters (r,t),(r',t'): list the small ones
sm = set()
for r in range(3):
    for t in range(4):
        for r2 in range(3):
            for t2 in range(4):
                x, y = letter(r, t), letter(r2, t2)
                if x != y:
                    sm.add(abs(X(x, y)))
print("some |X| for letters with t<=3 (smallest 12):", sorted(sm)[:12])


def sites(w):
    s = []; i = 0
    while i + 1 < len(w):
        if w[i] != w[i + 1] and X(w[i], w[i + 1]) != 0:
            s.append(i); i += 2
        else:
            i += 1
    return s


def randword(p):
    return [letter(random.choice([0, 0, 1, 1, 2]), 0 if random.random() < 0.6 else random.randint(1, 2))
            for _ in range(p)]


# (A) exact identity
nid = 0
for trial in range(40):
    w = randword(random.randint(5, 80))
    st = sites(w)
    Q, D = totals(w)
    C = Cw(w)
    Dpre = [0]
    for x in w:
        Dpre.append(Dpre[-1] + x[1])
    Qsuf = [0] * (len(w) + 1)
    for i in range(len(w) - 1, -1, -1):
        Qsuf[i] = Qsuf[i + 1] + w[i][0]
    b = {i: 2 ** Dpre[i] * 3 ** Qsuf[i + 2] * X(w[i], w[i + 1]) for i in st}
    for _ in range(50):
        S = [i for i in st if random.random() < 0.5]
        w2 = list(w)
        for i in S:
            w2[i], w2[i + 1] = w2[i + 1], w2[i]
        assert totals(w2) == (Q, D)
        assert Cw(w2) == C - sum(b[i] for i in S)
        nid += 1
print("(A) identity C_{w_S} = C_w - sum u_j X_j verified exactly on %d (word, subset) pairs" % nid)

# (B) covering for divisors M of Delta (prime and COMPOSITE), M <= K'+1 with K' = #unit sites
def small_divisors(n, B):
    return [m for m in range(5, B + 1) if n % m == 0 and gcd(m, 6) == 1]

ntest = 0; ncomp = 0; fails = 0; minstep_viol = 0
tries = 0
while ncomp < 25 and tries < 20000:
    tries += 1
    w = randword(random.randint(60, 400))
    Q, D = totals(w)
    Delta = 2 ** D - 3 ** Q
    if Delta == 0:
        continue
    st = sites(w)
    C = Cw(w)
    Dpre = [0]
    for x in w:
        Dpre.append(Dpre[-1] + x[1])
    Qsuf = [0] * (len(w) + 1)
    for i in range(len(w) - 1, -1, -1):
        Qsuf[i] = Qsuf[i + 1] + w[i][0]
    bs = [2 ** Dpre[i] * 3 ** Qsuf[i + 2] * X(w[i], w[i + 1]) for i in st]
    for M in small_divisors(Delta, len(st) + 1):
        units = [bb % M for bb in bs if gcd(bb, M) == 1]
        K = len(units)
        if M > K + 1:
            continue
        A = {C % M}
        for j, u in enumerate(units):
            A = A | {(a - u) % M for a in A}
            if len(A) < min(M, j + 2):
                minstep_viol += 1
        ntest += 1
        composite = any(M % p == 0 for p in range(5, M) if p * p <= M)
        ncomp += composite
        if 0 not in A:
            fails += 1
            print("FAIL", M, K)
        if composite and ncomp <= 8:
            print("  composite M=%d | Delta (p=%d, Q=%d, D=%d), unit sites K=%d: residues %d/%d, 0 reached: %s"
                  % (M, len(w), Q, D, K, len(A), M, 0 in A))
print("(B) tests: %d (M | Delta, M <= K+1), of which composite M: %d; failures to reach 0: %d; "
      "violations of |A_j| >= min(M, j+1): %d" % (ntest, ncomp, fails, minstep_viol))

# (C) sharpness of the hypothesis: non-unit commutators (e.g. X_{B0,B1} = -5) can fail to cover Z/5.
w = [letter(0, 0), letter(1, 0)] * 20
Q, D = totals(w)
Delta = 2 ** D - 3 ** Q
print("(C) w=(B0 B1)^20: Q=%d D=%d, 5 | Delta: %s; all swap commutators = -5 (non-units mod 5)" % (Q, D, Delta % 5 == 0))
