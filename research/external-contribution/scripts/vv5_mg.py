"""V5 task 3: M_g-pert checks (own code).
Rows a_j in {0,1}; defects t = (w')^g, w' = mechanical (p',T') with gcd(p',T')=1, any phase; row word = p'-periodic word
with s positions flipped.  Checks: |P| <= 2s, longest P-free arc >= floor(p/2s)-1, factor equality at shift p',
J_S != J_S', true psi <= log2 1.5, criterion (exact eps and 36.6 version), exact Delta | W."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv5_lib import *
from math import log, gcd, ceil, floor

rng = random.Random(7)
L15 = log(1.5, 2)
stats = dict(inst=0, crit_exact=0, crit_366=0, integral=0, fail_P=0, fail_arc=0, fail_rep=0, fail_J=0, fail_psi=0,
             crit_but_short=0)
while stats["inst"] < 500:
    g = rng.randint(2, 9); pp = rng.randint(3, 40); Tp = rng.randint(1, pp - 1)
    if gcd(pp, Tp) != 1:
        continue
    p = g * pp; T = g * Tp
    if (2 ** (5 * p + T) <= 3 ** (3 * p + T)):
        continue
    ph = rng.randrange(pp)
    tw = mech(pp, Tp, ph) * g
    per = [rng.randint(0, 1) for _ in range(pp)] * g
    mode = rng.randint(0, 2)
    s = rng.randint(1, max(1, p // 15))
    rows = per[:]
    if mode == 0:
        pos = rng.sample(range(p), s)
    elif mode == 1:
        st = rng.randrange(p); pos = [(st + k) % p for k in range(s)]
    else:
        pos = [(k * p) // s for k in range(s)]   # spread out: worst case for arcs
    for j in pos:
        rows[j] ^= 1
    P = [j for j in range(p) if rows[j] != rows[(j + pp) % p]]
    if not P:
        continue
    stats["inst"] += 1
    w = [row_block(rows[j], tw[j]) for j in range(p)]
    if len(P) > 2 * s:
        stats["fail_P"] += 1
    # longest arc avoiding P (cyclic)
    Ps = sorted(P); arcs = []
    for k in range(len(Ps)):
        a = Ps[k]; b = Ps[(k + 1) % len(Ps)]
        ln = (b - a - 1) % p if len(Ps) > 1 else p - 1
        arcs.append((ln, a + 1))
    ln, st = max(arcs)
    if ln < p // (2 * s) - 1:
        stats["fail_arc"] += 1
    # factor equality at shift pp
    if any(w[(st + k) % p] != w[(st + k + pp) % p] for k in range(ln)):
        stats["fail_rep"] += 1
    # window identity J_S != J_S'
    r1 = w[st % p:] + w[:st % p]; i2 = (st + pp) % p; r2 = w[i2:] + w[:i2]
    S1 = r1[ln:]; S2 = r2[ln:]
    if compose(S1)[2] == compose(S2)[2]:
        stats["fail_J"] += 1
    # true psi
    x = [b[0] * LOG2_3 - b[1] for b in w]; best = 0
    for a0 in range(p):
        acc = 0
        for l in range(p - 1):
            acc += x[(a0 + l) % p]; best = max(best, acc)
    if best > L15 + 1e-9:
        stats["fail_psi"] += 1
    Dl, W, Q, D = Delta_W(w)
    Le = D - log2_int(Dl)
    rhs = log(21 * p / 64, 2) + Le
    crit = 5 * (p // (2 * s) - 1) >= rhs
    if crit:
        stats["crit_exact"] += 1
        if 5 * ln < rhs:
            stats["crit_but_short"] += 1
    if 5 * (p // (2 * s) - 1) >= log(21 * p / 64, 2) + 36.6:
        stats["crit_366"] += 1
    if W % Dl == 0:
        stats["integral"] += 1
print(stats)
# threshold formula: exact condition s <= p / (2 ceil(1+X)) vs C3's p/(2(1+X)), X = (log2(21p/64)+36.6)/5
diff = []
for p in range(20, 200001):
    X = (log(21 * p / 64, 2) + 36.6) / 5
    s_ex = 0
    # largest s with 5(floor(p/2s)-1) >= 5X
    lo = p // (2 * ceil(1 + X))
    s_c3 = floor(p / (2 * (1 + X)))
    s_true = lo
    while 5 * (p // (2 * (s_true + 1)) - 1) >= 5 * X:
        s_true += 1
    if s_c3 > s_true:
        diff.append((p, s_true, s_c3))
print("p in [20,200000]: cases where C3's s <= p/(2(1+X)) exceeds the true max s:", len(diff), diff[:5])
with open(os.path.join(os.makedirs(os.path.join('.work', 'ext7'), exist_ok=True) or os.path.join('.work', 'ext7'), "vv5_mg_out.txt"), "w") as f:
    f.write(repr(stats) + "\n")
    f.write("C3 threshold overshoot cases (p<=2e5): %d, first %s\n" % (len(diff), diff[:5]))
