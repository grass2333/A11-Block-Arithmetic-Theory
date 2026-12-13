"""Pure row 2, sanity filters on genuine integral cycles of J'-variant systems
2^(13+t) y' = 3^(8+t) y + 2^t J'  (random words p <= 7, t <= 3, with J' = 2016 m minimal or J' minimal;
plus mechanical words p = 11, 42, 53, 101 with minimal J').
Checks: normal form (J' = 2016 m, gcd(m,6) = 1), mod-7 dichotomy, CX(a) identity and bound, CX(b) window
distinctness, Kraft count p <= N(n), and the BO-G chain with the actual delta.
(notes/R2_band_row2.md, sections 1-4)
usage: python3 -B vb1_sanity.py        mpmath
"""
import math, random
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 60
random.seed(7)
L = mp.log(mp.mpf(3) / 2)
ln3 = mp.log(3)
r_adm = Fr(1232055, 1000000)       # r^8 - r^7 >= 1 (checked in vb1_bo.py)
s_up = mp.log(mp.mpf(1232055) / 1000000) / ln3

def Nrec(M):
    N = [0] * (M + 1)
    for m in range(1, M + 1):
        N[m] = 1 if m <= 8 else 1 + sum(N[1:m - 7])
    return N
NV = Nrec(3000)

def cycle_points(ts):
    """rational cycle points c_i = y_i / J' (J'=1)."""
    y = Fr(0)
    for t in ts:
        y = (3 ** (8 + t) * y + 2 ** t) / Fr(2 ** (13 + t))
    D = sum(13 + t for t in ts); Q = sum(8 + t for t in ts)
    A = Fr(3 ** Q, 2 ** D)
    y0 = y / (1 - A)
    cs = [y0]
    for t in ts[:-1]:
        cs.append((3 ** (8 + t) * cs[-1] + 2 ** t) / Fr(2 ** (13 + t)))
    return cs, D, Q

def lcm(a, b): return a * b // math.gcd(a, b)

def primitive(ts):
    p = len(ts)
    return not any(p % d == 0 and all(ts[i] == ts[(i + d) % p] for i in range(p)) for d in range(1, p))

def dscF(ts):
    p = len(ts); T = sum(ts); S = 0; d = []
    for j in range(p):
        d.append(Fr(j * T, p) - S); S += ts[j]
    return max(d) - min(d), d

stats = dict(cycles=0, nf_tested=0, nf_fail=0, mod7_tested=0, mod7_fail=0, cxa_fail=0, cxa_id_err=0.0,
             cxb_fail=0, kraft_fail=0, bog_fail=0, loosechain_fail=0, worst_ratio=0.0)

def check_cycle(ts, Jp, ys, D, Q, tag):
    p = len(ts); T = sum(ts)
    stats['cycles'] += 1
    # it is a genuine cycle
    for i in range(p):
        assert 2 ** (13 + ts[i]) * ys[(i + 1) % p] == 3 ** (8 + ts[i]) * ys[i] + 2 ** ts[i] * Jp
    delta = D * mp.log(2) - Q * ln3
    assert delta > 0
    om = mp.mpf(Jp) / 2 ** 13
    Dsc, d = dscF(ts)
    # CX(a) identity and bound
    phi = lambda j: L * mp.mpf(d[j % p].numerator) / d[j % p].denominator + (j % p) * delta / p if False else None
    def phiF(j):  # phi_j = L d_j + j delta/p, j any integer (d periodic, j delta/p not)
        dj = d[j % p]
        return L * mp.mpf(dj.numerator) / dj.denominator + j * delta / p
    M = om * p * mp.e ** (L * mp.mpf(Dsc.numerator) / Dsc.denominator) / (1 - mp.e ** (-delta))
    for x in range(p):
        s = sum(mp.e ** (phiF(x - k) - phiF(x)) for k in range(p))
        val = om / (1 - mp.e ** (-delta)) * s
        stats['cxa_id_err'] = max(stats['cxa_id_err'], float(abs(val - ys[x]) / ys[x]))
        if ys[x] > M * (1 + mp.mpf(10) ** -45): stats['cxa_fail'] += 1
    stats['worst_ratio'] = max(stats['worst_ratio'], float(max(ys) / M))
    # CX(b): n with 3^n > max y; l with 8l + min window T >= n ; distinct windows >= p if primitive
    n = 0
    while 3 ** n <= max(ys): n += 1
    l = 1
    while True:
        mT = min(sum(ts[(x + i) % p] for i in range(l)) for x in range(p))
        if 8 * l + mT >= n: break
        l += 1
    wins = set(tuple(ts[(x + i) % p] for i in range(l)) for x in range(p))
    if primitive(ts) and len(wins) < p: stats['cxb_fail'] += 1
    # residue identity for each window: y_x == J_u 2^{-D_u} mod 3^{Q_u}
    # Kraft: p <= N(n)  (distinct values below 3^n)
    if primitive(ts) and n < len(NV) and p > NV[n]: stats['kraft_fail'] += 1
    # BO-G chain with actual delta: p < r (M*+1)^s  (sharpened) and p < 3^{8s}(M*+1)^s (looser form)
    if primitive(ts):
        if not (p < mp.mpf(1232055) / 1000000 * (M + 1) ** s_up): stats['bog_fail'] += 1
        if not (p < mp.mpf(3) ** (8 * mp.mpf('0.18996')) * (M + 1) ** mp.mpf('0.18996')): stats['loosechain_fail'] += 1

def normal_form_check(ts, m, ys):
    p = len(ts); T = sum(ts)
    stats['nf_tested'] += 1
    xs = []
    for i in range(p):
        q, rem = divmod(ys[i], 9 * 2 ** (ts[i] + 5))
        if rem != 0 or q % 2 == 0 or q % 3 == 0:
            stats['nf_fail'] += 1; return
        xs.append(q)
    for i in range(p):
        if 2 ** (13 + ts[(i + 1) % p]) * xs[(i + 1) % p] != 3 ** (8 + ts[i]) * xs[i] + 7 * m:
            stats['nf_fail'] += 1; return
    # t_i recoverable from y_i: v2(y_i) = t_i + 5
    for i in range(p):
        v = (ys[i] & -ys[i]).bit_length() - 1
        if v != ts[i] + 5: stats['nf_fail'] += 1; return
    if m % 7 != 0:
        stats['mod7_tested'] += 1
        all7 = all(x % 7 == 0 for x in xs); none7 = all(x % 7 != 0 for x in xs)
        if not (all7 or none7): stats['mod7_fail'] += 1
        if T % 6 != 0 and not all7: stats['mod7_fail'] += 1
        D = sum(13 + t for t in ts); Q = D - 5 * p
        if none7 and (2 ** D - 3 ** Q) % 7 != 0: stats['mod7_fail'] += 1
        if ((2 ** D - 3 ** Q) % 7 == 0) != (T % 6 == 0): stats['mod7_fail'] += 1

examples = []
tries = 0
while stats['cycles'] < 400 and tries < 20000:
    tries += 1
    p = random.randint(1, 7)
    ts = [random.choice([0, 0, 1, 1, 2, 3]) for _ in range(p)]
    D = sum(13 + t for t in ts); Q = D - 5 * p
    if 2 ** D <= 3 ** Q: continue
    cs, D, Q = cycle_points(ts)
    # J' = 2016 m minimal
    m = 1
    for c in cs: m = lcm(m, (2016 * c).denominator)
    ys = [int(2016 * m * c) for c in cs]
    check_cycle(ts, 2016 * m, ys, D, Q, 'J=2016m')
    if math.gcd(m, 6) == 1:
        normal_form_check(ts, m, ys)
    if len(examples) < 6 and math.gcd(m, 6) == 1:
        examples.append((ts, 2016 * m, max(ys)))
    # smallest J' overall (any J')
    Jmin = 1
    for c in cs: Jmin = lcm(Jmin, c.denominator)
    ysm = [int(Jmin * c) for c in cs]
    check_cycle(ts, Jmin, ysm, D, Q, 'Jmin')

# a few long low-discrepancy (mechanical / band) words, smallest J'
ETA = float((13 * mp.log(2) - 8 * ln3) / L)
for p in (11, 42, 53, 101):
    T = math.floor(ETA * p)
    ts = [((j + 1) * T) // p - (j * T) // p for j in range(p)]
    cs, D, Q = cycle_points(ts)
    Jmin = 1
    for c in cs: Jmin = lcm(Jmin, c.denominator)
    ys = [int(Jmin * c) for c in cs]
    check_cycle(ts, Jmin, ys, D, Q, 'mech')
    examples.append(("mechanical p=%d T=%d" % (p, T), "J' ~ 2^%.1f" % math.log2(Jmin), "max y ~ 2^%.1f" % math.log2(max(ys))))

print("stats:", stats)
print("examples (word, J', max y):")
for e in examples: print("  ", e)
