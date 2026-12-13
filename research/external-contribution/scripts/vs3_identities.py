"""Segments (notes/SEG_segments.md): exact checks of the m-term closed form, Lemma DIV, the depth lemma,
the run bound and the bound (3.1) on genuine integral cycles of J'-variant systems (filters), and the
values xi_x.
usage: python3 -B vs3_identities.py [NRAND [SEED]]      (defaults 400 7)    mpmath
"""
import sys, os, random, itertools, math
from fractions import Fraction as Fr
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vs3_lib import *
from mpmath import mp, mpf, log as mlog, exp as mexp
mp.dps = 60
from vs3_F import Fsplit, iv

NR = int(sys.argv[1]) if len(sys.argv) > 1 else 400
random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 7)


def rand_segs(mmax=10, tmax=12, rmax=8):
    while True:
        m = random.randint(2, mmax)
        segs = []
        for _ in range(m):
            f = random.randrange(3)
            t = 0 if random.random() < 0.5 else random.randint(1, tmax)
            segs.append(((f, t), random.randint(1, rmax)))
        if all(segs[i][0] != segs[(i + 1) % m][0] for i in range(m)):
            return segs


def rand_segs_pos():
    """positive-delta biased: rising letters, few falling with small t."""
    while True:
        m = random.randint(2, 12)
        segs = []
        for _ in range(m):
            f = random.randrange(3)
            t = 0 if random.random() < 0.7 else random.randint(1, 3)
            segs.append(((f, t), random.randint(1, 9)))
        if all(segs[i][0] != segs[(i + 1) % m][0] for i in range(m)):
            D, Q = DQ(expand(segs))
            if 2 ** D > 3 ** Q and any(x[1] > 0 for x, r in segs):
                return segs


def gain_ratio(x, r, rows=ROWS):
    """e^{r g_x} = (b/A)^r as Fraction"""
    A, b, J = letter(x, rows)
    return Fr(b, A) ** r


# ---------------------------------------------------------------- 1. xi facts
def xi_facts():
    vals = {}
    for f in range(3):
        prev = None
        for t in range(0, 201):
            v = xi((f, t))
            assert v.denominator != 1, (f, t)
            if t >= 2:
                assert abs(v) < 1 and v != 0
            if prev is not None and t >= 2:
                assert abs(v) < abs(prev)
            prev = v
            vals[(f, t)] = v
    hi = max(vals.values())
    lo = min(vals.values())
    print('xi: max', hi, float(hi), ' min', lo, float(lo), ' Dmax = max-min =', hi - lo, '=', float(hi - lo),
          ' (= 43253/16495):', hi - lo == Fr(43253, 16495))
    print('t=0 xi:', [str(vals[(f, 0)]) for f in range(3)], ' t=1:', [str(vals[(f, 1)]) for f in range(3)])


# ---------------------------------------------------------------- 2. closed form, depth lemma
def check_identities():
    npos = nneg = 0
    for _ in range(NR):
        segs = rand_segs()
        m = len(segs)
        ys = seg_start_values(segs)
        for c in range(m):
            rhs, Dl = closed_form_rhs(segs, c)
            u = ys[c] - xi(segs[c][0])
            assert u * Dl == rhs, 'closed form'
        D, Q = DQ(expand(segs))
        if 2 ** D <= 3 ** Q:
            nneg += 1
            continue
        npos += 1
        # walk e^{phi_i} at boundaries (Fractions), lifted
        eph = [Fr(1)]
        for x, r in segs:
            eph.append(eph[-1] * gain_ratio(x, r))
        edelta = eph[m]                     # = 2^D/3^Q
        assert edelta == Fr(2 ** D, 3 ** Q)
        c = max(range(m), key=lambda i: eph[i])
        S = sum(abs(xi(segs[l][0]) - xi(segs[(l + 1) % m][0])) for l in range(m))
        for k in range(m):                  # i = c - k in (c-m, c]
            i = c - k
            e_i = eph[i % m] / (edelta if i < 0 else 1)
            eD = eph[c] / e_i                # e^{D_i}
            assert eD >= 1
            u = ys[i % m] - xi(segs[i % m][0])
            assert abs(u) * (1 - 1 / edelta) <= S * eD, 'depth lemma'
    print('closed form verified at all cuts of %d random words (%d with Delta>0 also depth lemma; %d Delta<0)'
          % (NR, npos, nneg))


# ---------------------------------------------------------------- 3. integral J' cycles
stats = {'words': 0, 'v0': 0, 'bound_checked': 0, 'max_ratio': 0.0, 'm1': 0}


def check_integral(segs, rows, label):
    """segs: integral cycle of the rows-system. Check DIV, Cor 2.2, (3.1)."""
    m = len(segs)
    if m == 1:
        stats['m1'] += 1
        return
    stats['words'] += 1
    ys = seg_start_values(segs, rows)
    assert all(y.denominator == 1 for y in ys)
    word = expand(segs)
    D, Q = DQ(word, rows)
    assert 2 ** D > 3 ** Q
    delta = D * mlog(2) - Q * mlog(3)
    Lam = -mlog(1 - mexp(-delta))
    S = sum(abs(xi(segs[l][0], rows) - xi(segs[(l + 1) % m][0], rows)) for l in range(m))
    phi = [mpf(0)]
    for x, r in segs:
        A, b, J = letter(x, rows)
        phi.append(phi[-1] + r * (mlog(b) - mlog(A)))
    c = max(range(m), key=lambda i: phi[i])
    anyzero = False
    for i in range(m):
        x, r = segs[i]
        A, b, J = letter(x, rows)
        h = b - A
        v = h * ys[i].numerator - J
        if v == 0:
            anyzero = True
            stats['v0'] += 1
            continue
        assert v % (b ** r) == 0, 'DIV'
        # lift i into (c-m, c]
        Di = phi[c] - phi[i] if i <= c else phi[c] - phi[i] + delta
        assert r * mlog(b) <= mlog(abs(h)) + mlog(S) + Lam + Di + mpf(10) ** -40, 'Cor 2.2'
    if anyzero:
        return
    n01 = sum(1 for x, r in segs if x[1] == 0 and x[0] < 2)
    n2 = sum(1 for x, r in segs if x == (2, 0))
    nm = m - n01 - n2
    C = iv.mpf(str(mlog(S) + Lam))
    C = iv.mpf([C.a - mpf(10) ** -30, C.b + mpf(10) ** -30])
    F = Fsplit(C, n01, n2, nm)
    p = len(word)
    assert p <= F, ('SEG bound violated', label, segs)
    stats['bound_checked'] += 1
    stats['max_ratio'] = max(stats['max_ratio'], p / float(F))


def jprime_scaled(n, minimal=False, bias=False):
    """J' = Delta_w * J: w becomes an integral cycle."""
    done = 0
    while done < n:
        segs = rand_segs(mmax=8, tmax=6, rmax=5) if not bias else rand_segs_pos()
        D, Q = DQ(expand(segs))
        Dl = 2 ** D - 3 ** Q
        if Dl <= 0:
            continue
        ys0 = seg_start_values(segs)
        k = 1
        y = cycle_start(expand(segs))
        for x in expand(segs):
            k = k * y.denominator // math.gcd(k, y.denominator)
            A, b, J = letter(x)
            y = (A * y + J) / b
        if minimal:
            Dl = k
        rows = tuple((q, d, J * Dl) for q, d, J in ROWS)
        assert is_integral_word(expand(segs), rows)
        check_integral(segs, rows, 'scaled')
        done += 1


def segments_of(word):
    p = len(word)
    if all(x == word[0] for x in word):
        return [(word[0], p)]
    s = 0
    while word[s - 1] == word[s]:
        s += 1
    w = word[s:] + word[:s]
    out = []
    i = 0
    while i < p:
        j = i
        while j < p and w[j] == w[i]:
            j += 1
        out.append((w[i], j - i))
        i = j
    return out


def small_systems():
    letters = [(f, t) for f in range(3) for t in range(4)]
    systems = [(5, 10, 32 * 1631), (5, 5, 1631), (1, 1, 1), (7, 6, 2016), (2, 3, 5), (35, 6, 2016),
               (7, 30, 2016), (7, 6, 1631 * 5), (10, 15, 3262), (11, 13, 17), (25, 50, 8155)]
    random.seed(11)
    for _ in range(40):
        systems.append((random.randint(1, 60), random.randint(1, 60), random.randint(1, 9000)))
    found = 0
    for sysJ in systems:
        rows = tuple((ROWS[f][0], ROWS[f][1], sysJ[f]) for f in range(3))
        seen = set()
        for p in range(1, 5):
            for w in itertools.product(letters, repeat=p):
                w = list(w)
                key = min(tuple(w[i:] + w[:i]) for i in range(p))
                if key in seen:
                    continue
                seen.add(key)
                D, Q = DQ(w, rows)
                if 2 ** D <= 3 ** Q:
                    continue
                if not is_integral_word(w, rows):
                    continue
                found += 1
                check_integral(segments_of(w), rows, sysJ)
    print('small J\' systems: %d integral positive cycles (p <= 4, t <= 3) over %d systems' % (found, len(systems)))


def fixed_point_systems():
    rows = ((3, 5, 5), (3, 5, 10), (8, 13, 32 * 1631))
    for x, y in (((0, 0), 1), ((1, 0), 2), ((2, 0), 32)):
        print("fixed-point system J' = (5, 10, 32*1631): letter", x, 'xi\' =', xi(x, rows), ' integral:', xi(x, rows) == y,
              ' (m = 1: excluded by the hypothesis m >= 2 / v != 0)')


def lemma0_hull(n=2000):
    """Lemma 0: all-rising words (every t = 0) have every cycle value in [6/5, 7/5] (no integer)."""
    bad = 0
    for _ in range(n):
        word = [(random.randrange(3), 0) for _ in range(random.randint(1, 30))]
        y = cycle_start(word)
        for x in word:
            if not (Fr(6, 5) <= y <= Fr(7, 5)):
                bad += 1
            A, b, J = letter(x)
            y = (A * y + J) / b
    print('Lemma 0 (hull [6/5, 7/5]) on %d random all-rising words: violations %d' % (n, bad))


def main():
    xi_facts()
    check_identities()
    jprime_scaled(NR // 4)
    jprime_scaled(NR, minimal=True, bias=True)
    print("J' = Delta_w J (%d words) and J' = k J with k minimal (%d words), cumulative:" % (NR // 4, NR), dict(stats))
    small_systems()
    fixed_point_systems()
    lemma0_hull()
    print('cumulative:', dict(stats))
    print('ALL ASSERTIONS PASSED')


main()

