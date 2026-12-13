# V2: Theorem H (B2 step 7): thresholds, Theorem 3(ii), and the intermediate inequalities on random words.
import sys, random, math
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50

ROWS = {0: (27, 32, 7, 7), 1: (27, 32, 6, 1), 2: (6561, 8192, 2016, 7)}   # A, b, J, j

def consts(row):
    A, b, J, j = ROWS[row]
    mu = mp.mpf(3) / 2; lam = mp.mpf(b) / A
    m = int(mp.floor(mp.log(mu) / mp.log(lam))) + 1
    e = 1 / (1 + mp.log(mp.mpf(2) * b / 3, 2))
    K = 2 * mu**e / (1 - mu**(e - 1))
    c = (mp.mpf(2) * b / 3) * (mp.mpf(J) / A)
    Am = mp.mpf(A)**m / j
    return dict(A=A, b=b, J=J, j=j, m=m, e=e, K=K, c=c, Am=Am, mu=mu, lam=lam,
                eta=mp.log(lam) / mp.log(mu))

def threshold(row):
    C = consts(row)
    # 9 + K (c p/log mu)^e < (A^m/j)(1 - 1/mu)  <=>  p < p*
    rhs = C['Am'] * (1 - 1 / C['mu'])
    ps = mp.log(C['mu']) / C['c'] * ((rhs - 9) / C['K'])**(1 / C['e'])
    return C, ps

def H_holds(C, p, delta):
    return 9 + C['K'] * (C['c'] * p / delta)**C['e'] < C['Am'] * (1 - mp.exp(-delta))

def occupation_algebra(row, trials=20000, seed=3):
    # check  Y (3/(2b))^L + 2^L < 2 Z^e  with Z=(2b/3)Y, L=floor(log Z/log(4b/3)), for Z >= 1
    C = consts(row); b = C['b']; beta = mp.mpf(2) * b / 3
    rng = random.Random(seed); bad = 0; worst = 0
    for _ in range(trials):
        Z = mp.power(10, rng.uniform(0, 60))
        L = int(mp.floor(mp.log(Z) / mp.log(2 * beta)))
        Y = Z / beta
        val = Y * beta**(-L) + 2**L
        r = val / (2 * Z**C['e'])
        worst = max(worst, r)
        if r >= 1: bad += 1
    return bad, worst

def word_tests(N, seed):
    rng = random.Random(seed)
    st = dict(words=0, notdefect=0, rm_fail=0, ident_fail=0, Fint_fail=0, sigma_fail=0, yh_fail=0,
              occ_cnt_fail=0, occ_fail=0, art=0, art_ineq_fail=0)
    for _ in range(N):
        row = rng.choice([0, 1, 2])
        A, b, J, j = ROWS[row]
        C = consts(row)
        lam = Fr(b, A); mu = Fr(3, 2)
        while True:
            p = rng.randint(3, 40)
            dens = rng.uniform(0.05, float(C['eta']))
            ts = [1 if rng.random() < dens else 0 for _ in range(p)]
            T = sum(ts)
            if T >= 1 and b**p * 2**T > A**p * 3**T:
                break
        Delta = b**p * 2**T - A**p * 3**T
        st['words'] += 1
        S = [0]
        for t in ts + ts + ts: S.append(S[-1] + t)
        d = [Fr(x * T, p) - S[x] for x in range(p)]
        dmax = max(d)
        c1 = d.index(dmax)
        if ts[c1] != 1: st['notdefect'] += 1
        # zero run before c1
        r = 0
        while ts[(c1 - 1 - r) % p] == 0: r += 1
        if r + 1 < C['m']: st['rm_fail'] += 1
        # rational cycle
        X, Y, Cc = 1, 1, 0
        for t in ts:
            Cc = A * 3**t * Cc + J * 2**t * X; X = b * 2**t * X; Y = A * 3**t * Y
        y0 = Fr(Cc, X - Y)
        ys = [y0]
        for t in ts[:-1]:
            ys.append((ys[-1] * A * 3**t + J * 2**t) / Fr(b * 2**t))
        ed = lam**p / mu**T
        # exact identity (h y_c - J)(e^delta - 1) = J Sigma_c at every defect c; F_c integer
        h = b - A
        for cc in range(p):
            if ts[cc] == 0: continue
            Sig = sum(lam**(x - cc) / mu**(S[x] - S[cc]) * (1 - 1 / mu**ts[x % p])
                      for x in range(cc, cc + p) if ts[x % p] > 0)
            if (h * ys[cc] - J) * (ed - 1) != J * Sig: st['ident_fail'] += 1
            rc = 0
            while ts[(cc - 1 - rc) % p] == 0: rc += 1
            Fc = Fr(A)**(p - 1 - rc) * 3**T * Sig
            if Fc.denominator != 1 or Fc <= 0: st['Fint_fail'] += 1
            if cc == c1:
                Sig1 = Sig
        # Sigma_c1 <= e^delta sum_k |P_{k+1}| mu^-k
        dl = mp.log(mp.mpf(b) / A) * p - T * mp.log(mp.mpf(1.5))
        P = lambda hh: sum(1 for x in range(p) if d[x] >= dmax - hh)
        bound = mp.exp(dl) * sum(P(k + 1) * mp.mpf(1.5)**(-k) for k in range(0, int(dmax - min(d)) + 3))
        if mp.mpf(Sig1.numerator) / Sig1.denominator > bound * (1 + mp.mpf(10)**-30): st['sigma_fail'] += 1
        # y_c <= Y_h on P_h (rational cycle), for h = 0.5,1,2,...
        for hh in [Fr(1, 2), 1, 2, 3]:
            Yh = (mp.mpf(J) / A) * mp.mpf(1.5)**(mp.mpf(hh.numerator if isinstance(hh, Fr) else hh) /
                  (hh.denominator if isinstance(hh, Fr) else 1) - mp.mpf(T) / p) / (mp.exp(dl / p) - 1)
            for x in range(p):
                if d[x] >= dmax - hh:
                    if mp.mpf(ys[x].numerator) / ys[x].denominator > Yh * (1 + mp.mpf(10)**-30):
                        st['yh_fail'] += 1
        # artificial integral system J -> J*Delta (primitive words only): occupation counting and lemma
        if math.gcd(p, T) == 1:
            st['art'] += 1
            ya = [int(y * Delta) for y in ys]
            assert all(Fr(y * Delta).denominator == 1 for y in ys)
            for hh in [1, 2, 3]:
                Ph = [x for x in range(p) if d[x] >= dmax - hh]
                Yh = Delta * (mp.mpf(J) / A) * mp.mpf(1.5)**(hh - mp.mpf(T) / p) / (mp.exp(dl / p) - 1)
                for L in range(1, 6):
                    cls = {}
                    for x in Ph:
                        u = tuple(ts[(x + k) % p] for k in range(L))
                        cls.setdefault(u, []).append(x)
                    tot = sum(int(mp.floor((Yh - 1) / (b**L * 2**sum(u)))) + 1 for u in cls)
                    if len(Ph) > tot: st['occ_cnt_fail'] += 1
                Z = (mp.mpf(2) * b / 3) * Yh
                if len(Ph) > max(3, 2 * Z**C['e']): st['occ_fail'] += 1
    return st

def tmax_scan(row, pmax):
    C = consts(row)
    eta = C['eta']; ok = 0; tot = 0; fails = []
    for p in range(10, pmax + 1):
        Tm = int(mp.floor(eta * p))
        delta = (eta * p - Tm) * mp.log(C['mu'])
        tot += 1
        if H_holds(C, p, delta): ok += 1
        elif len(fails) < 8: fails.append(p)
    return ok, tot, fails

if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'thr':
        for row in (0, 1, 2):
            C, ps = threshold(row)
            print('row', row, 'm', C['m'], 'e', mp.nstr(C['e'], 6), 'K', mp.nstr(C['K'], 6), 'c', mp.nstr(C['c'], 6),
                  'A^m/j', mp.nstr(C['Am'], 8), 'threshold p* =', mp.nstr(ps, 6),
                  ' check H(p*-1, log mu):', H_holds(C, ps * (1 - mp.mpf(10)**-12), mp.log(C['mu'])),
                  ' H(p*+1):', H_holds(C, ps * (1 + mp.mpf(10)**-12), mp.log(C['mu'])))
            print('   theta: log mu/log lambda =', mp.nstr(mp.log(C['mu']) / mp.log(C['lam']), 8))
            print('   occupation algebra (Z in [1,1e60]): bad, max ratio =', occupation_algebra(row))
    elif what == 'words':
        print(word_tests(int(sys.argv[2]), int(sys.argv[3])))
    elif what == 'tmax':
        for row in (0, 1, 2):
            print('row', row, 'T=Tmax, 10<=p<=%s: H holds for' % sys.argv[2], tmax_scan(row, int(sys.argv[2])))
