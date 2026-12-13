# V2: independent tests of Lemmas C1, C2, C3 and Theorem CNT (B2 step 5).
# Exact Fractions for cycles; mpmath (60 digits) only for the irrational bound Y*.
import random, sys
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 60

ROWS = {0: (27, 32, 7), 1: (27, 32, 6), 2: (6561, 8192, 2016)}

def v2(x):
    x = Fr(x)
    n, d = x.numerator, x.denominator
    if n == 0:
        return 10**9
    a = 0
    while n % 2 == 0:
        n //= 2; a += 1
    while d % 2 == 0:
        d //= 2; a -= 1
    return a

def cycle(letters, A, b, Js):
    # letters: list of (row, t); Js: dict row->J.  returns rational cycle y_0..y_{p-1}
    al, be = Fr(1), Fr(0)          # y_k = al*y_0 + be
    for (r, t) in letters:
        al = al * A * 3**t / (b * 2**t)
        be = (be * A * 3**t + Js[r] * 2**t) / Fr(b * 2**t)
    y0 = be / (1 - al)
    ys = [y0]
    for (r, t) in letters[:-1]:
        ys.append((ys[-1] * A * 3**t + Js[r] * 2**t) / Fr(b * 2**t))
    # closure check
    r, t = letters[-1]
    assert (ys[-1] * A * 3**t + Js[r] * 2**t) / Fr(b * 2**t) == y0
    return ys

def is_primitive(w):
    p = len(w)
    for d in range(1, p):
        if p % d == 0 and all(w[i] == w[(i + d) % p] for i in range(p)):
            return False
    return True

def odd_part_mod(x, v, m):
    # x 2-adic with v2(x)=v ; return (x/2^v) mod m (m power of 2)
    x = Fr(x) / Fr(2)**v
    return (x.numerator * pow(x.denominator, -1, m)) % m

def Dt(ts):
    p = len(ts); T = sum(ts)
    S = [0]
    for t in ts: S.append(S[-1] + t)
    d = [Fr(j * T, p) - S[j] for j in range(p)]
    return max(d) - min(d), d

def ystar(ts, A, b, Jmax):
    p = len(ts); T = sum(ts)
    D, _ = Dt(ts)
    lam = mp.mpf(b) / A; mu = mp.mpf(3) / 2
    delta = p * mp.log(lam) - T * mp.log(mu)
    return (mp.mpf(Jmax) / A) * mu**(mp.mpf(D.numerator) / D.denominator - mp.mpf(T) / p) / (mp.exp(delta / p) - 1), delta, D

def rand_word(mode, rng):
    # returns letters list, A, b, Js
    if mode in (0, 1, 2):
        A, b, J = ROWS[mode]
        Js = {mode: J}
        lam = b / A
        eta = __import__('math').log(lam) / __import__('math').log(1.5)
        while True:
            p = rng.randint(1, 24)
            tmax = rng.choice([1, 1, 2, 3])
            ts = [rng.randint(0, tmax) if rng.random() < 0.6 else 0 for _ in range(p)]
            T = sum(ts)
            if b**p * 2**T > A**p * 3**T:
                return [(mode, t) for t in ts], A, b, Js
    else:  # mixed rows {0,1}
        A, b = 27, 32
        Js = {0: 7, 1: 6}
        while True:
            p = rng.randint(1, 24)
            tmax = rng.choice([1, 1, 2, 3])
            ts = [rng.randint(0, tmax) if rng.random() < 0.6 else 0 for _ in range(p)]
            rs = [rng.randint(0, 1) for _ in range(p)]
            T = sum(ts)
            if b**p * 2**T > A**p * 3**T:
                return list(zip(rs, ts)), A, b, Js

def main(N, seed):
    rng = random.Random(seed)
    stats = dict(words=0, prim=0, pos=0, c1fail=0, c1mixres=0, distinct_fail=0,
                 c3id_fail=0, c3bound_fail=0, c2_2adic_fail=0, c2_pairs=0,
                 art_words=0, art_nonint=0, art_cong_fail=0, art_cnt_fail=0, art_cntY_fail=0, art_cases=0,
                 mixres_seen=set())
    maxratio = mp.mpf(0)
    for it in range(N):
        mode = rng.choice([0, 1, 2, 'm', 'm'])
        letters, A, b, Js = rand_word(mode, rng)
        p = len(letters)
        ts = [t for (_, t) in letters]
        T = sum(ts)
        Delta = b**p * 2**T - A**p * 3**T
        ys = cycle(letters, A, b, Js)
        stats['words'] += 1
        # ---- C1 on rational (2-adic) cycle
        for i, (r, t) in enumerate(letters):
            stats['pos'] += 1
            y = ys[i]
            v = v2(y)
            if mode != 'm':
                if t != v - v2(Js[r]):
                    stats['c1fail'] += 1
            else:
                if v == 0:
                    rec = (0, 0)
                else:
                    z = odd_part_mod(y, v, 32)
                    s32 = (27 * 3**v * z) % 32
                    s16 = s32 % 16
                    c0 = (s32 == (-7) % 32)
                    c1 = (s16 == 7)
                    stats['mixres_seen'].add((r, s16))
                    if c0 and c1:
                        stats['c1mixres'] += 1
                    rec = (0, v) if c0 else ((1, v - 1) if c1 else None)
                if rec != (r, t):
                    stats['c1fail'] += 1
        prim = is_primitive(letters)
        if prim:
            stats['prim'] += 1
            if len(set(ys)) != p:
                stats['distinct_fail'] += 1
        # ---- C3 exact identity and bound
        lam = Fr(b, A); mu = Fr(3, 2)
        S = [0]
        for t in ts + ts: S.append(S[-1] + t)
        ed1 = lam**p / mu**T - 1   # e^delta - 1
        Jmax = max(Js.values())
        Ys, delta, D = ystar(ts, A, b, Jmax)
        for c in range(p):
            rhs = sum(Fr(Js[letters[(c + i) % p][0]], A) * lam**i / mu**(S[c + i + 1] - S[c]) for i in range(p))
            if ys[c] * ed1 != rhs:
                stats['c3id_fail'] += 1
            yc = mp.mpf(ys[c].numerator) / ys[c].denominator
            if yc > Ys * (1 + mp.mpf(10)**-40):
                stats['c3bound_fail'] += 1
            maxratio = max(maxratio, yc / Ys)
            Dm = mp.mpf(D.numerator) / D.denominator
            if yc > (mp.mpf(Jmax) / A) * mp.mpf(1.5)**Dm * p / delta * (1 + mp.mpf(10)**-40):
                stats['c3bound_fail'] += 1
        # ---- C2 2-adically on rational cycles (X_u is a power of 2)
        for L in range(1, min(p, 6) + 1):
            occ = {}
            for c in range(p):
                u = tuple(letters[(c + k) % p] for k in range(L))
                occ.setdefault(u, []).append(c)
            for u, cs in occ.items():
                Xu_v2 = L * (b.bit_length() - 1) + sum(t for (_, t) in u)
                for i1 in range(len(cs)):
                    for i2 in range(i1 + 1, len(cs)):
                        stats['c2_pairs'] += 1
                        if v2(ys[cs[i1]] - ys[cs[i2]]) < Xu_v2:
                            stats['c2_2adic_fail'] += 1
        # ---- artificial INTEGRAL system: J -> J*Delta
        if prim:
            Js2 = {r: J * Delta for r, J in Js.items()}
            ya = cycle(letters, A, b, Js2)
            stats['art_words'] += 1
            if any(y.denominator != 1 or y <= 0 for y in ya):
                stats['art_nonint'] += 1
                continue
            ya = [int(y) for y in ya]
            if len(set(ya)) != p:
                stats['distinct_fail'] += 1
            ymax = max(ya)
            YsA = Ys * Delta
            for L in range(1, min(p, 8) + 1):
                stats['art_cases'] += 1
                occ = {}
                for c in range(p):
                    u = tuple(letters[(c + k) % p] for k in range(L))
                    occ.setdefault(u, []).append(c)
                tot_y = 0; tot_Y = 0
                for u, cs in occ.items():
                    Xu = b**L * 2**sum(t for (_, t) in u)
                    if any((ya[c] - ya[cs[0]]) % Xu for c in cs):
                        stats['art_cong_fail'] += 1
                    tot_y += (ymax - 1) // Xu + 1
                    tot_Y += int(mp.floor((YsA - 1) / Xu)) + 1
                if p > tot_y:
                    stats['art_cnt_fail'] += 1
                if p > tot_Y:
                    stats['art_cntY_fail'] += 1
    stats['maxratio_y_over_Ystar'] = mp.nstr(maxratio, 8)
    stats['mixres_seen'] = sorted(stats['mixres_seen'])
    for k, v in stats.items():
        print(k, v)

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
