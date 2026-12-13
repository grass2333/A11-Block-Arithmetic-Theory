"""vv8_loc.py -- V8 exact random tests of C5 sec. 1 (LOC, MIN, PROP, window identity, J_S bound, 2-adic step,
Knight-pair rotations).  Own code: blocks from the paper's H recursion; all comparisons exact (Fractions/ints).
Exponentials 2^{lambda(F)} represented exactly as Fraction(3^{Q_F}, 2^{D_F})."""
import random
from fractions import Fraction as Fr

def block(l, ks):
    H = 0; s = 0
    for k in ks:
        H = 3 * H + (2 ** (k - 1) - 1) * 2 ** s; s += k
    r = len(ks)
    return (l + r, l + s, 2 ** (l - 1) * H)   # (Q, D, J):  2^D y' = 3^Q y + J

def comp(word):
    Q = D = J = 0
    for (q, d, j) in word:   # J_{XY} = 3^{Q_Y} J_X + 2^{D_X} J_Y
        J = 3 ** q * J + 2 ** D * j; Q += q; D += d
    return Q, D, J

def r_of(F):
    Q = sum(t[0] for t in F); D = sum(t[1] for t in F)
    return Fr(3 ** Q, 2 ** D)

def v2(n):
    n = abs(n); c = 0
    while n % 2 == 0: n //= 2; c += 1
    return c

def christoffel(a, b):
    # lower Christoffel word with a letters 0 (Y) and b letters 1 (Z), gcd(a,b)=1
    n = a + b; return [((i + 1) * b) // n - (i * b) // n for i in range(n)]

def main():
    rng = random.Random(8888)
    stats = dict(words=0, loc=0, min=0, prop=0, win=0, jb=0, v2=0, blk=0, knight=0, knightpairs=0, ratio=10 ** 9)
    for trial in range(1500):
        mode = rng.random()
        alph = []
        for _ in range(rng.randint(2, 5)):
            l = rng.randint(1, 7); ks = tuple(rng.randint(2, 6) for _ in range(rng.randint(1, 3)))
            alph.append(block(l, ks))
        if rng.random() < 0.5: alph.append(block(rng.randint(4, 12), (2,)))   # strongly expanding
        alph.append(block(1, (rng.randint(5, 9),)))                           # contracting
        for B in alph:
            q, d, j = B
            assert q < d and Fr(j, 2 ** d) < Fr(1, 2)                         # lambda_B < theta D_B, g_B < 1/2
        stats['blk'] += len(alph)
        if mode < 0.6:
            p = rng.randint(3, 30); word = [rng.choice(alph) for _ in range(p)]
            knight = None
        else:  # Christoffel arrangement of two random words Y, Z
            Y = [rng.choice(alph) for _ in range(rng.randint(1, 4))]
            Z = [rng.choice(alph) for _ in range(rng.randint(1, 4))]
            while True:
                a = rng.randint(1, 6); b = rng.randint(1, 6)
                from math import gcd
                if gcd(a, b) == 1: break
            c = christoffel(a, b); word = []
            for x in c: word += (Y if x == 0 else Z)
            sh = rng.randint(0, len(word) - 1); word = word[sh:] + word[:sh]
            knight = (Y, Z)
        p = len(word)
        Q, D, Jw = comp(word)
        Dl = 2 ** D - 3 ** Q
        if Dl <= 0: continue
        ids = [alph.index(t) for t in word]
        if any(ids == ids[s:] + ids[:s] for s in range(1, p)): continue
        stats['words'] += 1
        eps = Fr(Dl, 2 ** D)
        rot = lambda k: word[k:] + word[:k]
        m = [Fr(comp(rot(k))[2], Dl) for k in range(p)]
        # cyclic factor w[k-mm, k)
        def fac(k, mm): return [word[(k - mm + t) % p] for t in range(mm)]
        H2 = [max(r_of(fac(k, mm)) for mm in range(p)) for k in range(p)]   # 2^{h_k}
        g = [Fr(t[2], 2 ** t[1]) for t in word]
        for k in range(p):
            # exact LOC identity and bounds
            ex = sum(g[(k - mm) % p] * r_of(fac(k, mm - 1)) for mm in range(1, p + 1)) / eps
            assert ex == m[k]
            Zs = sum(r_of(fac(k, mm)) for mm in range(p))
            if not (m[k] < Zs / (2 * eps) <= p * H2[k] / (2 * eps)): stats['loc'] += 1
            stats['ratio'] = min(stats['ratio'], float(p * H2[k] / (2 * eps) / m[k]))
        # MIN
        pre = [Fr(1)]
        for t in word[:-1]: pre.append(pre[-1] * r_of([t]))
        a = min(range(p), key=lambda t: pre[t])
        if H2[a] != 1: stats['min'] += 1
        # PROP:  2^{h_{a+t}} <= max(sufmax(w[a,a+t)), 2^{h_a} r(w[a,a+t)))
        for a0 in range(p):
            for t in range(p):
                X = [word[(a0 + u) % p] for u in range(t)]
                suf = max(r_of(X[u:]) for u in range(t + 1))
                if not H2[(a0 + t) % p] <= max(suf, H2[a0] * r_of(X)): stats['prop'] += 1
        # all repeats V at i != j: window identity, J_S bound, 2-adic valuation
        for i in range(p):
            for j in range(i + 1, p):
                Lc = 0
                while Lc < p - 1 and word[(i + Lc) % p] == word[(j + Lc) % p]: Lc += 1
                for LV in range(1, Lc + 1):
                    V = word[i:i + LV] if i + LV <= p else rot(i)[:LV]
                    S = rot(i)[LV:]; S2 = rot(j)[LV:]
                    DV = sum(t[1] for t in V)
                    JS = comp(S)[2]; JS2 = comp(S2)[2]; DS = D - DV
                    if Dl * (m[i] - m[j]) != 2 ** DV * (JS - JS2): stats['win'] += 1
                    for SS, JJ in ((S, JS), (S2, JS2)):
                        sm = max(r_of(SS[u:]) for u in range(len(SS) + 1))
                        if not (0 < JJ < 2 ** DS * Fr(len(SS), 2) * sm): stats['jb'] += 1
                    dm = m[i] - m[j]
                    if dm == 0 or v2(dm.numerator) < DV: stats['v2'] += 1
        # Knight pair: rotations V.ZY and V.YZ both occur (cyclic)
        if knight is not None:
            Y, Z = knight; YZ, ZY = Y + Z, Z + Y
            occ = {}
            for k in range(p):
                R = rot(k)
                if R[-len(YZ):] == YZ: occ.setdefault('YZ', []).append(k)
                if R[-len(ZY):] == ZY: occ.setdefault('ZY', []).append(k)
            if YZ != ZY:
                if 'YZ' in occ and 'ZY' in occ:
                    stats['knightpairs'] += 1
                    ok = any(rot(i)[:p - len(YZ)] == rot(j)[:p - len(YZ)] for i in occ['ZY'] for j in occ['YZ'])
                    if not ok: stats['knight'] += 1
                else:
                    stats['knight'] += 1
    print(stats)

main()
