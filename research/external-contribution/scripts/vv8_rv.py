"""vv8_rv.py -- V8 own integer Rauzy-Veech induction; tests of C5 Theorem OR (Disc <= sum |Phi(u)|+|Phi(v)|,
psi <= B+), Zorich bound Z+ for psi, S-adic reconstruction, and k=2 bound Disc <= 9|l1-l2| (exact Fractions)."""
import random
from fractions import Fraction as Fr

def iet_map(n, top, bot):
    # letter intervals in top order; image intervals in bot order; translation per letter
    st, sb = {}, {}; x = 0
    for a in top: st[a] = x; x += n[a]
    x = 0
    for a in bot: sb[a] = x; x += n[a]
    p = x
    T = [0] * p; let = [None] * p
    for a in top:
        for u in range(n[a]): T[st[a] + u] = sb[a] + u; let[st[a] + u] = a
    return p, T, let

def single_cycle(p, T):
    x = 0
    for k in range(1, p + 1):
        x = T[x]
        if x == 0: return k == p
    return False

def rv(n, top, bot):
    n = dict(n); top = list(top); bot = list(bot)
    R = {a: [a] for a in top}; steps = []
    while len(top) > 1:
        at, ab = top[-1], bot[-1]
        assert at != ab
        Rold = {a: list(R[a]) for a in R}
        if n[at] > n[ab]:
            n[at] -= n[ab]; R[ab] = R[ab] + R[at]; steps.append(('top', ab, at, Rold, at))
            bot.pop(); bot.insert(bot.index(at) + 1, ab)
        elif n[ab] > n[at]:
            n[ab] -= n[at]; R[at] = R[ab] + R[at]; steps.append(('bot', ab, at, Rold, ab))
            top.pop(); top.insert(top.index(ab) + 1, at)
        else:
            R[ab] = R[ab] + R[at]; steps.append(('tie', ab, at, Rold, None))
            top.pop(); i = bot.index(at); bot.pop(); bot[i] = ab; del R[at]; del n[at]
    return steps, R[top[0]], n[top[0]]

def cyc_factors(w):
    p = len(w)
    for i in range(p):
        for L in range(1, p):
            yield [w[(i + t) % p] for t in range(L)]

def main():
    rng = random.Random(4242)
    cnt = dict(iet=0, recon=0, disc=0, psi=0, zor=0, k2=0, k2n=0)
    tight = []
    while cnt['iet'] < 900:
        k = rng.randint(2, 6); letters = list(range(k))
        n = {a: rng.randint(1, 25) for a in letters}
        top = letters[:]; bot = letters[:]; rng.shuffle(bot)
        if top[-1] == bot[-1] or top[0] == bot[0]: continue
        p, T, let = iet_map(n, top, bot)
        if p > 70 or not single_cycle(p, T): continue
        w = []; x = 0
        for _ in range(p): w.append(let[x]); x = T[x]
        lam = {a: Fr(rng.randint(-60, 30), 7) for a in letters}
        mu = sum(lam[a] for a in w) / p
        if mu >= 0: continue
        cnt['iet'] += 1
        steps, Rf, nf = rv(n, top, bot)
        if not (Rf == w and nf == 1): cnt['recon'] += 1
        cen = lambda word: sum(lam[a] for a in word) - mu * len(word)
        Btwo = Bplus = Fr(0)
        for (typ, u, v, Rold, W) in steps:
            Btwo += abs(cen(Rold[u])) + abs(cen(Rold[v]))
            Bplus += max(Fr(0), cen(Rold[u])) + max(Fr(0), cen(Rold[v]))
        disc = max(abs(cen(F)) for F in cyc_factors(w))
        psi = max([Fr(0)] + [sum(lam[a] for a in F) for F in cyc_factors(w)])
        if disc > Btwo: cnt['disc'] += 1
        if psi > Bplus: cnt['psi'] += 1
        # Zorich: group maximal runs of non-tie steps with same type and same winner
        Z = Fr(0); i = 0
        while i < len(steps):
            typ, u, v, Rold, W = steps[i]
            if typ == 'tie':
                Z += max(Fr(0), cen(Rold[u])) + max(Fr(0), cen(Rold[v])); i += 1; continue
            j = i; c = {}
            while j < len(steps) and steps[j][0] == typ and steps[j][4] == W:
                loser = steps[j][1] if typ == 'top' else steps[j][2]
                c[loser] = c.get(loser, 0) + 1; j += 1
            R0 = steps[i][3]; PW = max(Fr(0), cen(R0[W]))
            cmax = max(c.values())
            Z += cmax * PW + max(max(Fr(0), cen(R0[l])) + (c[l] - 1) * PW for l in c)
            i = j
        if psi > Z: cnt['zor'] += 1
        tight.append(float(psi / Z) if Z else 0.0)
        if k == 2:
            cnt['k2n'] += 1
            if disc > 9 * abs(lam[0] - lam[1]): cnt['k2'] += 1
    print(cnt, 'max psi/Z+ =', round(max(tight), 3))

main()
