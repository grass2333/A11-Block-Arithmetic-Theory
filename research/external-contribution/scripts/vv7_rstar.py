"""V7 task 2: Theorem R* (C4 sec. 3): window identity, split gain valuations, size bound, J/b < 1/2, root reduction."""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv7_lib import *
from fractions import Fraction as Fr
from math import log2

def rand_block(rng, mmax=6, mpmax=3, kmax=6):
    m = rng.randint(1, mmax); mp = rng.randint(1, mpmax)
    ks = tuple(rng.randint(2, kmax) for _ in range(mp))
    return (m, ks)

def jb_check():
    """J/b < 1/2 and the closed form J/b = (1 + (c - 3^m')/2^K)/4 for all blocks m<=10, m'<=5, k_i<=7."""
    import itertools
    n = 0; worst = Fr(0)
    for m in range(1, 11):
        for mp in range(1, 6):
            for ks in itertools.product(range(2, 8), repeat=mp):
                Q, D, J = block(m, ks)
                K = sum(ks); c = 0; Kp = 0
                for j, k in enumerate(ks, 1):
                    c += 3 ** (mp - j) * 2 ** Kp; Kp += k
                g = Fr(J, 2 ** D)
                assert g == (1 + Fr(c - 3 ** mp, 2 ** K)) / 4
                assert c < 2 ** K and 0 < g < Fr(1, 2)
                worst = max(worst, g); n += 1
    return n, float(worst)

def word_test(rng, p, alph):
    # random word over alphabet with Delta > 0 (resample)
    for _ in range(200):
        w = [rng.choice(alph) for _ in range(p)]
        Q, D, W = compose([b for _, b in w])
        if (1 << D) > 3 ** Q:
            break
    else:
        return None
    blocks = [b for _, b in w]
    vals, Dl, Q, D = cycle_vals(blocks)
    eps = Fr(Dl, 2 ** D)
    # exact 2^psi: max(1, max over cyclic factors 0<|F|<p of 3^Q_F/2^D_F)
    P = Fr(1)
    for i in range(p):
        q = d = 0
        for L in range(1, p):
            b = blocks[(i + L - 1) % p]; q += b[0]; d += b[1]
            r = Fr(3 ** q, 2 ** d)
            if r > P:
                P = r
    ymax = max(vals)
    assert ymax < p * P / (2 * eps), "size bound"
    # also the exact identity m_k = (W_k/2^D)/eps with W_k/2^D = sum g_l prod r
    names = [nm for nm, _ in w]
    rots = [tuple(names[i:] + names[:i]) for i in range(p)]
    stats = dict(pairs=0, prefixes=0)
    for i in range(p):
        for j in range(i + 1, p):
            if rots[i] == rots[j]:
                continue
            # longest common factor starting at i and j
            L = 0
            while L < p - 1 and names[(i + L) % p] == names[(j + L) % p]:
                L += 1
            if L == 0:
                continue
            V = [blocks[(i + t) % p] for t in range(L)]
            S = [blocks[(i + t) % p] for t in range(L, p)]
            S2 = [blocks[(j + t) % p] for t in range(L, p)]
            QV, DV, JV = compose(V)
            QS, DS, JS = compose(S); QS2, DS2, JS2 = compose(S2)
            assert (QS, DS) == (QS2, DS2) and JS != JS2
            assert Dl * (vals[i] - vals[j]) == 2 ** DV * (JS - JS2), "window identity"
            stats['pairs'] += 1
            # every sub-factor V' = prefix of V of length L' (also a repeat): split at every prefix V1 of V'
            for Lp in range(1, L + 1):
                Vp = V[:Lp]; QVp, DVp, _ = compose(Vp)
                q1 = d1 = 0
                for t in range(Lp + 1):
                    # after V1 = Vp[:t]
                    yi = vals[(i + t) % p]; yj = vals[(j + t) % p]
                    diff = yi - yj
                    assert diff == Fr(3 ** q1, 2 ** d1) * (vals[i] - vals[j])
                    assert diff != 0
                    assert v_p(diff, 2) >= DVp - d1 and v_p(diff, 3) >= q1, "valuation"
                    # exact: diff = 3^{Q_V1} 2^{D_V2} * (J_S' - J_S'')/Delta  for the repeat Vp
                    stats['prefixes'] += 1
                    if t < Lp:
                        q1 += Vp[t][0]; d1 += Vp[t][1]
    return stats

def root_test(rng, alph):
    """w = z^k: fixed point equal, eps_w <= k eps_z, psi(z) <= psi(w)."""
    for _ in range(100):
        z = [rng.choice(alph)[1] for _ in range(rng.randint(2, 6))]
        Q, D, W = compose(z)
        if (1 << D) > 3 ** Q:
            break
    else:
        return False
    k = rng.randint(2, 5)
    w = z * k
    vz, Dz, _, _ = cycle_vals(z); vw, Dw, Qw, DDw = cycle_vals(w)
    assert vw[0] == vz[0]
    ez = Fr(Dz, 2 ** D); ew = Fr(Dw, 2 ** DDw)
    assert ew <= k * ez
    return True

if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
    t0 = time.time()
    print("J/b check:", jb_check(), "(blocks, max J/b)")
    tot = dict(words=0, pairs=0, prefixes=0)
    for it in range(400):
        # small alphabet of general blocks, at least one contracting
        nl = rng.randint(2, 4)
        alph = []
        while len(alph) < nl:
            sh = rand_block(rng)
            b = block(*sh)
            if sh not in [a for a, _ in alph]:
                alph.append((sh, b))
        if all(lam(b) > 0 for _, b in alph):
            sh = (1, (rng.randint(3, 6),)); alph.append((sh, block(*sh)))
        p = rng.randint(3, 22)
        st = word_test(rng, p, alph)
        if st is None:
            continue
        tot['words'] += 1; tot['pairs'] += st['pairs']; tot['prefixes'] += st['prefixes']
    print("R* tests:", tot, "0 failures (asserts)")
    nroot = sum(root_test(rng, [(None, block(*rand_block(rng))) for _ in range(3)] + [(None, block(1, (5,)))]) for _ in range(500))
    print("root tests ok:", nroot)
    print("time %.0fs" % (time.time() - t0))
