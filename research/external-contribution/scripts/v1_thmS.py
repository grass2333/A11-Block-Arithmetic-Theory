"""V1: independent check of C's block map and Theorem S (arbitrary bridge mixtures), exact rationals.

Part A: block map.  Random u = 3 mod 4, Syracuse iteration, cut into A11 returns:
   ascent = m steps with exponent 1 (u = 3 mod 4), then bridge steps with exponent k_j >= 2 while
   the value is = 1 mod 4, until the value is = 3 mod 4 again.  Check
   2^(m+K) y' = 3^(m+m') y + J,  J = 2^(m-2)(2^K + c - 3^m'),  c = sum_j 3^(m'-j) 2^(K_{j-1}),
   y = (u+1)/4, and v2(y) = m-1.
Part B: Theorem S.  Random cyclic words of blocks (m_i; beta_i) with 2^D > 3^Q, rational cycle y_i,
   reference type ref in {0,1,2}; random admissible base l_i (contracting, y*(l;beta) <= y*_ref),
   t_i = m_i - l_i, T# = sum t_i, mu = max_{t_i>0} A0_i/b0_i.  Check at every position
        h y_i - J <= J mu ((3/2)^T# - 1) / (1 - 3^Q/2^D)
   and the per-block inequality R_i <= J A0_i (3^t - 2^t).  Also record the tightness ratio.
usage: python -I v1_thmS.py NRET NWORDS SEED
"""
import sys, random
from fractions import Fraction as Fr

REF = {0: (27, 32, 7), 1: (27, 32, 6), 2: (6561, 8192, 2016)}


def block_params(m, beta):
    """(b, A, J) as exact Fractions for block (m; beta); m may be 0 (then J is a quarter-integer)."""
    K = sum(beta)
    mp = len(beta)
    c, Kp = 0, 0
    for jj, k in enumerate(beta, start=1):
        c += 3 ** (mp - jj) * 2 ** Kp
        Kp += k
    J = Fr(2) ** (m - 2) * (2 ** K + c - 3 ** mp)
    return Fr(2 ** (m + K)), Fr(3 ** (m + mp)), J


def syr(u):
    x = 3 * u + 1
    k = (x & -x).bit_length() - 1
    return x >> k, k


def partA(nret, rng):
    seen = set()
    bad = 0
    cnt = 0
    while cnt < nret:
        u = rng.randrange(1, 2 ** rng.randint(5, 200)) * 4 + 3
        for _ in range(30):  # several consecutive returns
            if u == 1 or u % 4 != 3:
                break
            y = (u + 1) // 4
            m = 0
            x = u
            while x % 4 == 3:
                x, k = syr(x)
                assert k == 1
                m += 1
            beta = []
            while x % 4 == 1 and x != 1:
                x, k = syr(x)
                assert k >= 2
                beta.append(k)
            if x == 1 or not beta:
                break
            yp = (x + 1) // 4
            b, A, J = block_params(m, beta)
            ok = (b * yp == A * y + J) and J.denominator == 1
            v2 = (y & -y).bit_length() - 1
            ok = ok and v2 == m - 1
            if not ok:
                bad += 1
                print("BLOCK MAP MISMATCH", u, m, beta)
            seen.add((m, tuple(beta)))
            cnt += 1
            u = x
    return cnt, len(seen), bad


def ystar(b, A, J):
    return J / (b - A)


def rand_block(rng):
    mp = rng.choice([1, 1, 1, 2, 2, 3, 4])
    beta = [rng.choice([2, 2, 2, 3, 3, 4, 5, 6, 8]) for _ in range(mp)]
    m = rng.choice([1, 1, 2, 2, 3, 4, 5, 6, 7, 9, 12])
    return m, beta


def partB(nwords, rng):
    worst = Fr(0)
    nchk = 0
    viol = 0
    lemma_bad = 0
    for it in range(nwords):
        style = rng.random()
        p = rng.randint(1, 14)
        blocks = []
        for _ in range(p):
            if style < 0.5:
                # mostly reference-like blocks with some excess, mixed with random bridges
                r = rng.random()
                if r < 0.3:
                    blocks.append((1 + rng.choice([0, 0, 0, 1, 2]), [2, 2]))
                elif r < 0.55:
                    blocks.append((2 + rng.choice([0, 0, 0, 1, 2]), [3]))
                elif r < 0.7:
                    blocks.append((6 + rng.choice([0, 0, 1]), [2, 5]))
                else:
                    blocks.append(rand_block(rng))
            else:
                blocks.append(rand_block(rng))
        params = [block_params(m, be) for m, be in blocks]
        D = sum(int(b).bit_length() - 1 for b, A, J in params)
        Q = 0
        for b, A, J in params:
            a, e = int(A), 0
            while a > 1:
                a //= 3; e += 1
            Q += e
        if 2 ** D <= 3 ** Q:
            continue
        # rational cycle: compose y -> (A y + J)/b
        a1, a0 = Fr(1), Fr(0)
        for b, A, J in params:
            a1, a0 = a1 * A / b, (a0 * A + J) / b
        y0 = a0 / (1 - a1)
        ys = [y0]
        for b, A, J in params[:-1]:
            ys.append((A * ys[-1] + J) / b)
        # closure check
        b, A, J = params[-1]
        assert (A * ys[-1] + J) / b == y0
        emd = 1 - Fr(3 ** Q, 2 ** D)
        for ref in (0, 1, 2):
            Ar, br, Jr = REF[ref]
            h = br - Ar
            ysr = Fr(Jr, h)
            # choose admissible base for each block
            ts, A0s, b0s = [], [], []
            for (m, be), (b, A, J) in zip(blocks, params):
                adm = []
                for l in range(0, m + 1):
                    b0, A0, J0 = block_params(l, be)
                    if b0 > A0 and J0 / (b0 - A0) <= ysr:
                        adm.append(l)
                assert 0 in adm
                # lemma: y*(0;beta) <= 1/2
                b0, A0, J0 = block_params(0, be)
                if not (J0 / (b0 - A0) <= Fr(1, 2)):
                    lemma_bad += 1
                l = rng.choice(adm) if rng.random() < 0.5 else max(adm)
                b0, A0, J0 = block_params(l, be)
                t = m - l
                ts.append(t); A0s.append(A0); b0s.append(b0)
                # per-block residual inequality
                R = h * J - Jr * (b - A)
                if R > Jr * A0 * (3 ** t - 2 ** t):
                    print("R_i VIOLATION", blocks, ref, l)
                    viol += 1
            Tsh = sum(ts)
            mus = [A0s[i] / b0s[i] for i in range(p) if ts[i] > 0]
            mu = max(mus) if mus else Fr(0)
            bound = Jr * mu * (Fr(3, 2) ** Tsh - 1) / emd
            for y in ys:
                v = h * y - Jr
                nchk += 1
                if v > bound:
                    viol += 1
                    print("THEOREM S VIOLATION", blocks, ref, float(v), float(bound))
                elif bound > 0 and v > 0:
                    rat = v / bound
                    if rat > worst:
                        worst = rat
    return nchk, viol, lemma_bad, worst


if __name__ == "__main__":
    nret, nw, seed = map(int, sys.argv[1:4])
    rng = random.Random(seed)
    c, d, bad = partA(nret, rng)
    print("Part A: %d returns checked, %d distinct (m;beta) types, %d mismatches" % (c, d, bad))
    n, v, lb, w = partB(nw, rng)
    print("Part B: %d (position,ref) checks, %d violations, lemma y*(0;beta)<=1/2 failures %d, max v/bound = %.6f"
          % (n, v, lb, float(w)))
