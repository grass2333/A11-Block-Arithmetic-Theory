"""Segments (notes/SEG_segments.md): unconditional closure of m <= 5 segments.  For p <= P*(m) the admissible
(p, D, Q) are listed with the actual delta (mpmath.iv), the composition is forced, every cyclic m-segment
word is generated and tested for integrality with integers only.  T = 0 triples are filtered with the
n- = 0 bound, so the run does not rely on Lemma 0.
usage: python3 -B vs3_smallm.py [MMAX]      (default 5; about 30 s)    mpmath
"""
import sys, os, itertools, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vs3_F import *

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 5
ROWS = ((3, 5, 7), (3, 5, 6), (8, 13, 2016))


def Pstar(m, include_zero):
    p = 2
    while True:
        if Fm(m, C_of(m, Lam_CF(iv.mpf(p))), include_zero=include_zero) < p and slope(m, include_zero=include_zero) < p:
            return p
        p += 1


def admissible(m, pmax):
    out = []
    for p in range(1, pmax + 1):
        for Q in range(3 * p, int(mpf('8.5476') * p) + 1):
            for D in range(Q + 2 * p, Q + 5 * p + 1):
                if (D - Q - 2 * p) % 3:
                    continue
                n2 = (D - Q - 2 * p) // 3
                n01 = p - n2
                T = Q - 3 * n01 - 8 * n2
                if T < 0 or n01 < 0:
                    continue
                if 2 ** D <= 3 ** Q:
                    continue
                delta = D * L2 - Q * L3
                assert delta.a > 0
                Lam = -iv.log(1 - iv.exp(-delta))
                C = C_of(m, Lam)
                F1 = Fm(m, C, K=400)
                F = Fsplit(C, m, 0, 0) if T == 0 else F1      # n- = 0 bound (W = m w01) for T = 0
                in_n1 = p <= F1
                if p <= F or in_n1:
                    out.append((p, D, Q, n01, n2, T, in_n1))
    return out


def gen_words(m, n01, n2, T):
    """all sequences of m segments ((f,t), r), consecutive letters distinct cyclically, with
    sum r over rows 0/1 = n01, over row 2 = n2, sum r*t = T."""
    res = []
    for rowseq in itertools.product((0, 1, 2), repeat=m):
        i2 = [i for i in range(m) if rowseq[i] == 2]
        i01 = [i for i in range(m) if rowseq[i] != 2]
        if len(i2) > n2 or len(i01) > n01 or (n2 > 0 and not i2) or (n01 > 0 and not i01):
            continue
        for c2 in compositions(n2, len(i2)):
            for c01 in compositions(n01, len(i01)):
                runs = [0] * m
                for k, i in enumerate(i2):
                    runs[i] = c2[k]
                for k, i in enumerate(i01):
                    runs[i] = c01[k]
                for ts in t_assign(runs, T):
                    lets = [(rowseq[i], ts[i]) for i in range(m)]
                    if any(lets[i] == lets[(i + 1) % m] for i in range(m)):
                        continue
                    res.append(list(zip(lets, runs)))
    return res


def compositions(n, k):
    if k == 0:
        if n == 0:
            yield ()
        return
    if k == 1:
        if n >= 1:
            yield (n,)
        return
    for first in range(1, n - k + 2):
        for rest in compositions(n - first, k - 1):
            yield (first,) + rest


def t_assign(runs, T):
    m = len(runs)

    def rec(i, left):
        if i == m:
            if left == 0:
                yield ()
            return
        r = runs[i]
        for t in range(0, left // r + 1):
            for rest in rec(i + 1, left - r * t):
                yield (t,) + rest
    yield from rec(0, T)


def integral(segs):
    W, PB, PA = 0, 1, 1
    word = []
    for (f, t), r in segs:
        q, d, J = ROWS[f]
        A, b, Jx = 3 ** (q + t), 2 ** (d + t), J << t
        for _ in range(r):
            W = A * W + Jx * PB
            PB *= b
            PA *= A
            word.append((A, b, Jx))
    Dl = PB - PA
    if W % Dl:
        return False
    y = W // Dl
    for A, b, Jx in word:
        n = A * y + Jx
        if n % b:
            return False
        y = n // b
    return True


def main():
    t0 = time.time()
    for m in range(2, MMAX + 1):
        P1 = Pstar(m, False)
        P0z = Pstar(m, True)
        tr = admissible(m, max(P1, P0z))
        trX = [t for t in tr if t[5] > 0]
        nw = 0
        bad = []
        nwX = 0
        for (p, D, Q, n01, n2, T, in_n1) in tr:
            for segs in gen_words(m, n01, n2, T):
                nw += 1
                nwX += in_n1
                if integral(segs):
                    bad.append(segs)
        print('   filter with the n- >= 1 bound for all T: %d triples, %d words' % (sum(t[6] for t in tr), nwX))
        print('m=%d: P*(n->=1)=%d P*(incl n-=0)=%d ; admissible triples: %d (T>0: %d, T=0: %d), pmax=%d ; '
              'words=%d ; integral=%d ; %.1fs' % (m, P1, P0z, len(tr), len(trX), len(tr) - len(trX),
                                                 max(t[0] for t in tr), nw, len(bad), time.time() - t0))
        if bad:
            print('   INTEGRAL:', bad[:5])
        sys.stdout.flush()


main()

