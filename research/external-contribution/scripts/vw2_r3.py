# vw2_r3.py -- word side (notes/W_word_side.md), R3 Fourier floor:
#   B := N/M + (1/M) sum_{a!=0} |A^(a)| >= 1 for every multiset of N residues mod M (any N).
# Proof: Parseval sum_a |A^|^2 = M sum_r f(r)^2 >= M N (f integer-valued, f^2 >= f), and |A^(a)| <= N,
# so sum_{a!=0}|A^| >= (MN - N^2)/N = M - N.
# Numerical sanity check by a direct DFT over the support (stdlib only), including real three-row C_w
# residues mod the prime factors 71 and 14303 of Delta(17,27) = 5077565.
# usage: python3 -B vw2_r3.py
import sys, os, random, cmath, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vw2_common import ROWS, letter, Cw


def fourier_bound(f, M, N):
    """N/M + (1/M) sum_{a=1}^{M-1} |sum_r f(r) e(a r/M)|, f a dict residue -> count."""
    roots = [cmath.exp(2j * math.pi * k / M) for k in range(M)]
    items = list(f.items())
    s = 0.0
    for a in range(1, M):
        z = 0j
        for r, c in items:
            z += c * roots[(a * r) % M]
        s += abs(z)
    return N / M + s / M


random.seed(3)
worst = 10.0
NTR = 3000
for trial in range(NTR):
    M = random.randint(2, 400)
    N = random.choice([1, 2, random.randint(1, M), random.randint(1, 5 * M)])
    f = {}
    mode = random.random()
    for _ in range(N):
        if mode < 0.3:
            r = random.randrange(M)
        elif mode < 0.6:
            r = random.randrange(max(1, M // 7))                         # concentrated
        else:
            r = (random.randrange(5) * (M // 5 if M >= 5 else 1)) % M    # on a subgroup-like set
        f[r] = f.get(r, 0) + 1
    B = fourier_bound(f, M, N)
    worst = min(worst, B)
    assert B >= 1 - 1e-9
print("random multisets: min of the Fourier bound over %d trials = %.6f (>= 1 as proved)" % (NTR, worst))
# the floor is attained (= 1) e.g. when all N elements sit on one nonzero residue
words = []


def rec(q, d, w):
    if q == 17 and d == 27:
        words.append(list(w)); return
    for r in range(3):
        for t in range(10):
            x = letter(r, t)
            if q + x[0] <= 17 and d + x[1] <= 27:
                w.append(x); rec(q + x[0], d + x[1], w); w.pop()


rec(0, 0, [])
Delta = 2 ** 27 - 3 ** 17
print("(17,27): N3 =", len(words), " Delta =", Delta, " integral:", sum(1 for w in words if Cw(w) % Delta == 0))
for M in [71, 14303]:
    f = {}
    for w in words:
        r = Cw(w) % M
        f[r] = f.get(r, 0) + 1
    B = fourier_bound(f, M, len(words))
    print("  M=%d: true count with M|C_w = %d ; Fourier bound N/M + sum|A^|/M = %.3f (floor 1)" % (M, f.get(0, 0), B))
