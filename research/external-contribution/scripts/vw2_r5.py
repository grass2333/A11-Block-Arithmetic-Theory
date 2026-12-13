# vw2_r5.py -- NOGO-DEN examples: 3x+k cycles as coefficient-1 Syracuse words; exact gcd(Delta, C_w).
# usage: python3 -B vw2_r5.py           (notes/W_word_side.md, NOGO-DEN and neighbouring convergents)
# Syracuse word with exponents e_0..e_{Q-1}:  C_w = sum_i 3^{Q-1-i} 2^{e_0+...+e_{i-1}},
# cycle start x satisfies x * Delta = k * C_w.  Also: gcd of consecutive convergent Deltas.
import sys, os
from math import gcd, log
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vw2_common import isprime, trial_factor


def v2(n):
    n = abs(n)
    c = 0
    while n % 2 == 0:
        n //= 2
        c += 1
    return c


def cycle_from(x0, k, maxlen=100000):
    xs = [x0]
    es = []
    x = x0
    while True:
        m = 3 * x + k
        e = v2(m)
        es.append(e)
        x = m // 2 ** e
        if x == x0:
            return xs, es
        xs.append(x)
        if len(xs) > maxlen:
            return None, None


for (x0, k) in [(3811, 29), (7055, 29), (187, 5), (347, 5), (19, 563)]:
    xs, es = cycle_from(x0, k)
    Q = len(es); D = sum(es)
    Delta = 2 ** D - 3 ** Q
    C = 0; Dp = 0
    for i, e in enumerate(es):
        C += 3 ** (Q - 1 - i) * 2 ** Dp
        Dp += e
    assert x0 * Delta == k * C
    G = gcd(Delta, C)
    den = abs(Delta) // G
    th = log(G) / log(abs(Delta))
    print("3x+%d from %d: Q=%d D=%d min=%d delta=%.5f log10Delta=%.2f den=|Delta|/gcd=%d  k prime:%s"
          "  log gcd/log Delta = %.4f" % (k, x0, Q, D, min(xs), D * log(2) - Q * log(3),
                                          log(abs(Delta)) / log(10), den, isprime(k), th))
    if Q <= 41:
        print("    Delta factorization (trial to 1e6):", trial_factor(Delta),
              " primes of Delta dividing C:", [p for p in set(trial_factor(Delta)) if C % p == 0])
    print("    exponent word:", es if Q <= 41 else "(len %d)" % Q)

# consecutive convergents / Farey neighbours of log2 3:  gcd(2^d1-3^q1, 2^d2-3^q2) for |d1 q2 - d2 q1| = 1
# continued fraction of log2 3 via exact rational bounds (big precision through integer comparison)
from fractions import Fraction
# get convergents by Stern-Brocot descent using exact comparison 2^d vs 3^q
conv = []
lo, hi = (1, 1), (2, 1)   # (d,q): d/q
cands = []
a, b = (1, 0), (0, 1)     # not used
# Stern-Brocot: find all best approximations with q up to 10^4 (both sides)
L, R = (1, 1), (1, 0)    # fractions d/q: L = 1/1 < log2 3 < R = 1/0
pairs = []
for _ in range(10000):
    M = (L[0] + R[0], L[1] + R[1])
    if M[1] > 3000:
        break
    pairs.append((L, R))
    if 2 ** M[0] > 3 ** M[1]:
        R = M
    else:
        L = M
bad = 0
for (Lp, Rp) in pairs:
    det = Lp[0] * Rp[1] - Rp[0] * Lp[1]
    assert abs(det) == 1
    d1 = 2 ** Lp[0] - 3 ** Lp[1]
    d2 = 2 ** Rp[0] - 3 ** Rp[1]
    if gcd(d1, d2) != 1:
        bad += 1
print("Stern-Brocot neighbour pairs (det = +-1) with q <= 3000:", len(pairs), " pairs with gcd(Delta1,Delta2) != 1:", bad)
# random NON-neighbour pairs show gcd can be > 1 (sanity: the det = 1 hypothesis matters)
ex = []
for d1 in range(2, 60):
    for d2 in range(d1 + 1, 60):
        q1 = int(d1 / 1.5849625007) ; q2 = int(d2 / 1.5849625007)
        if q1 < 1 or q2 < 1:
            continue
        g = gcd(2 ** d1 - 3 ** q1, 2 ** d2 - 3 ** q2)
        if g > 1 and len(ex) < 3:
            ex.append(((q1, d1), (q2, d2), g, d1 * q2 - d2 * q1))
print("examples of non-neighbour pairs with gcd>1 ((q,d),(q',d'),gcd,det):", ex)
