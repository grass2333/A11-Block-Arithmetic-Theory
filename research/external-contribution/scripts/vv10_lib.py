"""V10 own library (independent of e1_*/c4_lib).  Letter = (Q, D, J); map z -> (3^Q z + J)/2^D.
Word = list of letters, first letter applied first."""
import random
from math import gcd, log

def blk(m, ks):
    """A11 block: ascent m>=1, bridge ks (each k>=2).  J = 2^{m-2}(2^K + c - 3^{m'}),
    c = sum_j 3^{m'-j} 2^{k_1+...+k_{j-1}}.  (Q, D) = (m + m', m + K)."""
    mp = len(ks); K = sum(ks)
    c = 0; pre = 0
    for j in range(1, mp + 1):
        c += 3 ** (mp - j) * 2 ** pre
        pre += ks[j - 1]
    num = 2 ** K + c - 3 ** mp
    if m >= 2:
        J = num * 2 ** (m - 2)
    else:
        assert num % 2 == 0
        J = num // 2
    return (m + mp, m + K, J)

def comp(word):
    Q = 0; D = 0; J = 0
    for (q, d, j) in word:
        # J_{S l} = 3^{q} J_S + 2^{D_S} j
        J = 3 ** q * J + 2 ** D * j
        Q += q; D += d
    return (Q, D, J)

def Jw(word):
    return comp(word)[2]

def vecw(word):
    c = comp(word); return (c[0], c[1])

def h(letter):
    return 2 ** letter[1] - 3 ** letter[0]

def Xc(U, V):
    """commutator J_{UV} - J_{VU} for words U, V"""
    return Jw(U + V) - Jw(V + U)

def rot(w, i):
    i %= len(w)
    return w[i:] + w[:i]

def free6(n):
    n = abs(n)
    if n == 0: return 0
    while n % 2 == 0: n //= 2
    while n % 3 == 0: n //= 3
    return n

ROWS = {0: (3, 5, 7), 1: (3, 5, 6), 2: (8, 13, 2016)}
def rowl(a, t):
    q, d, j = ROWS[a]
    return (q + t, d + t, j * 2 ** t)

def rand_blk(rng, maxm=5, maxmp=3, kmax=5):
    m = rng.randint(1, maxm); mp = rng.randint(1, maxmp)
    return blk(m, [rng.randint(2, kmax) for _ in range(mp)])

def rand_aff(rng, qmax=6, dmax=10, jmax=10 ** 4):
    q = rng.randint(1, qmax); d = rng.randint(1, dmax)
    return (q, d, rng.randint(-jmax, jmax))

def heights(w01):
    """for 0/1 word: list over the 0s (x-steps) of #1s before it"""
    hh = []; ones = 0
    for ch in w01:
        if ch == 1: ones += 1
        else: hh.append(ones)
    return hh

LN2 = log(2); LN3 = log(3)
