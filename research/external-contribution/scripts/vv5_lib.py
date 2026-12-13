"""V5 own library.  Block type = (Q, D, J):  2^D y' = 3^Q y + J.  Word applied left to right."""
from math import gcd, log
from fractions import Fraction as Fr

LOG2_3 = log(3) / log(2)
ROWS = {0: (3, 5, 7), 1: (3, 5, 6), 2: (8, 13, 2016)}


def row_block(a, t):
    q, d, j = ROWS[a]
    return (q + t, d + t, j << t)


def bridge_block(m, ks):
    """A11 block: ascent m>=1, bridge ks (k_i>=2).  J = 2^{m-2}(2^K + c - 3^{m'})."""
    mp = len(ks); K = sum(ks)
    c = 0; Kp = 0
    for j, k in enumerate(ks, 1):
        c += 3 ** (mp - j) * 2 ** Kp
        Kp += k
    num = 2 ** K + c - 3 ** mp
    if m >= 2:
        J = num << (m - 2)
    else:
        assert num % (2 ** (2 - m)) == 0
        J = num >> (2 - m)
    return (m + mp, m + K, J)


def syracuse_block(m, ks):
    """same block computed from literal Syracuse composition in u-coordinates, u=4y-1."""
    exps = [1] * m + list(ks)
    n = len(exps); E = 0; c = 0
    # x -> (3x+1)/2^e repeatedly: composite x -> (3^n x + c)/2^E
    for e in exps:
        c = 3 * c + 2 ** E
        E += e
    Q, D = n, E
    # y' = (3^Q y + (c + 2^D - 3^Q)/4)/2^D
    num = c + 2 ** D - 3 ** Q
    assert num % 4 == 0
    return (Q, D, num // 4)


def compositions(K, parts, kmin=2):
    if parts == 1:
        if K >= kmin:
            yield (K,)
        return
    for a in range(kmin, K - kmin * (parts - 1) + 1):
        for rest in compositions(K - a, parts - 1, kmin):
            yield (a,) + rest


def blocks_with_vector(Q, D):
    """all A11 blocks (m>=1, m'>=1, k_i>=2) with vector (Q,D); returns list of ((m,ks),(Q,D,J))."""
    out = []
    for m in range(1, Q):
        mp = Q - m; K = D - m
        if K < 2 * mp:
            continue
        for ks in compositions(K, mp):
            out.append(((m, ks), bridge_block(m, ks)))
    return out


def compose(word):
    """(Q, D, J) of the composed map (word[0] applied first)."""
    Q = D = 0; J = 0
    for (q, d, j) in word:
        # z -> (A z + J)/b then (a z + j)/bb : J_new = a*J + b_prev? use J_{XY} = A_Y J_X + b_X J_Y
        J = 3 ** q * J + (2 ** D) * j
        Q += q; D += d
    return Q, D, J


def Delta_W(word):
    Q, D, J = compose(word)
    return 2 ** D - 3 ** Q, J, Q, D


def cycle_values(word):
    """exact rational cycle values m_k at the start of every block (Delta>0 assumed)."""
    p = len(word)
    out = []
    for k in range(p):
        Dl, W, Q, D = Delta_W(word[k:] + word[:k])
        out.append(Fr(W, Dl))
    return out


def mech(n, k, rot=0):
    """lower mechanical word floor((i+1)k/n)-floor(ik/n), i=0..n-1, rotated by rot."""
    base = [((i + 1) * k) // n - (i * k) // n for i in range(n)]
    rot %= n
    return base[rot:] + base[:rot]


def is_primitive(w):
    n = len(w)
    for d in range(1, n):
        if n % d == 0 and w == w[d:] + w[:d]:
            return False
    return True


def v2(n):
    n = abs(n)
    if n == 0:
        return 10 ** 9
    c = 0
    while n % 2 == 0:
        n //= 2; c += 1
    return c


def log2_int(n):
    """log2 of a positive big int, accurate."""
    b = n.bit_length()
    if b <= 1000:
        return log(n, 2)
    s = b - 900
    return log(n >> s, 2) + s
