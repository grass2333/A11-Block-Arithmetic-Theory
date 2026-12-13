"""V7 own library (independent of c4_*).  Blocks from exponent sequences (Syracuse-derived)."""
from math import gcd, log2
from fractions import Fraction as Fr
from decimal import Decimal, getcontext

ALPHA = log2(3)

def block_exps(m, ks):
    return [1] * m + list(ks)

def block_from_exps(exps):
    """u -> (3^Q u + c)/2^D on the exponent sequence; y=(u+1)/4: 2^D y' = 3^Q y + J, J = (c + 2^D - 3^Q)/4."""
    Q = len(exps); D = sum(exps)
    c = 0; E = 0
    for s, e in enumerate(exps):
        c += 3 ** (Q - 1 - s) * 2 ** E
        E += e
    num = c + 2 ** D - 3 ** Q
    assert num % 4 == 0
    return (Q, D, num // 4)

def block(m, ks):
    return block_from_exps(block_exps(m, ks))

def comps(K, parts, kmin=2):
    if parts == 1:
        if K >= kmin:
            yield (K,)
        return
    for a in range(kmin, K - kmin * (parts - 1) + 1):
        for r in comps(K - a, parts - 1, kmin):
            yield (a,) + r

def blocks_vec(Q, D):
    out = []
    for mp in range(1, Q):
        m = Q - mp; K = D - m
        if K < 2 * mp:
            continue
        for ks in comps(K, mp):
            out.append(((m, ks), block(m, ks)))
    return out

def row_block(a, t):
    # rows: 0: 1^{1+t} 2 2 ; 1: 1^{2+t} 3 ; 2: 1^{6+t} 2 5
    if a == 0:
        return block(1 + t, (2, 2))
    if a == 1:
        return block(2 + t, (3,))
    return block(6 + t, (2, 5))

def lam(t):
    return t[0] * ALPHA - t[1]

def compose(word):
    """word[0] applied first; J_{XY} = A_Y J_X + b_X J_Y"""
    Q = D = J = 0
    for (q, d, j) in word:
        J = 3 ** q * J + (j << D)
        Q += q; D += d
    return Q, D, J

def cycle_vals(word):
    """exact rational cycle values m_k at the start of each block (Fractions)."""
    Q, D, W = compose(word)
    Dl = (1 << D) - 3 ** Q
    m0 = Fr(W, Dl)
    vals = [m0]
    for (q, d, j) in word[:-1]:
        vals.append((3 ** q * vals[-1] + j) / Fr(2 ** d))
    return vals, Dl, Q, D

def v_p(x, p):
    """p-adic valuation of a nonzero Fraction"""
    x = Fr(x)
    n, d = x.numerator, x.denominator
    v = 0
    while n % p == 0:
        n //= p; v += 1
    while d % p == 0:
        d //= p; v -= 1
    return v

def syracuse_check(exps, trials=3):
    """find u = 3 mod 4 realizing exps (with next value = 3 mod 4), iterate literally, check 2^D y' = 3^Q y + J."""
    Q, D, J = block_from_exps(exps)
    M = 2 ** (D + 2)
    found = 0
    for u in range(3, 4 * M, 4):
        x = u; ok = True
        for e in exps:
            t = 3 * x + 1
            v = (t & -t).bit_length() - 1
            if v != e:
                ok = False; break
            x = t >> v
        if ok and x % 4 == 3:
            y = (u + 1) // 4; y2 = (x + 1) // 4
            assert (2 ** D) * y2 == 3 ** Q * y + J, (exps, u)
            found += 1
            if found >= trials:
                return True
    return found > 0

# ---------------- continued fraction of log2 3 (Decimal) -----------------
def cf_log2_3(prec=700, nterms=None):
    getcontext().prec = prec
    x = Decimal(3).ln() / Decimal(2).ln()
    terms = []
    y = x
    for _ in range(nterms or 10 ** 9):
        a = int(y)
        terms.append(a)
        fr = y - a
        if fr < Decimal(10) ** (-(prec // 3)):
            break
        y = 1 / fr
        if len(terms) > 2 * prec:
            break
    return x, terms

def convergents(terms):
    p0, q0, p1, q1 = 1, 0, terms[0], 1
    out = [(p1, q1)]
    for a in terms[1:]:
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        out.append((p1, q1))
    return out
