"""Segments: exact helpers (module; notes/SEG_segments.md).

Letter x = (f, t): A = 3^(q_f+t), b = 2^(d_f+t), J_x = 2^t J_f;  block map  b y' = A y + J_x.
A word is a list of letters; a segment list is a list of (letter, run).
"""
from fractions import Fraction as Fr

ROWS = ((3, 5, 7), (3, 5, 6), (8, 13, 2016))


def letter(x, rows=ROWS):
    f, t = x
    q, d, J = rows[f]
    return 3 ** (q + t), 2 ** (d + t), J << t


def xi(x, rows=ROWS):
    A, b, J = letter(x, rows)
    return Fr(J, b - A)


def expand(segs):
    out = []
    for x, r in segs:
        out.extend([x] * r)
    return out


def affine(word, rows=ROWS):
    """y_end = alpha*y + beta (Fractions) for the composition of the word's maps."""
    al, be = Fr(1), Fr(0)
    for x in word:
        A, b, J = letter(x, rows)
        al, be = al * Fr(A, b), (be * A + J) / b
    return al, be


def DQ(word, rows=ROWS):
    D = sum(rows[f][1] + t for f, t in word)
    Q = sum(rows[f][0] + t for f, t in word)
    return D, Q


def cycle_start(word, rows=ROWS):
    al, be = affine(word, rows)
    return be / (1 - al)


def seg_start_values(segs, rows=ROWS):
    y = cycle_start(expand(segs), rows)
    out = []
    for x, r in segs:
        out.append(y)
        A, b, J = letter(x, rows)
        for _ in range(r):
            y = (A * y + J) / b
    assert y == out[0]
    return out


def closed_form_rhs(segs, c, rows=ROWS):
    """sum_{l=c}^{c+m-1} (xi_l - xi_{l+1}) 2^{D(c..l)} 3^{Q(l+1..c+m-1)}  and Delta = 2^D - 3^Q."""
    m = len(segs)
    S = [segs[(c + k) % m] for k in range(m)]
    bpow = [letter(x, rows)[1] ** r for x, r in S]
    apow = [letter(x, rows)[0] ** r for x, r in S]
    tot = Fr(0)
    for l in range(m):
        P2 = 1
        for k in range(l + 1):
            P2 *= bpow[k]
        P3 = 1
        for k in range(l + 1, m):
            P3 *= apow[k]
        tot += (xi(S[l][0], rows) - xi(S[(l + 1) % m][0], rows)) * P2 * P3
    PB = 1
    PA = 1
    for v in bpow:
        PB *= v
    for v in apow:
        PA *= v
    return tot, PB - PA


def is_integral_word(word, rows=ROWS):
    """exact: all p cycle values integers."""
    y = cycle_start(word, rows)
    if y.denominator != 1:
        return False
    y = y.numerator
    for x in word:
        A, b, J = letter(x, rows)
        n = A * y + J
        if n % b:
            return False
        y = n // b
    return True
