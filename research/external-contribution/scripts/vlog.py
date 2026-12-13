"""Own rigorous log constants (integer fixed point, every error bounded) and continued fractions.
atanh(1/k) * 2^P :  s = sum_n floor(floor(2^P/k^(2n+1))/(2n+1)),  true - (N+2) <= s <= true.
"""
from fractions import Fraction as Fr


def atanh_inv(k, P):
    a = (1 << P) // k
    s, n = 0, 0
    while a:
        s += a // (2 * n + 1)
        a //= k * k
        n += 1
    return s, s + n + 2  # lo, hi in units 2^-P


def logs(P):
    """returns Fraction intervals (lo, hi) for log2, log(3/2), log3."""
    a = atanh_inv(3, P)
    m = atanh_inv(5, P)
    D = 1 << P
    L2 = (Fr(2 * a[0], D), Fr(2 * a[1], D))
    Lm = (Fr(2 * m[0], D), Fr(2 * m[1], D))
    L3 = (L2[0] + Lm[0], L2[1] + Lm[1])
    return L2, Lm, L3


ROWQ = {0: (3, 5), 1: (3, 5), 2: (8, 13)}  # A = 3^q, b = 2^d0


def eta_interval(row, P):
    q, d0 = ROWQ[row]
    L2, Lm, L3 = logs(P)
    # eta = ((d0-q) log2 - q log(3/2)) / log(3/2)
    nlo = (d0 - q) * L2[0] - q * Lm[1]
    nhi = (d0 - q) * L2[1] - q * Lm[0]
    assert nlo > 0
    return nlo / Lm[1], nhi / Lm[0]


def cf_common(lo, hi):
    out = []
    while True:
        a, b = lo.numerator // lo.denominator, hi.numerator // hi.denominator
        if a != b:
            return out
        out.append(a)
        lo, hi = lo - a, hi - a
        if lo <= 0:
            return out
        lo, hi = 1 / hi, 1 / lo


def convergents(cf):
    p0, q0, p1, q1 = 1, 0, cf[0], 1
    res = [(p1, q1)]
    for a in cf[1:]:
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        res.append((p1, q1))
    return res


def log_int_hi(x, L2hi):
    """rigorous-ish float upper bound of log(x) for a positive int/Fraction x (relative error 1e-15 + 1e-12 abs)."""
    import math
    x = Fr(x)
    n, d = x.numerator, x.denominator
    def lg(v):
        bl = v.bit_length()
        sh = max(bl - 60, 0)
        return sh * math.log(2) + math.log(v >> sh), sh
    a, _ = lg(n)
    b, _ = lg(d)
    return a - b + 1e-12 * (1 + abs(a) + abs(b))


if __name__ == "__main__":
    import time
    t = time.time()
    L2, Lm, L3 = logs(4000)
    print("log2 width", float(L2[1] - L2[0]), float(L2[0]))
    for row in (0, 2):
        lo, hi = eta_interval(row, 4000)
        cf = cf_common(lo, hi)
        conv = convergents(cf)
        print(row, float(lo), len(cf), cf[:30], len(str(conv[-1][1])), round(time.time() - t, 1))
