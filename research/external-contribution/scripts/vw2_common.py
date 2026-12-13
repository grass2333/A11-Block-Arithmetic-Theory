# vw2_common.py -- word side (notes/W_word_side.md): shared exact helpers (module).
ROWS = [(3, 5, 7), (3, 5, 6), (8, 13, 2016)]


def letter(r, t):
    q, d, J = ROWS[r]
    return (q + t, d + t, J * 2 ** t)


def totals(w):
    return sum(x[0] for x in w), sum(x[1] for x in w)


def Cw(w):
    """C_w = sum_k J_k 2^{D_<k} 3^{Q_>k}  (so that y_0 = C_w / (2^D - 3^Q) for the cycle
    y_{k+1} = (3^{q_k} y_k + J_k) / 2^{d_k})."""
    Q, D = totals(w)
    C = 0
    Dp = 0
    Qp = 0
    for (q, d, J) in w:
        Qp += q
        C += J * 2 ** Dp * 3 ** (Q - Qp)
        Dp += d
    return C


def run_cycle(w, y0):
    """Apply blocks exactly with Fractions; return list of iterates."""
    from fractions import Fraction
    y = Fraction(y0)
    ys = [y]
    for (q, d, J) in w:
        y = (3 ** q * y + J) / Fraction(2 ** d)
        ys.append(y)
    return ys


def egcd(a, b):
    if b == 0:
        return (a, 1, 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)


def isprime(n):
    if n < 2:
        return False
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def trial_factor(n, B=10 ** 6):
    n = abs(n)
    f = []
    p = 2
    while p <= B and p * p <= n:
        while n % p == 0:
            f.append(p)
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        f.append(n)
    return f
