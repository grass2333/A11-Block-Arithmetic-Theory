"""vv9_lib.py -- V9 own helpers: exact complete A11 return, CF convergents (both expansions)."""

def v2(m):
    return (m & -m).bit_length() - 1

def a11_return(z):
    """z = u+1, u in A11 (u = 3 mod 4, u >= 3).  Literal definition: whole run of exponent-1 steps, then
    every A01 step until the next A11 state.  Returns (z', l, q, r, s, H) or None if the orbit reaches 1."""
    u = z - 1
    assert u % 4 == 3 and u >= 3
    n = u; l = 0
    while n % 4 == 3:
        n = (3 * n + 1) // 2; l += 1
    assert l == v2(z) - 1
    q = z >> (l + 1)
    r = s = 0
    while True:
        if n == 1: return None
        m = 3 * n + 1; k = v2(m); n = m >> k; r += 1; s += k
        assert k >= 2
        if n % 4 == 3: break
    z1 = n + 1
    Q = l + r
    # H from the chain identity 2^{s-1} z' = 3^Q q + H, check 0 < H < 2^s
    H = (z1 << (s - 1)) - pow(3, Q) * q
    assert 0 < H < (1 << s) and H % 2 == 1
    return (z1, l, q, r, s, H)

def cf(num, den):
    a = []
    while den:
        t, rr = divmod(num, den); a.append(t); num, den = den, rr
    return a

def convergents_both(num, den):
    """all convergents of num/den for the canonical expansion and the alternative one [..., a_n - 1, 1]."""
    a = cf(num, den)
    pm, qm, p, q = 1, 0, a[0], 1
    out = [(p, q)]
    hist = [(1, 0), (p, q)]
    for t in a[1:]:
        pm, qm, p, q = p, q, t * p + pm, t * q + qm
        out.append((p, q)); hist.append((p, q))
    # alternative expansion: replace last a_n by a_n - 1, 1 (valid if a_n >= 2, or n = 0)
    if len(a) >= 2:
        alt = a[:-1] + [a[-1] - 1, 1]
        assert alt[-2] >= 1
        pm, qm, p, q = 1, 0, alt[0], 1
        alto = [(p, q)]
        for t in alt[1:]:
            pm, qm, p, q = p, q, t * p + pm, t * q + qm
            alto.append((p, q))
        for c in alto:
            if c not in out: out.append(c)
    return out
