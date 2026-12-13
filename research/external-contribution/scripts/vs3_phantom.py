"""Segments (notes/SEG_segments.md, sharpness): a size-phantom with n rising segments (m = n + 1).
Construction: one falling letter (0,T), T = floor(eta0 p) (largest T with delta > 0), then n rising
segments alternating (0,0),(1,0) with runs max(1, floor(c a^(n-j))), a = 1/(1-0.95 theta01).
c maximised by bisection (mp, dps 100, prefix sums); the FINAL word is re-verified rigorously with
mpmath.iv by the direct O(m^2) closed form  u_i (e^delta - 1) = sum_{l=i}^{i+m-1} Delta_l e^{phi_{l+1}-phi_i}.
Test (the only arithmetic input of SEG): ln|h_i| + ln|u_i| >= r_i ln b_i for every segment i.
Also prints F(m, actual Lambda) of Theorem SEG and p/F.
usage: python3 -B vs3_phantom.py [N]      (N = 40: seconds; N = 520: about 15 s)    mpmath
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vs3_F import Fm, C_of
from mpmath import mp, mpf, iv, floor as mfloor
mp.dps = 100
iv.dps = 100
N = int(sys.argv[1]) if len(sys.argv) > 1 else 520
ROWS = ((3, 5, 7), (3, 5, 6), (8, 13, 2016))


def build(n, c, ctx):
    L2, L3 = ctx.log(2), ctx.log(3)
    th01 = (5 * L2 - 3 * L3) / (5 * L2)
    a = 1 / (1 - mpf('0.95') * th01)
    runs = [max(1, int(mfloor(c * a ** (n - j)))) for j in range(1, n + 1)]
    lets = [(1, 0) if j % 2 == 0 else (0, 0) for j in range(n)]
    p = 1 + sum(runs)
    # largest T with delta > 0, exact integer test 2^D > 3^Q is too big; use the linear form at dps 100
    eta0 = (5 * L2 - 3 * L3) / (L3 - L2)
    T = int(mfloor(eta0 * p))
    while True:
        D = 5 * (p - 1) + 5 + T
        Q = 3 * (p - 1) + 3 + T
        if D * L2 - Q * L3 > 0:
            break
        T -= 1
    return [((0, T), 1)] + list(zip(lets, runs)), p, T


def data(segs, ctx):
    L2, L3 = ctx.log(2), ctx.log(3)
    out = []
    for (f, t), r in segs:
        q, d, J = ROWS[f]
        lnA, lnb = (q + t) * L3, (d + t) * L2
        # h = b - A; xi = J 2^t / h ; for huge t use h = -A (1 - b/A)
        if t <= 400:
            h = ctx.mpf(2 ** (d + t) - 3 ** (q + t))
            xi = ctx.mpf(J * 2 ** t) / h
            lnh = ctx.log(abs(h))
        else:
            ratio = ctx.exp(lnb - lnA)               # b/A, tiny
            lnh = lnA + ctx.log(1 - ratio)
            xi = -ctx.exp(ctx.log(J) + t * L2 - lnh)
        out.append((xi, lnh, lnb, lnb - lnA, r))
    return out


def lifted(phi, m, delta, k):
    return phi[k % m] + (k // m) * delta


def test_mp(segs):
    """O(m) via suffix structure: u_i e^{phi_i}(e^d-1) = sum_{l=i}^{i+m-1} Delta_l e^{phi_{l+1}}."""
    dd = data(segs, mp)
    m = len(segs)
    phi = [mpf(0)]
    for xi, lnh, lnb, g, r in dd:
        phi.append(phi[-1] + r * g)
    delta = phi[m]
    if delta <= 0:
        return -1, delta
    top = max(phi[:m])
    terms = [(dd[l % m][0] - dd[(l + 1) % m][0]) * mp.exp(lifted(phi, m, delta, l + 1) - top) for l in range(2 * m)]
    pre = [mpf(0)]
    for v in terms:
        pre.append(pre[-1] + v)
    worst = None
    for i in range(m):
        s = (pre[i + m] - pre[i]) * mp.exp(top - phi[i])
        u = s / mp.expm1(delta)
        mg = dd[i][1] + mp.log(abs(u)) - dd[i][4] * dd[i][2]
        worst = mg if worst is None else min(worst, mg)
    return worst, delta


def test_iv(segs):
    dd = data(segs, iv)
    m = len(segs)
    phi = [iv.mpf(0)]
    for xi, lnh, lnb, g, r in dd:
        phi.append(phi[-1] + r * g)
    delta = phi[m]
    assert delta.a > 0
    E = iv.exp(delta) - 1
    worst = None
    for i in range(m):
        s = iv.mpf(0)
        for k in range(m):
            l = i + k
            s += (dd[l % m][0] - dd[(l + 1) % m][0]) * iv.exp(lifted(phi, m, delta, l + 1) - phi[i])
        u = s / E
        assert u.a > 0 or u.b < 0, 'sign of u not determined'
        au = u if u.a > 0 else -u
        mg = dd[i][1] + iv.log(au) - dd[i][4] * dd[i][2]
        worst = mg if worst is None else (mg if mg.a < worst.a else worst)
    return worst, delta


def main():
    t0 = time.time()
    lo, hi = 0.02, 200.0
    for _ in range(40):
        c = (lo + hi) / 2
        segs, p, T = build(N, mpf(c), mp)
        mg, d = test_mp(segs)
        if mg >= 0:
            lo = c
        else:
            hi = c
    segs, p, T = build(N, mpf(lo), mp)
    mg, d = test_mp(segs)
    print('n=%d m=%d c=%.6f p=%d T=%d delta=%s margin(mp)=%s  [%.0fs]'
          % (N, len(segs), lo, p, T, mp.nstr(d, 6), mp.nstr(mg, 6), time.time() - t0))
    sys.stdout.flush()
    w, dI = test_iv(segs)
    print('rigorous iv: min margin in [%s, %s], delta in [%s, %s]  [%.0fs]'
          % (mp.nstr(mpf(w.a), 8), mp.nstr(mpf(w.b), 8), mp.nstr(mpf(dI.a), 8), mp.nstr(mpf(dI.b), 8), time.time() - t0))
    print('passes every per-segment test |h_i u_i| >= b_i^r_i rigorously:', mpf(w.a) >= 0)
    Lam = -iv.log(1 - iv.exp(-dI))
    F = Fm(len(segs), C_of(len(segs), Lam))
    print('Theorem SEG with the actual Lambda = %s: F(m) <= %s ; p/F = %s'
          % (mp.nstr(mpf(Lam.b), 6), mp.nstr(F, 6), mp.nstr(mpf(p) / F, 4)))
    D = 5 * p + T
    Q = 3 * p + T
    print('D=%d Q=%d ; delta>0 at T, delta<0 at T+1:' % (D, Q),
          (D * mp.log(2) - Q * mp.log(3)) > 0, ((D + 1) * mp.log(2) - (Q + 1) * mp.log(3)) < 0)


main()


