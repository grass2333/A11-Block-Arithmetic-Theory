"""vv8_phantom.py -- check A3's size-only phantom diagnosis at the failing records (own code)."""
from mpmath import mp, mpf, log, floor
mp.dps = 80
LAM = log(3) / log(2); LN2 = log(2)

def C(P): return sum(LAM ** j for j in range(P))
def f(z): return 2 / (z - 2)

def phantom(lgN, P, D, Q, b):
    N = mpf(2) ** lgN
    g = (D - Q * LAM) * LN2
    X0 = log(2 / g + 2, 2)
    need = (2 - LAM) * Q - g / LN2
    avail = C(P) * (X0 - b) + (b - 1) * P
    Xcrit = b + (need - (b - 1) * P) / C(P)
    # band consistency of the phantom (n_s = 0 below z0, 1 in [z0, z1)) at a grid of M
    x = [X0 + 0]
    for k in range(1, P): x.append(b + LAM ** k * (X0 - b))
    bad = 0
    for kk in range(1, 64 * 60):
        lgM = mpf(lgN) + mpf(kk) / 64
        M = mpf(2) ** lgM
        ns = sum(1 for xi in x if xi <= lgM)
        v = (g - P * f(M)) / (f(N) - f(M))
        if not ns > v: bad += 1
        if ns >= 1:
            m = P - ns
            ub = ns * (lgM - 1) + (lgM - b) * sum(LAM ** j for j in range(1, m + 1)) + (b - 1) * m
            if ub < need - P * f(N) / LN2: bad += 1
    print("N=2^%d P=%d b=%s: g=%s  g<f(N)? %s  log2(2/g+2)=%s  avail=%s need=%s ratio=%s Xcrit=%s  band-violations=%d"
          % (lgN, P, mp.nstr(b, 6), mp.nstr(g, 6), g < f(N), mp.nstr(X0, 7), mp.nstr(avail, 5), mp.nstr(need, 5),
             mp.nstr(need / avail, 4), mp.nstr(Xcrit, 6), bad))

for (lgN, P, D, Q) in [(32, 33, 630138897, 397573379), (71, 90, 325919355854421968365, 205632218873398596256),
                       (32, 27, 17087915, 10781274), (71, 82, 7354673373747273033, 4640282259296926456)]:
    for b in (mpf(12) / 5, mpf(391) / 125):
        phantom(lgN, P, D, Q, b)
