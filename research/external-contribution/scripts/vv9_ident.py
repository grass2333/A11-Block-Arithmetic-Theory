"""vv9_ident.py -- V9 Task 2: exact tests of A4's identity (ID) and the per-return formula for L_j.
(1) Rational closed orbits (paper Prop. closure) of random words: z_i exact Fractions, q_i := z_i / 2^{l_i+1};
    check (ID) at EVERY rotation with 60-digit logs.
(2) Integer returns (random large z): L_j via logs == (lam-1)log2 q + (2-lam) r + E - (lam-1)(b-1) - eps,
    eps = log2(1 + H/(3^Q q)) < 2/((z'-2) ln2)."""
import sys, os, random
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv9_lib import a11_return
from mpmath import mp, mpf, log
mp.dps = 60
LAM = log(3) / log(2); LN2 = log(2); b = mpf(12) / 5
def C(n): return sum(LAM ** j for j in range(n))
def lg(x): return log(mpf(x.numerator)) / LN2 - log(mpf(x.denominator)) / LN2 if isinstance(x, Fr) else log(mpf(x)) / LN2

def bridge_H(ks):
    H = s = 0
    for k in ks:
        H = 3 * H + (2 ** (k - 1) - 1) * 2 ** s; s += k
    return H, s

random.seed(9)
worst = mpf(0); ntest = 0
for trial in range(300):
    p = random.randint(3, 7)
    word = []
    for i in range(p):
        l = random.randint(1, 12); r = random.randint(1, 4)
        ks = [random.choice([2, 2, 2, 3, 4, 5]) for _ in range(r)]
        word.append((l, ks))
    Q = sum(l + len(ks) for l, ks in word); D = sum(l + sum(ks) for l, ks in word)
    if 2 ** D <= 3 ** Q: continue
    # affine maps z' = a z + c
    maps = []
    for (l, ks) in word:
        H, s = bridge_H(ks)
        Qi, Di = l + len(ks), l + s
        maps.append((Fr(3 ** Qi, 2 ** Di), Fr(H, 2 ** (s - 1)), H, s))
    A, Cc = Fr(1), Fr(0)
    for (a, c, H, s) in maps: A, Cc = a * A, a * Cc + c
    z = [Cc / (1 - A)]
    for (a, c, H, s) in maps: z.append(a * z[-1] + c)
    assert z[-1] == z[0]
    z = z[:-1]
    E = sum(sum(ks) - 2 * len(ks) for l, ks in word)
    delta = D * LN2 - Q * log(3)
    for rot in range(p):
        zz = z[rot:] + z[:rot]; ww = word[rot:] + word[:rot]; mm = maps[rot:] + maps[:rot]
        x = [lg(t) for t in zz] + [lg(zz[0])]
        Lj = [b + LAM * (x[j] - b) - x[j + 1] for j in range(p)]
        qs = [zz[i] / 2 ** (ww[i][0] + 1) for i in range(p)]
        lhs = sum(C(p - 1 - j) * Lj[j] for j in range(p - 1)) + sum(lg(q) for q in qs) + E
        rhs = C(p) * (x[0] - b) + (b - 1) * p - (2 - LAM) * Q + delta / LN2
        worst = max(worst, abs(lhs - rhs)); ntest += 1
        # per-return formula on the rational orbit too
        for j in range(p):
            l, ks = ww[j]; r = len(ks); Ej = sum(ks) - 2 * r; H, s = mm[j][2], mm[j][3]
            eps = log(1 + mpf(H) / (mpf(3) ** (l + r) * mpf(qs[j].numerator) / qs[j].denominator)) / LN2
            form = (LAM - 1) * lg(qs[j]) + (2 - LAM) * r + Ej - (LAM - 1) * (b - 1) - eps
            worst = max(worst, abs(form - Lj[j]))
print("rational-orbit (ID) checks: %d rotations, max |lhs-rhs| or |L-formula| = %s" % (ntest, mp.nstr(worst, 5)))

worst = mpf(0); worst_eps_ratio = mpf(0); n = 0
for trial in range(3000):
    z = (random.getrandbits(random.randint(40, 200)) | 3) + 1
    if z % 4: continue
    ret = a11_return(z)
    if ret is None: continue
    z1, l, q, r, s, H = ret
    E = s - 2 * r
    eps = log(1 + mpf(H) / (mpf(3) ** (l + r) * q)) / LN2
    L = b + LAM * (lg(z) - b) - lg(z1)
    form = (LAM - 1) * lg(q) + (2 - LAM) * r + E - (LAM - 1) * (b - 1) - eps
    worst = max(worst, abs(L - form)); n += 1
    worst_eps_ratio = max(worst_eps_ratio, eps / (2 / ((mpf(z1) - 2) * LN2)))
    assert L >= 0
print("integer returns: %d, max |L - formula| = %s, max eps/(2/((z'-2)ln2)) = %s (must be < 1)"
      % (n, mp.nstr(worst, 5), mp.nstr(worst_eps_ratio, 6)))
print("c0 = (lam-1)(b-1)-(2-lam) = %s ; k0 = (lam-1)(b-1) = %s" % (mp.nstr((LAM - 1) * (b - 1) - (2 - LAM), 10), mp.nstr((LAM - 1) * (b - 1), 10)))
P = 33
print("C_{P-1} - (1 + lam C_{P-2}) = %s ; coefficient of a0 after substitution: %s"
      % (mp.nstr(C(P - 1) - 1 - LAM * C(P - 2), 5),
         mp.nstr(-1 + 1 / ((LAM - 1) * C(P - 2) + 1) + (C(P - 2) / ((LAM - 1) * C(P - 2) + 1)) * (LAM - 1), 5)))
