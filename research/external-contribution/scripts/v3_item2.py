"""V3 item 2: Extension-7 survivors (rows 0,1; p = 260495174761, T = 109153360910, 64 separated 01->10 swaps).
Independent re-derivation of: delta (rigorous rational enclosure), T = Tmax, primitivity, true discrepancy D,
Y* (Lemma C3), exact number of distinct cyclic factors N_L, and the exact CNT sum for several L."""
import json, sys
from fractions import Fraction as Fr
from decimal import Decimal, getcontext
from math import gcd
getcontext().prec = 120

p, T = 260495174761, 109153360910
SCALE = 10 ** 80

def atanh_bounds(num, den, terms=200):
    """2*atanh(num/den) enclosed in [lo, hi] / SCALE (integers)."""
    # sum_{k>=0} z^(2k+1)/(2k+1), z = num/den; truncated integer floor per term (error < 1 per term)
    lo = 0
    zpow_num = num; zpow_den = den
    for k in range(terms):
        lo += (SCALE * zpow_num) // (zpow_den * (2 * k + 1))
        zpow_num *= num * num; zpow_den *= den * den
    # tail: next term bound z^(2K+1)/(1-z^2)
    tail = Fr(zpow_num, zpow_den) / (1 - Fr(num * num, den * den))
    hi = lo + terms + int(SCALE * tail) + 1
    return 2 * lo, 2 * hi

ln32_27 = atanh_bounds(5, 59)   # (32/27-1)/(32/27+1) = 5/59
ln3_2 = atanh_bounds(1, 5)      # (3/2-1)/(3/2+1) = 1/5

def delta_bounds(p, T):
    lo = p * ln32_27[0] - T * ln3_2[1]
    hi = p * ln32_27[1] - T * ln3_2[0]
    return Fr(lo, SCALE), Fr(hi, SCALE)

def bit(i):
    i %= p
    return ((i + 1) * T) // p - (i * T) // p

def main(swapfile):
    data = json.load(open(swapfile))
    print("gcd(p,T) =", gcd(p, T))
    dlo, dhi = delta_bounds(p, T)
    print("delta in [%s, %s]" % (format(Decimal(dlo.numerator) / Decimal(dlo.denominator), '.12e'),
                                  format(Decimal(dhi.numerator) / Decimal(dhi.denominator), '.12e')))
    d1lo, d1hi = delta_bounds(p, T + 1)
    print("delta(T+1) upper bound:", float(d1hi), "  (negative => T = Tmax)")
    # Decimal cross-check
    dd = p * (Decimal(32) / 27).ln() - T * (Decimal(3) / 2).ln()
    print("Decimal(prec 120) delta =", format(dd, '.15e'))
    eta = (Decimal(32) / 27).ln() / (Decimal(3) / 2).ln()
    print("floor(eta p) =", int(eta * p), " T =", T)
    # Delta = 2^D - 3^Q with D = 5p+T, Q = 3p+T
    D_ = 5 * p + T; Q_ = 3 * p + T
    print("D =", D_, " Q =", Q_)
    rows = {0: (27, 32, 7), 1: (27, 32, 6)}
    swaps_all = []
    for rec in data:
        sw = [int(x) for x in rec['swaps']]
        swaps_all.append(sw)
        assert rec['p'] == str(p) and rec['T'] == str(T)
    print("swap lists identical for both rows:", swaps_all[0] == swaps_all[1], " count:", len(swaps_all[0]))
    sw = swaps_all[0]
    # verify swap validity
    ok = all(bit(j) == 0 and bit(j + 1) == 1 for j in sw)
    prec1 = all(bit(j - 1) == 1 for j in sw)
    seps = [b - a for a, b in zip(sw, sw[1:])] + [sw[0] + p - sw[-1]]
    print("each swap is a 01 in the base word:", ok, "; preceded by 1 (creates 11):", prec1,
          "; min cyclic separation:", min(seps), "; sorted:", sw == sorted(sw), "; j range", sw[0], sw[-1])
    mod = {}
    for j in sw:
        mod[j] = 1; mod[j + 1] = 0
    def letter(i):
        i %= p
        return mod.get(i, bit(i))
    # ---- exact discrepancy D = max d - min d, d_k = kT/p - S_k ----
    # base S_k = floor(kT/p); swap at j: S_{j+1} += 1 only
    changed = set(j + 1 for j in sw)
    Tinv = pow(T, -1, p)
    # max over unchanged k of (kT mod p): try residues p-1, p-2, ...
    r = p - 1
    while (r * Tinv) % p in changed:
        r -= 1
    dmax = Fr(r, p)
    dmin_base = Fr(0) if 0 not in changed else None
    dmin_mod = min(Fr(((j + 1) * T) % p, p) - 1 for j in sw)
    dmin = min(dmin_mod, dmin_base)
    Dtrue = dmax - dmin
    print("true discrepancy D = %s = %.9f  (max d at residue %d/p; min d = %.9f from a swap)" %
          ("frac", float(Dtrue), r, float(dmin)))
    # sanity: brute-force S_k on windows around swaps
    for j in sw[:5]:
        for k in range(j - 3, j + 5):
            Sk_base = (k * T) // p
            Sk = sum(letter(i) for i in range(j - 10, k)) + ((j - 10) * T) // p
            assert Sk == Sk_base + (1 if k == j + 1 else 0)
    # ---- Y* (Lemma C3), rigorous upper bound: e^{x}-1 >= x ----
    mu = Fr(3, 2)
    expo = Dtrue - Fr(T, p)
    expo_D2 = 2 - Fr(T, p)
    def mu_pow_upper(e):
        return Decimal(1.5) ** Decimal(e.numerator) ** 0 if False else (Decimal(3) / 2) ** (Decimal(e.numerator) / Decimal(e.denominator))
    for row, (A, b, J) in rows.items():
        x_lo = dlo / p  # delta/p lower bound
        ystar = Decimal(J) / A * mu_pow_upper(expo) / (Decimal(x_lo.numerator) / Decimal(x_lo.denominator))
        ystar2 = Decimal(J) / A * mu_pow_upper(expo_D2) / (Decimal(x_lo.numerator) / Decimal(x_lo.denominator))
        ystar = ystar * (1 + Decimal('1e-30')); ystar2 = ystar2 * (1 + Decimal('1e-30'))
        L = 1
        while Decimal(32) ** L <= ystar:
            L += 1
        L2 = 1
        while Decimal(32) ** L2 <= ystar2:
            L2 += 1
        print("row %d: Y*(true D) <= %.6e  (minimal L with 32^L > Y*: %d);  Y*(D=2) <= %.6e (L=%d);  32^16 = %.6e" %
              (row, ystar, L, ystar2, L2, Decimal(32) ** 16))
        rows[row] = (A, b, J, ystar)
    # ---- exact factor sets ----
    def factors(L):
        """dict factor(tuple) -> count of starting positions (only distinctness and |u| needed)"""
        # touched starts
        touched = set()
        for j in sw:
            for c in range(j - L + 1, j + 2):
                touched.add(c % p)
        F = {}
        for c in touched:
            u = tuple(letter(c + i) for i in range(L))
            F[u] = F.get(u, 0) + 1
        # base factors: arcs of x = (cT mod p) cut by points (-kT mod p), k = 0..L
        pts = sorted(set((-k * T) % p for k in range(L + 1)))
        arcs = list(zip(pts, pts[1:] + [pts[0] + p]))
        base_new = 0
        for (lo, hi) in arcs:
            size = hi - lo          # number of residues x in [lo, hi)
            c = (lo * Tinv) % p     # representative start with cT == lo
            # base factor (unmodified letters) for this arc
            u = tuple(bit(c + i) for i in range(L))
            assert size > len(touched), (size, len(touched))  # some untouched start realises it
            if u not in F:
                base_new += 1
            F[u] = F.get(u, 0) + size
        return F, len(arcs), len(touched)
    for L in (8, 10, 11, 12, 13, 14, 15, 16):
        F, narcs, nt = factors(L)
        NL = len(F)
        line = "L=%2d: N_L exact = %4d   (bound (k+1)(L+1) = %d; base arcs %d; touched starts %d)" % (
            L, NL, 65 * (L + 1), narcs, nt)
        for row, (A, b, J, ystar) in rows.items():
            Y = int(ystar) + 1   # Y* < Y
            s = sum((Y - 1) // (32 ** L * 2 ** sum(u)) + 1 for u in F)   # >= the CNT sum
            line += "  | row %d CNT sum <= %d  %s p" % (row, s, "<" if s < p else ">=")
        print(line)

if __name__ == "__main__":
    main(sys.argv[1])
