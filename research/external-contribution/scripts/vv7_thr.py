"""V7 task 4: thresholds p0 of C4 sec. 4 (IET-k, (321)-corollary, ROT/K2-general, pure type codings)."""
from math import log2, ceil

CAP = 200000

def p0(crit, start=3, cap=CAP):
    """least p0 such that crit(p) holds for all p0 <= p <= cap"""
    last_fail = start - 1
    for p in range(start, cap + 1):
        if not crit(p):
            last_fail = p
    return last_fail + 1

def Lk(p, k):
    return ceil((p - 1) / (k - 1)) - 1

def iet(k, dmin, Psi, ell=36.524):
    return p0(lambda p: dmin * Lk(p, k) >= log2(p / 2) + Psi + ell, cap=20000)

def iet321G(dmin, Psi, qmax):
    return p0(lambda p: dmin * Lk(p, 3) >= log2(p / 2) + Psi + log2(p * qmax) + 11.78, cap=20000)

def Lcube(p):
    L = 0
    while (L + 2) ** 3 < p:
        L += 1
    return L          # max L with (L+1)^3 < p

def k2gen(dmin, Psi, ell=None, qmax=None, cap=CAP):
    def crit(p):
        e = ell if ell is not None else log2(p * qmax) + 11.78
        return dmin * Lcube(p) >= log2(p / 2) + Psi + e
    return p0(crit, cap=cap)

def puretype(k, dmin, Psi, ell=36.524):
    return p0(lambda p: dmin * (ceil(p / k) - 1) >= log2(p / 2) + Psi + ell, cap=20000)

def rotlab(k, dmin, Psi, ell=36.524, cap=3000000):
    # P <= k L (L+1)^k ; largest L with that < p
    L = 0; last_fail = 2
    for p in range(3, cap + 1):
        while k * (L + 1) * (L + 2) ** k < p:
            L += 1
        if not (dmin * L >= log2(p / 2) + Psi + ell):
            last_fail = p
    return last_fail + 1

if __name__ == "__main__":
    print("IET-k p0, ell=36.524, dmin=3, Psi=0:", {k: iet(k, 3, 0) for k in (2, 3, 4, 5, 6, 8, 10)})
    print("   dmin=3, Psi=20: k=3:", iet(3, 3, 20), " k=10:", iet(10, 3, 20))
    print("   dmin=5, Psi=0: k=3:", iet(3, 5, 0), " k=10:", iet(10, 5, 0))
    print("   dmin=8, Psi=0: k=3:", iet(3, 8, 0), " k=10:", iet(10, 8, 0))
    print("   corollary 14.5k+2 >= p0(k;3,0) for k<=10:", all(14.5 * k + 2 >= iet(k, 3, 0) for k in range(2, 11)),
          [(k, iet(k, 3, 0), 14.5 * k + 2) for k in range(2, 11)])
    print("(321) corollary ellG: dmin=3, qmax=1000: Psi 0/3/10:", [iet321G(3, P, 1000) for P in (0, 3, 10)],
          " qmax=1e6:", [iet321G(3, P, 1e6) for P in (0, 3, 10)])
    print("K2-general ell=36.524: dmin3 Psi2:", k2gen(3, 2, 36.524), " dmin3 Psi5:", k2gen(3, 5, 36.524),
          " dmin5 Psi3:", k2gen(5, 3, 36.524), " dmin8 Psi3:", k2gen(8, 3, 36.524))
    print("K2-general ellG qmax=1e6: dmin8 Psi3:", k2gen(8, 3, qmax=1e6), " dmin5 Psi3:", k2gen(5, 3, qmax=1e6),
          " dmin3 Psi2:", k2gen(3, 2, qmax=1e6), " dmin3 Psi3:", k2gen(3, 3, qmax=1e6), " dmin3 Psi5:", k2gen(3, 5, qmax=1e6))
    print("pure type codings dmin=3: ", {k: (puretype(k, 3, 0), puretype(k, 3, 5)) for k in (2, 3, 4, 6)})
    print("k-arc rotation + labels <= L+1, Psi=0: k=2 dmin3/5:", rotlab(2, 3, 0, cap=200000), rotlab(2, 5, 0, cap=200000))
    print("   k=3 dmin3/5:", rotlab(3, 3, 0, cap=1500000), rotlab(3, 5, 0, cap=1500000))
