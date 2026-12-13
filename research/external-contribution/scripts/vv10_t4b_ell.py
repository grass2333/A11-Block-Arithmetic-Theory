"""V10 task 4b: for rows 0/1 (D = 5p+T, Q = 3p+T, Delta > 0), where does ell := log2(2^D/Delta) violate
AREA-2's condition  ell < 2.0926 p - 2.8074 (row 0; corrected constant)?  Exact integers for p <= 300, mpmath-free
high-precision log for p <= 2e5 via decimal."""
from decimal import Decimal, getcontext
import math
getcontext().prec = 60
L23 = Decimal(3).ln() / Decimal(2).ln()
LN2 = Decimal(2).ln()
C = (4 * Decimal(2).ln() * Decimal(3).ln() / 3).sqrt()
slope = (5 * LN2 - 2 * C) / LN2           # sqrt(2c) p version, c = 2
off = Decimal(7).ln() / LN2
print("row-0 condition: ell < %.6f p - %.6f" % (slope, off))
fails = []
for p in range(2, 200001):
    # Delta > 0 <=> 5p+T > (3p+T) log2 3 <=> T < p(5 - 3 L23)/(L23 - 1)
    Tmax = int((p * (5 - 3 * L23)) / (L23 - 1))
    if Tmax < 0: continue
    for T in (Tmax, Tmax - 1):
        if T < 0: continue
        dprime = (5 * p + T) - (3 * p + T) * L23
        if dprime <= 0: continue
        eps = 1 - (-(dprime * LN2)).exp()
        ell = -(eps.ln() / LN2)
        if ell >= slope * p - off:
            fails.append((p, T, float(ell), float(slope * p - off)))
print("violations (p, T, ell, bound) for 2 <= p <= 2e5:", fails[:20], "count", len(fails))
