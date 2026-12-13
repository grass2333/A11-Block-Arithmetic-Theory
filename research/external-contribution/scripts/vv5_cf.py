"""V5: continued fraction of alpha = log2 3 (Decimal, 150 digits) and best-approximation lower bounds.
table: list of (q_k, p_k, e_k) with e_k = |q_k alpha - p_k|; for 0 < Q < q_{k+1}: |Q alpha - D| >= e_k for all D."""
from decimal import Decimal, getcontext

def cf_table(qlimit=10 ** 45):
    getcontext().prec = 150
    alpha = Decimal(3).ln() / Decimal(2).ln()
    x = alpha; a = []
    pm2, pm1 = 0, 1; qm2, qm1 = 1, 0
    tab = []
    while True:
        ai = int(x); a.append(ai)
        pk = ai * pm1 + pm2; qk = ai * qm1 + qm2
        tab.append((qk, pk, abs(Decimal(qk) * alpha - Decimal(pk))))
        pm2, pm1 = pm1, pk; qm2, qm1 = qm1, qk
        if qk > qlimit:
            break
        x = 1 / (x - ai)
    return a, tab

def delta_lower(Qmax, tab):
    """lower bound for |D ln2 - Q ln3| valid for all 1 <= Q <= Qmax (as float, natural log units)."""
    from math import log
    for k in range(len(tab) - 1):
        if tab[k + 1][0] > Qmax:
            return float(tab[k][2]) * log(2)
    raise ValueError("table too short")

if __name__ == "__main__":
    a, tab = cf_table()
    print("partial quotients:", a[:25])
    for (q, p, e) in tab[:20]:
        print(q, p, "%.6e" % (float(e) * 0.6931471805599453))
    print("delta_lower(6.5e10) =", delta_lower(65000000000, tab), " (C2: 1.01e-11)")
    print("delta_lower(15600) =", delta_lower(15600, tab), " (C2: 4.37e-5)")
