"""first p with delta(p, Tmax) = {eta p} ln mu below a threshold, eta = ln(lambda)/ln(mu) (rows 0,1: lambda = 32/27;
row 2: 8192/6561).  Records of {eta p} are among the intermediate fractions (semiconvergents) of eta; every candidate
is evaluated exactly with mpmath at 400 digits.  Also: min of {eta p} over p < P for given P.
usage: python -I b4_cf.py row thr1 thr2 ..."""
import sys
import mpmath as mp
mp.mp.dps = 400

def records(eta, qmax):
    # continued fraction
    a = []; x = eta
    for _ in range(400):
        ai = int(mp.floor(x)); a.append(ai); fr = x - ai
        if fr < mp.mpf(10)**-350: break
        x = 1 / fr
    # convergent denominators q_{-1}=0, q_0 = 1
    qs = [0, 1]
    for ai in a[1:]:
        qs.append(ai * qs[-1] + qs[-2])
        if qs[-1] > qmax * 10: break
    cands = set()
    for k in range(1, len(qs) - 1):
        ak = a[k] if k < len(a) else 1
        for j in range(0, ak + 1):
            q = qs[k - 1] + j * qs[k]
            if 1 <= q <= qmax: cands.add(q)
        if qs[k] <= qmax: cands.add(qs[k])
    recs = []; best = mp.mpf(2)
    for q in sorted(cands):
        f = eta * q - mp.floor(eta * q)
        if f < best: best = f; recs.append((q, f))
    return recs

if __name__ == "__main__":
    row = int(sys.argv[1])
    lam = mp.mpf(32) / 27 if row in (0, 1) else mp.mpf(8192) / 6561
    lmu = mp.log(mp.mpf(3) / 2); eta = mp.log(lam) / lmu
    recs = records(eta, mp.mpf(10)**100)
    print("row %d: records of delta(p,Tmax) (p, delta):" % row)
    for q, f in recs:
        print("   %d  %s" % (q, mp.nstr(f * lmu, 6)))
    for thr in sys.argv[2:]:
        t = mp.mpf(thr)
        first = next((q for q, f in recs if f * lmu < t), None)
        prev = [ (q, f) for q, f in recs if first is None or q < first]
        print("threshold %s: first p with delta(p,Tmax) < thr: %s ; min delta over smaller p: %s" %
              (thr, first, mp.nstr(min(f for q, f in prev) * lmu, 6)))
