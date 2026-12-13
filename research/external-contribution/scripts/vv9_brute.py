"""vv9_brute.py -- V9 Task 6: brute force vs Lemma LEG-0 and the CF candidate generator (own code).
Family A: all z0 = 0 mod 4 in [2^lo, 2^hi).   Family B: z0 = 2^{l0+1} q0, q0 odd < 2^qb, 1 <= l0 <= L0.
For every defined return with T = l1 - log2 q0 >= 1:
  (i)   2^e q1 - 3^Q q0 = H, 0 < H < 2^s   (e = s + l1, Q = l0 + r0)
  (ii)  q1/q0 reduced = p/k is a convergent of 3^Q/2^e (either CF expansion)          [Legendre]
  (iii) g^2 k (2^e p - 3^Q k) < 2^{e - t} for every integer 1 <= t <= T                [test]
  (iv)  the generator gen(...) of vv9_leg (same Amax, t) returns (q0, Q0) for t in {1,2,4,8}.
Also counts returns with T in (0,1) that are NOT convergents (shows T >= 1 is not vacuous)."""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv9_lib import a11_return, convergents_both
from vv9_leg import gen

def check(z0, stats, hits):
    ret = a11_return(z0)
    if ret is None: return
    z1, l0, q0, r0, s0, H = ret
    l1 = ((z1 & -z1).bit_length() - 1) - 1
    q1 = z1 >> (l1 + 1)
    Q = l0 + r0; e = s0 + l1
    assert (q1 << e) - pow(3, Q) * q0 == H and 0 < H < (1 << s0)
    # T >= t  <=>  2^{l1} >= 2^t q0
    g = math.gcd(q0, q1); p, k = q1 // g, q0 // g
    isconv = (p, k) in convergents_both(pow(3, Q), 1 << e)
    if (1 << l1) >= 2 * q0:
        stats['T>=1'] += 1
        if not isconv: stats['FAIL_conv'] += 1; print("FAIL conv", z0)
        F = (p << e) - pow(3, Q) * k
        t = 1
        while (1 << l1) >= (q0 << t):
            if not (g * g * k * F < (1 << (e - t))): stats['FAIL_test'] += 1; print("FAIL test", z0, t)
            t += 1
        hits.append((q0, Q, e, t - 1))
    elif (1 << l1) > q0:
        stats['T in (0,1)'] += 1
        if not isconv: stats['T in (0,1) nonconv'] += 1

def main():
    stats = {'T>=1': 0, 'FAIL_conv': 0, 'FAIL_test': 0, 'T in (0,1)': 0, 'T in (0,1) nonconv': 0}
    hits = []
    lo, hi = 12, 21
    for z0 in range(1 << lo, 1 << hi, 4): check(z0, stats, hits)
    nA = len(hits)
    qb, L0 = 13, 45
    for q0 in range(1, 1 << qb, 2):
        for l0 in range(1, L0 + 1):
            z0 = q0 << (l0 + 1)
            if z0 < (1 << hi): continue
            check(z0, stats, hits)
    print("family A hits (T>=1): %d, family B hits: %d" % (nA, len(hits) - nA), stats)
    Qmax = max(h[1] for h in hits); emax = max(h[2] for h in hits)
    print("max Q0 %d, max e %d, max t %d" % (Qmax, emax, max(h[3] for h in hits)))
    Amax = (1 << qb)
    for t in (1, 2, 4, 8):
        rel = set((h[0], h[1]) for h in hits if h[3] >= t and h[0] <= Amax)
        cands, nprob = gen(2, Qmax, 2 + t, emax, Amax, t)
        cs = set((c[0], c[1]) for c in cands)
        miss = rel - cs
        print("t=%d: brute pairs (q0,Q0) %d, generator pairs %d (CF problems %d), MISSED %d %s"
              % (t, len(rel), len(cs), nprob, len(miss), sorted(miss)[:10]))
        sys.stdout.flush()

if __name__ == '__main__':
    main()
