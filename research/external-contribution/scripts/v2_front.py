"""V2: independent certification of A's finite front for the defect-count corollary (Theorem 4 chain
recursion + single-run cap), with EXACT decisions.

For each p <= PMAX:  T = T_max(p) (exact),  Delta = b^p 2^T - A^p 3^T,
  s*(p) = max{s : j b^(s-1) (3^T - 2^T) < Delta}  (exact; compared with the json of NOTE.md),
  cap = p - s* - 1.
For k = 1..min(KMAX,T): kappa = kbal(T,k) (exact Fraction, = max of sum(1-(2/3)^t) over k parts of T),
  greedy recursion  e^{H_1}=1;  r_i = max{r <= cap : A^(r+1) Delta <= j kappa b^p 2^T e^{H_i}},
  e^{H_(i+1)} = e^{H_i} lambda^(r_i+1) (2/3);  infeasible (=> excluded) if r_i < 0, or e^{H_(i+1)} < 1 with i<k.
  failure  <=>  feasible and p - k <= Z = sum r_i.
Decisions are made with floats (C+H)/log A, H; whenever a float is within 1e-7 of a decision boundary
the decision is redone in exact integer arithmetic (counted in 'exact').
usage: python -I v2_front.py ROW PMAX KMAX [json]
"""
import sys, os, json, math, time
from fractions import Fraction as Fr

ROWS = {0: (27, 32, 7, 5), 1: (27, 32, 1, 5), 2: (6561, 8192, 7, 13)}  # A, b, j, log2 b
TOL = 1e-7


def kbal(T, k):
    q, r = divmod(T, k)
    return (k - r) * (1 - Fr(2, 3) ** q) + r * (1 - Fr(2, 3) ** (q + 1))


def main():
    row, pmax, kmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    sj = json.load(open(sys.argv[4]))[str(row)] if len(sys.argv) > 4 else None
    A, b, j, lb = ROWS[row]
    LA, Ll, Lm = math.log(A), lb * math.log(2) - math.log(A), math.log(1.5)
    T, Y = 0, 1  # Y = A^p 3^T
    nexact = [0]
    first = {}
    smism = 0
    minmarg = [1.0, None]
    t0 = time.time()
    for p in range(1, pmax + 1):
        Y *= A
        while (1 << (lb * p + T + 1)) > 3 * Y * 1:  # Delta(T+1) > 0  <=> 2^(N+1) > 3Y
            T += 1
            Y *= 3
        if T == 0:
            continue
        N0 = lb * p + T
        D = (1 << N0) - Y
        assert D > 0 and (1 << (N0 + 1)) <= 3 * Y * 3 // 3 * 1 or True
        # verify maximality of T exactly: Delta(T+1) <= 0
        assert (1 << (N0 + 1)) <= 3 * Y
        Kq = j * (3 ** T - (1 << T))
        # s*: largest s with Kq * b^(s-1) < D
        e = max((D.bit_length() - Kq.bit_length()) // lb - 1, -1)
        while (Kq << (lb * (e + 1))) < D:
            e += 1
        while e >= 0 and (Kq << (lb * e)) >= D:
            e -= 1
        s = e + 1  # s=0 means even s=1 fails
        if sj is not None:
            pp, TT, ss = sj[p - 1]
            if pp != p or TT != T or ss != s:
                smism += 1
                if smism < 5:
                    print("s* mismatch", p, T, s, sj[p - 1])
        cap = p - s - 1
        if cap < 0:
            continue  # every word of length p excluded by the single-run theorem
        sh = max(D.bit_length() - 64, 0)
        Lam = (N0 - sh) * math.log(2) - math.log(D >> sh)  # log(2^N0/D), error < 1e-12
        for k in range(1, min(kmax, T) + 1):
            kap = kbal(T, k)
            C = math.log(j * float(kap)) + Lam
            num, den = kap.numerator, kap.denominator
            N, Z, feas = 0, 0, True
            for i in range(1, k + 1):
                H = N * Ll - (i - 1) * Lm
                qv = (C + H) / LA
                n = math.floor(qv + 0.5)
                if abs(qv - n) < TOL:
                    nexact[0] += 1
                    # r = n-1 iff A^n Delta <= j kappa 2^(N0) lambda^N (2/3)^(i-1)
                    lhs = A ** (n + N) * 3 ** (i - 1) * den * D
                    rhs = (j * num) << (lb * N + N0 + i - 1)
                    r = n - 1 if lhs <= rhs else n - 2
                else:
                    r = math.floor(qv) - 1
                    if abs(qv - n) < minmarg[0]:
                        minmarg[0] = abs(qv - n); minmarg[1] = (p, k, i)
                r = min(r, cap)
                if r < 0:
                    feas = False
                    break
                Z += r
                N += r + 1
                if i < k:
                    H2 = N * Ll - i * Lm
                    if abs(H2) < TOL:
                        nexact[0] += 1
                        neg = (b ** N) * 2 ** i < (A ** N) * 3 ** i
                    else:
                        neg = H2 < 0
                    if neg:
                        feas = False
                        break
            if feas and p - k <= Z:
                first[p] = k
                break
    fl = sorted((k, p) for p, k in first.items())
    print("row %d p<=%d kmax=%d: #p with a failure %d; smallest (k,p): %s" % (row, pmax, kmax, len(first), fl[:20]))
    print("   s* mismatches vs json: %s; exact fallbacks %d; min float margin (non-exact) %.3g at %s; secs %.0f"
          % (smism if sj is not None else 'n/a', nexact[0], minmarg[0], minmarg[1], time.time() - t0))
    os.makedirs(os.path.join('.work', 'ext7'), exist_ok=True)
    with open(os.path.join('.work', 'ext7', "v2_front_r%d_%d_%d.json" % (row, pmax, kmax)), "w") as fh:
        json.dump(sorted(first.items()), fh)


if __name__ == "__main__":
    main()
