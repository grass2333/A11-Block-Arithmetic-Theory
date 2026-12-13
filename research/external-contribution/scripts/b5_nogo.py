"""B5 no-go tests for an 'analytic L3 growth' theorem (REPORT_B5 step 3).
(a) Syracuse alphabet K=2 (letters e in {1,2}: 2^e x' = 3x + 1, Q=1, D=e, J=1): L3(N) by the same B&B
    (b5_bb logic, generic letters (q,d,J,omega-independent of t not needed: t = 0 only)).
(b) Rows {0,1} with J replaced by J*Delta_w (Delta_w = 2^{D_w} - 3^{Q_w} of a fixed word w): same tree, same q,d,
    omega scaled by a 3-adic unit; the word w now has an INTEGRAL cycle, so L3'(N) <= its y_{c1} for all N.
usage: python -I b5_nogo.py"""
from fractions import Fraction

def bb(N, letters, Y):
    """letters: list of (q, d, J) (no t-branching).  Returns min least positive leaf residue (< Y) or None."""
    M = 3**N; inv2 = pow(2, -1, M)
    best = Y; bw = None
    stack = [(0, 0, 0, ())]
    while stack:
        Q, D, r, path = stack.pop()
        for i, (q, d, J) in enumerate(letters):
            r2 = (r + 3**Q * J * pow(inv2, D + d, M)) % M
            Q2, D2 = Q + q, D + d
            if D2 < (3**Q2).bit_length(): continue
            if Q2 >= N:
                rho = r2 if r2 else M
                if rho < best: best, bw = rho, path + (i,)
                continue
            m = 3**Q2; rho = r2 % m or m
            if rho >= best: continue
            stack.append((Q2, D2, r2, path + (i,)))
    return (best, bw) if bw is not None else (None, None)

def cycle_values(word, ROW):
    """exact rational cycle of a word of letters (q,d,J): 2^d y' = 3^q y + J"""
    # y0 = fixed point of composite
    a, b = Fraction(1), Fraction(0)          # y_k = a*y0 + b
    for (q, d, J) in word:
        a, b = a * Fraction(3**q, 2**d), (b * 3**q + J) / Fraction(2**d)
    y0 = b / (1 - a)
    ys = [y0]
    for (q, d, J) in word[:-1]:
        ys.append((ys[-1] * 3**q + J) / Fraction(2**d))
    return ys

if __name__ == "__main__":
    print("(a) Syracuse K=2 alphabet:")
    syr = [(1, 1, 1), (1, 2, 1)]
    for N in (10, 20, 40, 80, 160):
        print("   N = %d: L3 = %s" % (N, bb(N, syr, 3**N + 1)), flush=True)
    print("(b) rows {0,1} (t = 0 letters and t = 1 letters) with J -> J*Delta_w:")
    R = {(0, 0): (3, 5, 7), (0, 1): (4, 6, 14), (1, 0): (3, 5, 6), (1, 1): (4, 6, 12)}
    for wname in ([(0, 0), (1, 0)], [(0, 0), (0, 0), (0, 1)], [(1, 0), (0, 0), (0, 0), (1, 1), (0, 0)]):
        w = [R[x] for x in wname]
        Q = sum(x[0] for x in w); D = sum(x[1] for x in w); Dl = 2**D - 3**Q
        assert Dl > 0 and Dl % 3 != 0
        Rm = {k: (q, d, J * Dl) for k, (q, d, J) in R.items()}
        ys = cycle_values([Rm[x] for x in wname], None)
        assert all(y.denominator == 1 for y in ys)
        letters = list(Rm.values())
        out = []
        for N in (20, 40, 80):
            out.append(bb(N, letters, int(max(ys)) + 1)[0])
        print("   word %s: Delta = %d, integral cycle values %s ; L3'(20,40,80) = %s"
              % (wname, Dl, [int(y) for y in ys], out), flush=True)
