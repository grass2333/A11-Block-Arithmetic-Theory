"""B5: branch-and-bound for L3(N) (Lemma TOP3, REPORT_B4 2.1) for a row alphabet.
Backward contracting tree: prepend letters (a,t); node state (Q, D, r), r = f_w(0) mod 3^N.
Child residue r' = r + 3^Q * J_a * 2^{-(D+d_a)}  (independent of t: J_a 2^t / 2^{d_a+t} = J_a/2^{d_a}).
Contracting test EXACT: 2^{D'} > 3^{Q'}  <=>  D' >= bitlength(3^{Q'}).
PRUNING: every leaf below a node of depth Q has residue == r (mod 3^Q), so its least positive residue mod 3^N is
>= rho_Q := least positive representative of r mod 3^Q.  Prune if rho_Q >= best.  rho_{Q'} is nondecreasing in t
(more digits fixed), and contraction is monotone in t, so the t-loop breaks at the first failure.
Result: if some leaf has least positive residue < Y, the exact L3(N) (= min) is returned; otherwise L3(N) >= Y is
certified (returned as (None, Y)).
usage: python -I b5_bb.py rows tmax N Y [N Y ...]     rows e.g. 0,1,2 ; tmax int or inf ; Y int or 'inf' (=3^N+1)"""
import sys, time

ROWS = {0: (3, 5, 7), 1: (3, 5, 6), 2: (8, 13, 2016)}

def L3bb(N, rows, tmax, Y):
    M = 3**N
    pow3 = [3**i for i in range(N + 1)]
    Dmax = 2 * N + 20
    inv2 = pow(2, -1, M)
    inv2p = [1] * (Dmax + 1)
    for i in range(1, Dmax + 1): inv2p[i] = inv2p[i - 1] * inv2 % M
    dmin = [pow3[i].bit_length() for i in range(N + 1)] + [10**9] * 40
    letters = [(a,) + ROWS[a] for a in rows]
    best = Y; bestw = None; nodes = 0
    stack = [(0, 0, 0, ())]
    while stack:
        Q, D, r, path = stack.pop()
        nodes += 1
        p3 = pow3[Q]
        for (a, q, d, J) in letters:
            r2 = (r + p3 * J * inv2p[D + d]) % M
            t = 0
            while True:
                if tmax is not None and t > tmax: break
                Q2 = Q + q + t; D2 = D + d + t
                if Q2 >= N:
                    if D2 < dmin_any(Q2): break       # not contracting; larger t only worse
                    rho = r2 if r2 > 0 else M
                    if rho < best:
                        best = rho; bestw = ((a, t), path)
                    break
                if D2 < dmin[Q2]: break
                m = pow3[Q2]
                rho = r2 % m
                if rho == 0: rho = m
                if rho >= best: break
                stack.append((Q2, D2, r2, ((a, t), path)))
                t += 1
    return best, bestw, nodes

_dm = {}
def dmin_any(Q):
    v = _dm.get(Q)
    if v is None:
        v = (3**Q).bit_length(); _dm[Q] = v
    return v

if __name__ == "__main__":
    rows = [int(x) for x in sys.argv[1].split(",")]
    tmax = None if sys.argv[2] == "inf" else int(sys.argv[2])
    args = sys.argv[3:]
    for i in range(0, len(args), 2):
        N = int(args[i]); Y = 3**N + 1 if args[i + 1] == "inf" else int(float(args[i + 1])) if 'e' in args[i + 1] else int(args[i + 1])
        t0 = time.time()
        b, w, n = L3bb(N, rows, tmax, Y)
        if w is None:
            print("rows %s tmax %s N = %d: NO leaf residue in [1, %d)  => L3(N) >= %d (%.4g)   nodes %d  %.1fs"
                  % (rows, tmax, N, Y, Y, Y, n, time.time() - t0), flush=True)
        else:
            fl = []; p = w
            while p: fl.append(p[0]); p = p[1]
            print("rows %s tmax %s N = %d: L3 = %d (%.4g)   nodes %d  %.1fs  word (far ... c1): %s"
                  % (rows, tmax, N, b, b, n, time.time() - t0, fl), flush=True)
