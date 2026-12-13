# vv6_top3.py -- V6 independent computation of L3(N): min over the backward contracting tree of the least
# positive integer == f_w(0) (mod 3^N).   Exact integers only:
#   contracting  <=>  sum_w g > 0  <=>  2^{D_w} > 3^{Q_w}  <=>  D_w >= dmin(Q_w) := bitlength(3^{Q_w}) (Q_w >= 1).
# Letters (a,t): (Q,D,J) = (q_a+t, d_a+t, J_a 2^t), J_a/2^{D} = J_a/2^{d_a} independent of t.
# Prepending l to w:  f_{lw}(0) = f_w(J_l/2^{D_l}) = f_w(0) + 3^{Q_w} J_a / 2^{D_w + d_a}.
# usage: python -I vv6_top3.py rows tmax N1 N2 ...
import sys, time

ROWS = {0: (3, 5, 7), 1: (3, 5, 6), 2: (8, 13, 2016)}

def L3(N, rows, tmax):
    M = 3 ** N
    inv2 = pow(2, -1, M)
    QMAX = N + 64
    dmin = [1] + [(3 ** Q).bit_length() for Q in range(1, QMAX + 1)]
    p3 = [pow(3, Q, M) for Q in range(QMAX + 1)]
    i2p = [pow(inv2, D, M) for D in range(4 * QMAX + 64)]
    letters = [(a,) + ROWS[a] for a in rows]
    best = [M + 1, None]
    cnt = [0, 0]
    sys.setrecursionlimit(10000)
    def rec(Q, D, r, path):
        cnt[0] += 1
        for (a, q, d, J) in letters:
            rr = (r + p3[Q] * J * i2p[D + d]) % M
            tcut = N - Q - q
            if tcut < 0: tcut = 0
            tm = tcut if tmax is None else min(tcut, tmax)
            for t in range(tm + 1):
                Q2 = Q + q + t; D2 = D + d + t
                if D2 < dmin[Q2]:
                    break            # D2 - dmin(Q2) is nonincreasing in t
                if Q2 >= N:
                    cnt[1] += 1
                    v = rr if rr > 0 else M
                    if v < best[0]:
                        best[0] = v; best[1] = [(a, t)] + path
                else:
                    rec(Q2, D2, rr, [(a, t)] + path)
    rec(0, 0, 0, [])
    return best[0], best[1], cnt[0], cnt[1]

if __name__ == '__main__':
    rows = [int(x) for x in sys.argv[1].split(',')]
    tmax = None if sys.argv[2] == 'inf' else int(sys.argv[2])
    for N in [int(x) for x in sys.argv[3:]]:
        t0 = time.time()
        v, path, ni, nl = L3(N, rows, tmax)
        print('rows %s tmax %s N=%d: L3=%d (%.4g) internal=%d leaves=%d time=%.1fs path(earliest first)=%s'
              % (rows, tmax, N, v, v, ni, nl, time.time() - t0, path), flush=True)
