# vv6_orbit.py -- integer backward contracting orbits (exact): depth(y) = max Q_w over backward INTEGER paths ending at y
# with every suffix contracting (2^{D_w} > 3^{Q_w}).  Checks (i) y = 2,203,247,165 reaches depth >= 43;
# (ii) every y < L3(N) has depth < N (N = 9, 15) -- consistency of the tree minimum with integer orbits.
import sys
ROWS = [(3, 5, 7), (3, 5, 6), (8, 13, 2016)]

def depth(y, N, Q=0, D=0, path=()):
    """max Q (capped at N) and witness"""
    best = (Q, path)
    if Q >= N: return best
    for ai, (q, d, J) in enumerate(ROWS):
        n = 2 ** d * y - J            # 3^{q+t} y_prev = 2^t (2^d y - J)
        if n <= 0: continue
        t = 0
        while True:
            Q2, D2 = Q + q + t, D + d + t
            if not 2 ** D2 > 3 ** Q2: break
            if (2 ** t * n) % 3 ** (q + t) != 0: break     # v3 of 2^t n is v3(n): divisibility fails for larger t too
            z = (2 ** t * n) // 3 ** (q + t)
            r = depth(z, N, Q2, D2, ((ai, t, z),) + path)
            if r[0] > best[0]: best = r
            if best[0] >= N: return best
            t += 1
    return best

if __name__ == '__main__':
    y = 2203247165
    b = depth(y, 60)
    print('y = %d: backward contracting integer depth >= %d (cap 60); path (row,t,preimage), oldest first:' % (y, b[0]))
    print('  ', b[1])
    for N, L in ((9, 714), (15, 24728)):
        bad = [z for z in range(1, L) if depth(z, N)[0] >= N]
        print('N=%d: integers y < %d with depth >= N: %s ; depth(L3) = %d' % (N, L, bad[:10], depth(L, N)[0]))
