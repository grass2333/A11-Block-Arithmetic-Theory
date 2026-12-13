"""V7 task 5: H2-gen (C4 sec. 5.1-5.3): random members, true psi and true R*, component bounds, margin claim;
D0 recomputation for a few alphabets."""
import sys, os, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv7_lib import *
from math import gcd, log2, floor

def christoffel(nx, ny):
    n = nx + ny
    return ['x' if (i + 1) * ny // n - i * ny // n == 0 else 'y' for i in range(n)]

def rot(lst, r):
    return lst[r:] + lst[:r]

def psi_of(lams):
    p = len(lams); best = 0.0
    for i in range(p):
        s = 0.0
        for L in range(1, p):
            s += lams[(i + L - 1) % p]
            if s > best:
                best = s
    return best

def true_Rstar(names, blocks):
    """max W*(V) over factors V at two positions whose rotations differ (maximal common extensions)."""
    p = len(names)
    rots = [tuple(names[i:] + names[:i]) for i in range(p)]
    best = 0.0
    for i in range(p):
        for j in range(i + 1, p):
            if rots[i] == rots[j]:
                continue
            L = 0
            while L < p and names[(i + L) % p] == names[(j + L) % p]:
                L += 1
            if L == 0:
                continue
            DV = sum(blocks[(i + t) % p][1] for t in range(L))
            lpre = 0.0; mx = 0.0
            for t in range(L):
                lpre += lam(blocks[(i + t) % p]); mx = max(mx, lpre)
            best = max(best, DV + mx)
    return best

def all_blocks(Dmax):
    out = []
    for D in range(3, Dmax + 1):
        for Q in range(2, D):
            for sh, t in blocks_vec(Q, D):
                out.append((sh, t))
    return out

def make_super(rng, A):
    """random U: single block or rotation of Christoffel word over two distinct blocks (coprime counts)."""
    if rng.random() < 0.25:
        x = rng.choice(A)
        return [x]
    while True:
        x, y = rng.sample(A, 2)
        nx, ny = rng.randint(1, 6), rng.randint(1, 6)
        if gcd(nx, ny) == 1:
            break
    c = christoffel(nx, ny)
    c = rot(c, rng.randrange(len(c)))
    return [x if ch == 'x' else y for ch in c]

def member(rng, A):
    for _ in range(500):
        U = make_super(rng, A); V = make_super(rng, A)
        nU, nV = rng.randint(1, 6), rng.randint(1, 6)
        if gcd(nU, nV) != 1:
            continue
        if U + V == V + U:
            continue
        c = christoffel(nU, nV); c = rot(c, rng.randrange(len(c)))
        w = []
        for ch in c:
            w += U if ch == 'x' else V
        blocks = [t for _, t in w]
        Q, D, _ = compose(blocks)
        if (1 << D) <= 3 ** Q:
            continue
        names = [sh for sh, _ in w]
        if len(set(tuple(names[i:] + names[:i]) for i in range(len(names)))) != len(names):
            continue   # non-primitive
        return U, V, nU, nV, c, w
    return None

def lamX(X):
    return sum(lam(t) for _, t in X)

def betastar(X):
    ls = sorted(set(lam(t) for _, t in X))
    if len(ls) == 2 and ls[0] < 0 < ls[1]:
        return ls[1] - ls[0]
    return 0.0

def psi_super_val(c, u, v):
    vals = [u if ch == 'x' else v for ch in c]
    return psi_of(vals)

def run(seed, n):
    rng = random.Random(seed)
    stats = dict(members=0, viol_margin=0, viol_psi51=0, viol_psisup=0, viol_Rlow=0, opp_sign=0)
    minratio = 1e9; minmargin_overD = 1e9
    allb = all_blocks(12)
    for it in range(n):
        dm = rng.choice([5, 6, 8, 10, 12])
        pool = [b for b in allb if b[1][1] <= dm]
        A = rng.sample(pool, rng.randint(2, 4))
        if all(lam(t) > 0 for _, t in A):
            A.append(rng.choice([b for b in pool if lam(b[1]) < 0]))
        m = member(rng, A)
        if m is None:
            continue
        U, V, nU, nV, c, w = m
        names = [sh for sh, _ in w]; blocks = [t for _, t in w]
        lams = [lam(t) for t in blocks]
        D = sum(t[1] for t in blocks)
        lA = [lam(t) for _, t in A]
        dmax = max(t[1] for _, t in A)
        betaA = (max(lA) - min(lA)) if (max(lA) > 0 > min(lA)) else 0.0
        cA = 2 * dmax + max(0.0, max(lA)) + betaA
        ps = psi_of(lams)
        R = true_Rstar(names, blocks)
        u, v = lamX(U), lamX(V)
        psup = psi_super_val(c, u, v)
        stats['members'] += 1
        if u > 0 > v or v > 0 > u:
            stats['opp_sign'] += 1
        # 5.1
        if ps > 2 * max(betastar(U), betastar(V)) + psup + 1e-9:
            stats['viol_psi51'] += 1
        # psi_super bounds
        if not (psup < abs(u - v) + 1e-12 or u == v):
            stats['viol_psisup'] += 1
        if u <= 0 and v <= 0 and psup > 1e-12:
            stats['viol_psisup'] += 1
        if u > 0 > v or v > 0 > u:
            (uu, nn, mm) = (u, nU, nV) if u > 0 else (v, nV, nU)
            bnd = uu if nn == 1 else (2 * uu if (nn == 2 and mm == 1) else (4 * uu / 3 if nn == 2 else nn * uu))
            if psup > bnd + 1e-9:
                stats['viol_psisup'] += 1
        # 5.2 lower bounds
        DU = sum(t[1] for _, t in U); DV_ = sum(t[1] for _, t in V)
        RK = D - DU - DV_
        def RX(X):
            pX = len(X)
            if pX == 1:
                return 0.0
            L = (pX - 1) // 2
            Dbar = sum(t[1] for _, t in X) / pX
            dX = max(t[1] for _, t in X) - min(t[1] for _, t in X)
            muX = lamX(X) / pX
            ls = [lam(t) for _, t in X]
            bX = max(ls) - min(ls)
            return L * Dbar - dX + max(0.0, L * muX - bX)
        Rlow = max(RK, RX(U), RX(V))
        if R < Rlow - 1e-9:
            stats['viol_Rlow'] += 1
        marg = R - ps - (0.04 * D - 2 * betaA - cA)
        if marg < -1e-9:
            stats['viol_margin'] += 1
            print("MARGIN VIOLATION", nU, nV, len(U), len(V), D, R, ps, betaA, cA)
        minmargin_overD = min(minmargin_overD, (R - ps + 2 * betaA + cA) / D)
    return stats, minmargin_overD

if __name__ == "__main__":
    st, mm = run(int(sys.argv[1]), int(sys.argv[2]))
    print(st, "min (R*-psi+2beta_A+c_A)/D = %.4f (claim >= 0.04)" % mm)
