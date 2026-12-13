"""V10 task 3: commutator covariance, Christoffel tree, B Theorem 1 / C2 via covariance."""
import sys, random
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vv10_lib import *

rng = random.Random(30303)

def X(U, V):
    return Jw(U + V) - Jw(V + U)

# (1) covariance on random words of random affine letters and A11 blocks
bad = 0; n = 0
for _ in range(3000):
    mk = (lambda: rand_blk(rng)) if rng.random() < 0.5 else (lambda: rand_aff(rng))
    Y = [mk() for _ in range(rng.randint(1, 4))]; Z = [mk() for _ in range(rng.randint(1, 4))]
    QY, DY = vecw(Y); QZ, DZ = vecw(Z)
    n += 1
    if X(Y, Y + Z) != 2 ** DY * X(Y, Z): bad += 1
    if X(Y + Z, Z) != 3 ** QZ * X(Y, Z): bad += 1
    # closed form X_{Y,Z} = J_Z h_Y - J_Y h_Z
    hY = 2 ** DY - 3 ** QY; hZ = 2 ** DZ - 3 ** QZ
    if X(Y, Z) != Jw(Z) * hY - Jw(Y) * hZ: bad += 1
print("(1) covariance + closed form: cases", n, "failures", bad)

# (2) Christoffel tree vs lower mechanical (Christoffel) word
def lower_christoffel(n0, n1):
    p = n0 + n1
    return [((t + 1) * n1) // p - (t * n1) // p for t in range(p)]   # 1 = y

bad = 0; n = 0
stack = [((0,), (1,), 0, 0, 0)]  # Y, Z as 0/1 tuples, exponents (a,b) with X_{Y,Z} = 2^a 3^b X_xy
tree = []
while stack:
    Y, Z, a, b, dep = stack.pop()
    tree.append((Y, Z, a, b))
    if dep < 13:
        stack.append((Y, Y + Z, a, b, dep + 1))  # X_{Y,YZ} = 2^{D_Y} X_{Y,Z}; exponent added later per letters
        stack.append((Y + Z, Z, a, b, dep + 1))
for (Y, Z, a, b) in tree:
    w = list(Y + Z); n0 = w.count(0); n1 = w.count(1)
    n += 1
    if w != lower_christoffel(n0, n1): bad += 1
print("(2) Christoffel tree nodes", n, "(depth <= 13): YZ != lower Christoffel word in", bad, "cases")
# completeness: every coprime (n0,n1) with n0+n1 <= 14 appears
cover = set((sum(1 for c in Y + Z if c == 0), sum(1 for c in Y + Z if c == 1)) for (Y, Z, a, b) in tree)
miss = [(i, j) for i in range(1, 14) for j in range(1, 14) if i + j <= 14 and gcd(i, j) == 1 and (i, j) not in cover]
print("    coprime count pairs n0+n1<=14 missing from tree:", miss)

# (3) X_{Y,Z} = 2^a 3^b X_xy for tree pairs, random affine letters and super-letters
bad = 0; n = 0
for _ in range(150):
    if rng.random() < 0.5:
        x = rand_aff(rng); y = rand_aff(rng)
    else:
        x = comp([rand_blk(rng) for _ in range(rng.randint(1, 3))]); y = comp([rand_blk(rng) for _ in range(rng.randint(1, 3))])
    Xxy = X([x], [y])
    if Xxy == 0: continue
    for (Y, Z, _, _) in rng.sample(tree, 40):
        if len(Y) + len(Z) > 40: continue
        Yw = [x if c == 0 else y for c in Y]; Zw = [x if c == 0 else y for c in Z]
        v = X(Yw, Zw); n += 1
        if v % Xxy != 0: bad += 1; continue
        r = v // Xxy
        if r < 0 or free6(r) != 1: bad += 1
print("(3) X_{Y,Z} = (positive {2,3}-unit) * X_xy on tree pairs: cases", n, "failures", bad)

# (4) B Theorem 1 numbers and gcd(Delta,W) | free6(X_xy) for Christoffel words of row letters, all p<=70, all T coprime
for a in (0, 1, 2):
    x = rowl(a, 0); y = rowl(a, 1)
    Xxy = X([x], [y])
    f6 = free6(Xxy)
    cnt = 0; bad = 0; integral = 0; gset = set()
    for p in range(2, 71):
        for T in range(1, p):
            if gcd(p, T) != 1: continue
            w = [x if c == 0 else y for c in lower_christoffel(p - T, T)]
            Q, D, W = comp(w); Dl = 2 ** D - 3 ** Q
            if Dl <= 0: continue
            cnt += 1
            g = gcd(Dl, W); gset.add(g)
            if f6 % g != 0: bad += 1
            if W % Dl == 0: integral += 1
    print("(4) row", a, "X_01 =", Xxy, "=", "free6", f6, "| words", cnt, "gcd fails", bad, "integral", integral, "gcd values", sorted(gset))

# (5) general affine / super letters: gcd(Delta, W) | free6(X_xy) for random Christoffel words
bad = 0; n = 0
for _ in range(1500):
    if rng.random() < 0.5:
        x = rand_aff(rng, 4, 7, 200); y = rand_aff(rng, 4, 7, 200)
    else:
        x = comp([rand_blk(rng, 3, 2, 3) for _ in range(rng.randint(1, 2))]); y = comp([rand_blk(rng, 3, 2, 3) for _ in range(rng.randint(1, 2))])
    p = rng.randint(2, 25); T = rng.randint(1, p - 1)
    if gcd(p, T) != 1: continue
    w = [x if c == 0 else y for c in lower_christoffel(p - T, T)]
    w = rot(w, rng.randrange(p))
    Q, D, W = comp(w); Dl = 2 ** D - 3 ** Q
    if Dl == 0 or Q == 0: continue
    Xxy = X([x], [y])
    if Xxy == 0: continue
    n += 1
    g = gcd(abs(Dl), W)
    if free6(Xxy) % g != 0: bad += 1
print("(5) general letters: gcd(Delta,W) | free6(X_xy): cases", n, "failures", bad)
