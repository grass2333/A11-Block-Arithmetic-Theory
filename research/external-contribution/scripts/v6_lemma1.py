"""V6: exact check of the reduction 'size method excludes => nonintegral' (A's Lemma 1 (a),(b),(c)):
  for every rotation c:  h W_c - J Delta = J A F_full(c)   and   F_full(c) = A^(r_c) F_c,
where W_c = Delta y_c (cycle started at c), F_c = extension6 F for the cut at defect c (own formula in v5).
Hence integral => Delta | J A^(r_c+1) F_c => Delta | j F_c (gcd(Delta,6)=1).  Random words, rows 0,1,2.
"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v5_cands as V

rng = random.Random(5)
H = {0: 5, 1: 5, 2: 1631}
n = bad = 0
for it in range(3000):
    row = rng.choice([0, 1, 2])
    A, b, J, j, lb = V.ROWS[row]
    p = rng.randint(2, 40)
    T = 0
    while b ** p * 2 ** (T + 1) > A ** p * 3 ** (T + 1):
        T += 1
    if T == 0:
        continue
    TT = rng.randint(1, T)
    w = [0] * p
    for _ in range(TT):
        w[rng.randrange(p)] += 1
    D = b ** p * 2 ** TT - A ** p * 3 ** TT
    for c in range(p):
        if not w[c]:
            continue
        wc = w[c:] + w[:c]
        Dw, W = V.W_of(wc, A, b, J)
        assert Dw == D
        r = 0
        while wc[p - 1 - r] == 0:
            r += 1
        Fc = V.exact_F(w, c, A, b)
        n += 1
        if H[row] * W - J * D != J * A * A ** r * Fc:
            bad += 1
            print("MISMATCH", row, w, c)
print("rotations checked", n, "mismatches", bad)
