"""V10 task 1: Identity 1.1 and Lemma EQUIV (own code).
Identity: 2^E (W_i - W_j) = (2^E - 3^F) W_i - Delta * J_{w[i,j)},  (E,F) = vec(w[i,j)) (cyclic window i..j-1).
EQUIV:   Delta | (W_i - W_j)  <=>  (Delta/g) | W_i,  g = gcd(Delta, 2^E - 3^F).
Also: (Delta/g) | W_i <=> (Delta/g) | W_k for all k (independence of the base point)."""
import sys, random
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vv10_lib import *

rng = random.Random(10101)

def window(w, i, j):
    p = len(w)
    out = []; t = i
    while t != j:
        out.append(w[t % p]); t = (t + 1) % p
    return out

def run(make_letter, ntests, tag):
    idbad = 0; eqbad = 0; pos = 0; neg = 0; basebad = 0; tests = 0
    for _ in range(ntests):
        p = rng.randint(2, 9)
        w = [make_letter() for _ in range(p)]
        Q, D, _ = comp(w)
        Dl = 2 ** D - 3 ** Q
        if Dl <= 0:
            continue
        Ws = [Jw(rot(w, i)) for i in range(p)]
        i = rng.randrange(p); j = rng.randrange(p)
        if i == j:
            continue
        S = window(w, i, j)
        F, E, JS = comp(S)
        tests += 1
        if 2 ** E * (Ws[i] - Ws[j]) != (2 ** E - 3 ** F) * Ws[i] - Dl * JS:
            idbad += 1
        g = gcd(Dl, abs(2 ** E - 3 ** F))
        lhs = (Ws[i] - Ws[j]) % Dl == 0
        rhs = Ws[i] % (Dl // g) == 0
        if lhs != rhs:
            eqbad += 1
        if lhs: pos += 1
        else: neg += 1
        # base point independence
        r = [Wk % (Dl // g) == 0 for Wk in Ws]
        if len(set(r)) != 1:
            basebad += 1
    print(tag, "tests", tests, "identity failures", idbad, "EQUIV failures", eqbad,
          "(Delta|X true:", pos, "false:", neg, ") base-point failures", basebad)

# general A11 blocks
run(lambda: rand_blk(rng), 4000, "A11 blocks:")
# small affine letters (small Delta => many positive cases for the <= direction)
run(lambda: (rng.randint(1, 3), rng.randint(2, 5), rng.randint(-30, 30)), 20000, "small affine:")
run(lambda: (rng.randint(1, 2), rng.randint(2, 4), rng.choice([1, 5, 7, 11, 13, -5])), 20000, "tiny affine:")
