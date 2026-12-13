"""V10 task 4: exchange lemma, Theorem EX, Theorem HALF, Theorem AREA-2 (own code)."""
import sys, random, math
from itertools import product
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vv10_lib import *

rng = random.Random(40404)
CB = 1.00764  # corrected Lemma BIN constant (true value 1.0076375...)

# ---- block pool grouped by vec, to get A != B with vec A = vec B that are NOT permutations
pool = {}
for m in range(1, 5):
    for mp in range(1, 4):
        for ks in product(range(2, 6), repeat=mp):
            b = blk(m, list(ks)); pool.setdefault((b[0], b[1]), []).append(b)
multi = [v for v in pool.values() if len(set(v)) > 1]

def rand_AB():
    A = [rand_blk(rng, 4, 3, 5) for _ in range(rng.randint(1, 4))]
    mode = rng.random()
    if mode < 0.5:
        B = A[:]; rng.shuffle(B)
    else:  # replace letters by same-vec different-J letters
        B = []
        for l in A:
            g = pool.get((l[0], l[1]), [l])
            B.append(rng.choice(g))
        rng.shuffle(B)
    return A, B

# (1) exchange identity
bad = 0; n = 0; injbad = 0
for _ in range(4000):
    A, B = rand_AB()
    M = [rand_blk(rng) if rng.random() < 0.7 else rand_aff(rng) for _ in range(rng.randint(0, 4))]
    F, E, _ = comp(M + A)
    n += 1
    if Jw(A + M + B) - Jw(B + M + A) != (Jw(A) - Jw(B)) * (3 ** F - 2 ** E): bad += 1
    if A != B and Jw(A) == Jw(B): injbad += 1   # V5 injectivity (A11 blocks only)
print("(1) exchange identity: cases", n, "failures", bad, "| A!=B, vecA=vecB but J_A=J_B:", injbad)

# (2) J_l / 2^{D_l} < 1/2 for every A11 block (used in Gamma bound)
worst = max(b[2] / 2 ** b[1] for v in pool.values() for b in v)
print("(2) max J/2^D over", sum(len(v) for v in pool.values()), "blocks (m<=4, m'<=3, k<=5): %.6f (< 1/2 needed)" % worst)

# (3) HALF on w = M A M B (A11 blocks)
st = dict(tests=0, ident_bad=0, integral=0, cond=0, cond_implies_bad=0, cert=0, half_div_violation=0)
for _ in range(6000):
    A, B = rand_AB()
    if A == B: continue
    M = [rand_blk(rng, 4, 2, 4) for _ in range(rng.randint(0, 3))]
    w1 = M + A + M + B; w2 = M + B + M + A
    Q, D, W1 = comp(w1); W2 = Jw(w2); Dl = 2 ** D - 3 ** Q
    if Dl <= 0: continue
    st['tests'] += 1
    F, E, _ = comp(M + A); DM = vecw(M)[1] if M else 0
    dJ = Jw(A) - Jw(B)
    # Delta = (2^E - 3^F)(2^E + 3^F)
    if Dl != (2 ** E - 3 ** F) * (2 ** E + 3 ** F): st['ident_bad'] += 1
    if (W1 - W2) * (2 ** E + 3 ** F) != -(2 ** DM) * dJ * Dl: st['ident_bad'] += 1
    integ = (W1 % Dl == 0)
    if integ:
        st['integral'] += 1
        if dJ % (2 ** E + 3 ** F) != 0: st['half_div_violation'] += 1
    Gam = max(Jw(A), Jw(B)) / 2 ** vecw(A)[1]
    lamMA = F * math.log2(3) - E
    if Gam < 2 ** DM * (1 + 2 ** lamMA):
        st['cond'] += 1
        if not (0 < abs(dJ) < 2 ** E + 3 ** F): st['cond_implies_bad'] += 1
    if dJ % (2 ** E + 3 ** F) != 0: st['cert'] += 1
print("(3) HALF:", st)

# (4) Theorem EX on binary row-0/1 words: find all rotation pairs reading V A M B / V B M A, |A|=|B|
def find_exchanges(cw):
    p = len(cw); R = [tuple(cw[i:] + cw[:i]) for i in range(p)]
    out = []
    for i in range(p):
        for j in range(p):
            if i == j: continue
            ri, rj = R[i], R[j]
            v = 0
            while v < p and ri[v] == rj[v]: v += 1
            Si, Sj = ri[v:], rj[v:]
            L = len(Si)
            for la in range(1, L // 2 + 1):
                lm = L - 2 * la
                A_, M_, B_ = Si[:la], Si[la:la + lm], Si[la + lm:]
                if A_ != B_ and sorted(A_) == sorted(B_) and Sj == B_ + M_ + A_:
                    out.append((i, j, ri[:v], A_, M_, B_))
    return out

for a in (0, 1):
    x = rowl(a, 0); y = rowl(a, 1); L = lambda s: [x if c == 0 else y for c in s]
    st = dict(words=0, with_exch=0, pairs=0, ident_bad=0, det0=0, detnz=0, bin_bad=0, ex_cert=0, integral=0,
              ex_formula_cert=0, ex_formula_wrong=0)
    for p in range(3, 13):
        seen = set()
        for wt in product((0, 1), repeat=p):
            wl = list(wt); R = [tuple(wl[i:] + wl[:i]) for i in range(p)]
            cw = min(R)
            if cw in seen: continue
            seen.add(cw)
            if len(set(R)) < p: continue
            word = L(cw); Q, D, W = comp(word); Dl = 2 ** D - 3 ** Q
            if Dl <= 0: continue
            st['words'] += 1
            ex = find_exchanges(list(cw))
            if ex: st['with_exch'] += 1
            if W % Dl == 0: st['integral'] += 1
            for (i, j, V, A_, M_, B_) in ex:
                st['pairs'] += 1
                Wi = Jw(L(list(cw[i:] + cw[:i]))); Wj = Jw(L(list(cw[j:] + cw[:j])))
                F, E, _ = comp(L(list(M_ + A_))); DV = vecw(L(list(V)))[1] if V else 0
                dJ = Jw(L(list(A_))) - Jw(L(list(B_)))
                if Wi - Wj != 2 ** DV * dJ * (3 ** F - 2 ** E): st['ident_bad'] += 1
                g = gcd(Dl, abs(2 ** E - 3 ** F)); det = abs(D * F - E * Q)
                if det == 0: st['det0'] += 1
                else:
                    st['detnz'] += 1
                    if math.log(g) >= CB * math.sqrt(det): st['bin_bad'] += 1
                    # E1 formula (i): D - ell > log2|dJ| + 1.4537 sqrt(det)  =>  Delta > g |dJ|
                    lhs = math.log2(Dl)          # = D - ell
                    if lhs > math.log2(abs(dJ)) + 1.45372 * math.sqrt(det):
                        st['ex_formula_cert'] += 1
                        if not Dl > g * abs(dJ): st['ex_formula_wrong'] += 1
                if dJ % (Dl // g) != 0: st['ex_cert'] += 1
    print("(4) EX row", a, st)

# (5) AREA-2: rows 0,1,2, all primitive binary words p <= PM, ALL rotation pairs with column-area exactly 2
PM = int(sys.argv[1]) if len(sys.argv) > 1 else 13
for a in (0, 1, 2):
    x = rowl(a, 0); y = rowl(a, 1); L = lambda s: [x if c == 0 else y for c in s]
    Xxy = Jw([x, y]) - Jw([y, x]); c = abs(x[1] * y[0] - x[0] * y[1])
    st = dict(words=0, area2_pairs=0, ident_bad=0, plus=0, minus=0, det0=0, bin_bad=0, det_formula_bad=0,
              cert_fail=0, integral=0, mixed_sign=0, ineq_holds=0, ineq_implies_bad=0)
    for p in range(3, PM + 1):
        seen = set()
        for wt in product((0, 1), repeat=p):
            wl = list(wt); R = [wl[i:] + wl[:i] for i in range(p)]
            cw = min(R)
            if tuple(cw) in seen: continue
            seen.add(tuple(cw))
            if len(set(map(tuple, R))) < p: continue
            n0 = cw.count(0); n1 = p - n0
            if n0 == 0 or n1 == 0: continue
            Q, D, W = comp(L(cw)); Dl = 2 ** D - 3 ** Q
            if Dl <= 0: continue
            st['words'] += 1
            if W % Dl == 0: st['integral'] += 1
            h0 = heights(cw)
            for k in range(1, p):
                rk = cw[k:] + cw[:k]; hk = heights(rk)
                sq = []
                for col in range(n0):
                    lo, hi = sorted((h0[col], hk[col])); s = 1 if h0[col] < hk[col] else -1  # cw below => +
                    for b in range(lo, hi): sq.append((col, b, s))
                if len(sq) != 2: continue
                st['area2_pairs'] += 1
                P = sum(s * 2 ** (x[1] * col + y[1] * b) * 3 ** (x[0] * (n0 - 1 - col) + y[0] * (n1 - 1 - b)) for col, b, s in sq)
                Wk = Jw(L(rk))
                if W - Wk != Xxy * P: st['ident_bad'] += 1
                (c1, b1, s1), (c2, b2, s2) = sq
                da, db = c2 - c1, b2 - b1
                e = x[1] * da + y[1] * db; f = x[0] * da + y[0] * db
                if e * f < 0: st['mixed_sign'] += 1
                plus = (s1 == s2); st['plus' if plus else 'minus'] += 1
                det = abs(D * f - Q * e) * (2 if plus else 1)
                if abs(D * f - Q * e) != c * abs(n0 * db - n1 * da): st['det_formula_bad'] += 1
                N = Dl // gcd(Dl, Xxy)
                if P % N == 0: st['cert_fail'] += 1
                if det == 0: st['det0'] += 1; continue
                gN = gcd(N, abs(P))
                if gN > 1 and math.log(gN) >= CB * math.sqrt(det): st['bin_bad'] += 1
                # E1 inequality (with sqrt(2c) p): ln Delta > ln|X|_6 + C sqrt(2c) p  => certificate
                if math.log(Dl) > math.log(free6(Xxy)) + CB * math.sqrt(2 * c) * p:
                    st['ineq_holds'] += 1
                    if P % N == 0: st['ineq_implies_bad'] += 1
    print("(5) AREA-2 row", a, "X=", Xxy, "c=", c, st)
