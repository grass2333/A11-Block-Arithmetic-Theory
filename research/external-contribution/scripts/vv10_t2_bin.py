"""V10 task 2: Lemma BIN.
(a) constants;  (b) EXHAUSTIVE adversarial check over all N prime to 6 with s(N) := |<2,3> in (Z/N)^*| <= S
    via Hermite normal form of Lambda_N = {(e,f): 2^e == 3^f mod N}: basis (o,0), (e0,k), covol o*k = s(N);
    every such N divides G(o,k,e0) = gcd(2^o - 1, 2^e0 - 3^k) (3-part removed), and Lambda_G contains that lattice.
    So max over triples of ln G / sqrt(o k) = max over N (s(N) <= S) of ln N / sqrt(s(N)), and since any pair
    (D,Q),(E,F) in Lambda_N has det a multiple of s(N), Lemma BIN for N <=> ln N < c sqrt(s(N)) suffices.
(c) direct box of pairs (D,Q),(E,F), including mixed-sign binomials 2^a 3^b - 1;
(d) cyclotomic det = 0 case formula."""
import math, sys, time
from math import gcd, log, sqrt
from decimal import Decimal, getcontext

getcontext().prec = 40
l2 = Decimal(2).ln(); l3 = Decimal(3).ln()
c_true = (4 * l2 * l3 / 3).sqrt()
print("(a) sqrt(4 ln2 ln3/3) =", c_true, "; /ln2 =", c_true / l2)
print("    E1 uses 1.0076 (< true constant?)", Decimal('1.0076') < c_true, "; 1.4537 < true/ln2?", Decimal('1.4537') < c_true / l2)
C = float(c_true)

def strip3(n):
    while n % 3 == 0 and n > 0: n //= 3
    return n

S = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
t0 = time.time()
P2 = [None] + [(1 << o) - 1 for o in range(1, S + 1)]
P3 = [3 ** k for k in range(0, S + 1)]
best = []
viol = 0; ntrip = 0
for k in range(1, S + 1):
    for o in range(1, S // k + 1):
        M = P2[o]
        for e0 in range(o):
            G = gcd(M, abs((1 << e0) - P3[k]))
            G = strip3(G)
            ntrip += 1
            if G <= 1: continue
            r = log(G) / sqrt(o * k)
            if r >= C: viol += 1
            if len(best) < 12 or r > best[-1][0]:
                best.append((r, G, o, k, e0)); best.sort(reverse=True); best = best[:12]
print("(b) S =", S, "triples", ntrip, "violations of ln N < 1.00764 sqrt(s(N)):", viol, "time %.1fs" % (time.time() - t0))
for r, G, o, k, e0 in best:
    print("    ratio %.4f  N=%d  s<=%d (o=%d,k=%d,e0=%d)" % (r, G, o * k, o, k, e0))

# (c) direct box
t0 = time.time()
vecs = []
for D in range(0, 61):
    for Q in range(0, 39):
        if D == 0 and Q == 0: continue
        vecs.append((D, Q, abs((1 << D) - 3 ** Q)))
maxr = 0; arg = None; bad = 0; n = 0
for a in range(len(vecs)):
    D, Q, x = vecs[a]
    if Q == 0: continue  # need value prime to 3 for at least one; we strip 3 anyway
    for b in range(a + 1, len(vecs)):
        E, F, y = vecs[b]
        det = abs(D * F - E * Q)
        if det == 0: continue
        g = strip3(gcd(x, y)); n += 1
        if g > 1:
            r = log(g) / sqrt(det)
            if r > maxr: maxr, arg = r, (D, Q, E, F, g, det)
            if r >= C: bad += 1
print("(c) box D,E<=60, Q,F<=38 (same-sign binomials): pairs", n, "violations", bad, "max ratio %.4f at" % maxr, arg,
      "time %.1fs" % (time.time() - t0))
# mixed sign: N | 2^D - 3^Q and N | 2^a 3^b - 1  (lattice vector (a,-b)), det = |D b + Q a|
maxr = 0; arg = None; bad = 0; n = 0
mix = [(a, b, (1 << a) * 3 ** b - 1) for a in range(1, 41) for b in range(1, 26)]
for D in range(1, 61):
    for Q in range(1, 39):
        x = abs((1 << D) - 3 ** Q)
        if x == 0: continue
        for (a, b, y) in mix:
            det = D * b + Q * a
            g = strip3(gcd(x, y)); n += 1
            if g > 1:
                r = log(g) / sqrt(det)
                if r > maxr: maxr, arg = r, (D, Q, a, b, g, det)
                if r >= C: bad += 1
print("    mixed-sign pairs", n, "violations", bad, "max ratio %.4f at" % maxr, arg)

# (d) cyclotomic: (D,Q) = n(d,q), (E,F) = m(d,q), gcd(d,q)=1
bad = 0; n = 0
for d in range(1, 14):
    for q in range(1, 10):
        if gcd(d, q) != 1: continue
        for nn in range(1, 12):
            for mm in range(1, 12):
                g1 = gcd(abs(2 ** (nn * d) - 3 ** (nn * q)), abs(2 ** (mm * d) - 3 ** (mm * q)))
                gg = gcd(nn, mm)
                n += 1
                if g1 != abs(2 ** (gg * d) - 3 ** (gg * q)): bad += 1
print("(d) cyclotomic gcd formula: cases", n, "failures", bad)
