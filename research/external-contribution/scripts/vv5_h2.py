"""V5 task 2: Theorem H2 box enumeration (own code).
usage: python -I vv5_h2.py MB PB samekeys(0/1) tag
Counts parameter sets (a,p1,T1),(b,p2,T2),nU,nV with keys kU<kV (C3 convention) [+ same-key pairs if samekeys=1],
gcd(nU,nV)=1, nU,nV>=1, p<=PB, Delta>0; applies the instance criterion with exact eps; exact Delta|W check of all
rotations of U and V for every failing set."""
import sys, os, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv5_lib import *
from math import log, gcd, expm1

LN2 = log(2); LN3 = log(3)

def chris(a, p1, T1):
    return [row_block(a, c) for c in mech(p1, T1)]

def superword(U, V, nU, nV):
    n = nU + nV; w = []
    for i in range(n):
        w += V if ((i + 1) * nV) // n - (i * nV) // n else U
    return w

def main(MB, PB, samekeys, tag):
    t0 = time.time()
    keys = []
    info = {}
    for a in (0, 1, 2):
        for p1 in range(1, MB + 1):
            for T1 in range(p1 + 1):
                k = (a, p1, T1)
                q, d, _ = ROWS[a]
                DU = p1 * d + T1; QU = p1 * q + T1
                info[k] = (DU, QU, QU * LOG2_3 - DU, d * ((p1 - 1) // 2))
                keys.append(k)
    keys.sort()
    ncomb = nfail = nexact = nint = nnonprim = 0
    nfail_same = ncomb_same = 0
    fails = []
    for iu, kU in enumerate(keys):
        DU, QU, u, RU = info[kU]; a, p1, T1 = kU
        for kV in keys[iu if samekeys else iu + 1:]:
            same = (kV == kU)
            DV, QV, v, RV = info[kV]; b, p2, T2 = kV
            if p1 + p2 > PB:
                continue
            jb = 0.2461 if (a == 2 or b == 2) else 7 / 32
            psi = 1.17 + 2 * max(u, v, 0.0) + abs(u - v)
            Rint = max(RU, RV)
            for nU in range(1, (PB - p2) // p1 + 1):
                for nV in range(1, (PB - nU * p1) // p2 + 1):
                    if gcd(nU, nV) != 1:
                        continue
                    if same and nU > nV:
                        pass
                    p = nU * p1 + nV * p2
                    D = nU * DU + nV * DV; Q = nU * QU + nV * QV
                    dl = D * LN2 - Q * LN3
                    if dl < 1e-9:
                        if dl < -1e-9 or 2 ** D <= 3 ** Q:
                            continue
                        Le = D - log2_int(2 ** D - 3 ** Q)
                    else:
                        Le = -log(-expm1(-dl), 2)
                    if same:
                        ncomb_same += 1
                    else:
                        ncomb += 1
                    R = max(D - DU - DV, Rint)
                    if R >= log(jb * p, 2) + psi + Le + 1e-6:
                        continue
                    if same:
                        nfail_same += 1
                    else:
                        nfail += 1
                    fails.append((kU, kV, nU, nV))
                    U0 = chris(a, p1, T1); V0 = chris(b, p2, T2)
                    for ru in range(p1):
                        for rv in range(p2):
                            U = U0[ru:] + U0[:ru]; V = V0[rv:] + V0[:rv]
                            if same and U == V:
                                continue
                            w = superword(U, V, nU, nV)
                            nexact += 1
                            if not is_primitive(w):
                                nnonprim += 1
                            Dl, W, _, _ = Delta_W(w)
                            assert Dl > 0
                            if W % Dl == 0:
                                nint += 1
                                print("INTEGRAL", kU, kV, nU, nV, ru, rv)
    res = dict(MB=MB, PB=PB, combos_distinct_keys=ncomb, failing_distinct=nfail, combos_same_key=ncomb_same,
               failing_same_key=nfail_same, exact_words=nexact, nonprimitive_words=nnonprim, integral=nint,
               secs=round(time.time() - t0, 1))
    print(res)
    with open(os.path.join(os.makedirs(os.path.join('.work', 'ext7'), exist_ok=True) or os.path.join('.work', 'ext7'), "vv5_h2_%s.txt" % tag), "w") as f:
        f.write(repr(res) + "\n")
        for x in fails:
            f.write(repr(x) + "\n")

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
