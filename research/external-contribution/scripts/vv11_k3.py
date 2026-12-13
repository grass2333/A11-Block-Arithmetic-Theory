"""vv11_k3.py -- V11: Corollary K3.  (a) enumeration of k=2,3 permutations, single-cycle integer IETs, irreducibility,
rotation / ghost-rotation representation; (b) Theorem ROT on (321) ghost rotations with random A11 letters;
(c) arithmetic of the uniform form."""
import sys, os, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import gcd, log2
from vv11_lib import *
import vv11_rot as R

def iet(lengths, bot):
    """lengths n_a (top order a=0..k-1), bot = order of the image intervals (list of letters).
    returns T as list, letter of x."""
    k = len(lengths); p = sum(lengths)
    tstart = [sum(lengths[:a]) for a in range(k)]
    bstart = {}; c = 0
    for a in bot: bstart[a] = c; c += lengths[a]
    T = [0] * p; let = [0] * p
    for a in range(k):
        for x in range(tstart[a], tstart[a] + lengths[a]):
            T[x] = x - tstart[a] + bstart[a]; let[x] = a
    return T, let

def single_cycle(T):
    p = len(T); x = 0
    for i in range(1, p + 1):
        x = T[x]
        if x == 0: return i == p
    return False

def irreducible(bot):
    k = len(bot)
    return not any(set(bot[:j]) == set(range(j)) for j in range(1, k))

def main():
    out = []
    # (a) enumeration
    for k in (2, 3):
        for bot in itertools.permutations(range(k)):
            nsc = 0; nrot = 0; nghost = 0; ntot = 0
            for ls in itertools.product(range(1, 15 if k == 3 else 40), repeat=k):
                T, let = iet(list(ls), list(bot))
                p = len(T)
                ntot += 1
                if not single_cycle(T): continue
                nsc += 1
                # is T a rotation x -> x + s mod p ?
                s = T[0] % p
                if all(T[x] == (x + s) % p for x in range(p)): nrot += 1
                if k == 3 and list(bot) == [2, 1, 0]:
                    n1, n2, n3 = ls; M = p + n2; sr = n2 + n3
                    assert gcd(sr, M) == 1
                    lab = lambda x: 0 if x < n1 else (1 if x < n1 + n2 else (2 if x < p else None))
                    # ghost-rotation coding from 0 vs IET coding from 0
                    x = 0; wr = []
                    for t in range(M):
                        wr.append(lab(x)); x = (x + sr) % M
                    y = 0; wi = []
                    for t in range(p):
                        wi.append(let[y]); y = T[y]
                    if [c for c in wr if c is not None] == wi: nghost += 1
                    # first-return check: R-orbit restricted to [0,p) = T
                    pts = [(t * sr) % M for t in range(M)]
                    seq = [z for z in pts if z < p]
                    if any(T[seq[i]] != seq[(i + 1) % p] for i in range(p)): nghost -= 10 ** 6
            # also: gcd condition vs single cycle for (321)
            out.append('k=%d bot=%s irreducible=%s  single-cycle %d/%d  rotations %d  ghost-rot ok %d'
                       % (k, ''.join('ABC'[a] for a in bot), irreducible(bot), nsc, ntot, nrot, nghost))
    for l in out: print(l)
    # (321) gcd criterion
    bad = 0
    for n1 in range(1, 25):
        for n2 in range(1, 25):
            for n3 in range(1, 25):
                T, _ = iet([n1, n2, n3], [2, 1, 0])
                if single_cycle(T) != (gcd(n1 + n2, n2 + n3) == 1): bad += 1
    print('(321): single cycle <=> gcd(n1+n2,n2+n3)=1 failures:', bad)
    # (b) Theorem ROT on (321) ghost rotations and on CAB / BCA rotations
    rng = random.Random(3210)
    for kind in ('321', 'CAB', 'BCA', 'k2'):
        stats = dict(n=0, nonprim=0, heights_impl=0, ROT2_f=0, MINfail=0, FACTH_eq=0, FACTH_nu=0, FACTH_theta=0,
                     FACTH_rot=0, neg_drift_seen=0, ROT1_shift=0, ROT1_defect_not_at_boundary=0, ROT1_count=0,
                     defects_eq_r=0, ROT2=0, ROT2_set=0, ROT3=0, ROT3_wrap=0, rot3_needs_2Var=0, rot3_slack_min=1e300,
                     stretch_count=0, partner_ghost=0, same_pos=0, V_too_long=0, V_not_repeat=0, DV=0, h1=0, h2=0,
                     h2wrap=0, rec_step=0, hyp=0, THM_VIOL=0, THM_VIOL2=0, cert=0, maxratio=0.0, int_tested=0,
                     INTEGRAL=0, INTEGRAL_but_cert=0)
        varbad = 0
        while stats['n'] < 700:
            big = rng.random() < 0.4
            hi = 250 if big else 25
            pick = rand_letter_mild if big else rand_letter
            if kind == '321':
                n1, n2, n3 = (rng.randint(1, hi) for _ in range(3))
                if gcd(n1 + n2, n2 + n3) != 1: continue
                p = n1 + n2 + n3; M = p + n2; s = n2 + n3
                starts = [0, n1, n1 + n2, p]
                L = [pick(rng) for _ in range(3)]
                labs = L + [None]
            elif kind in ('CAB', 'BCA'):
                n1, n2, n3 = (rng.randint(1, hi) for _ in range(3))
                p = n1 + n2 + n3; M = p
                s = n3 if kind == 'CAB' else n2 + n3
                if gcd(s, M) != 1: continue
                starts = [0, n1, n1 + n2]; L = [pick(rng) for _ in range(3)]; labs = L
                # confirm it is the IET with that permutation
                T, _ = iet([n1, n2, n3], [2, 0, 1] if kind == 'CAB' else [1, 2, 0])
                assert all(T[x] == (x + s) % p for x in range(p))
            else:
                n1, n2 = rng.randint(1, 3 * hi), rng.randint(1, 3 * hi)
                p = n1 + n2; M = p; s = n2
                if gcd(s, M) != 1: continue
                starts = [0, n1]; L = [pick(rng) for _ in range(2)]; labs = L
                T, _ = iet([n1, n2], [1, 0]); assert all(T[x] == (x + s) % p for x in range(p))
            before = stats['n']
            R.analyse(M, s, starts, labs, stats, check_int=True)
            if stats['n'] > before:
                lm = [lam_i(b) for b in L]
                if kind == '321':
                    vf = abs(lm[0] - lm[1]) + abs(lm[1] - lm[2]) + abs(lm[2]) + abs(lm[0])
                elif kind == 'k2':
                    vf = 2 * abs(lm[0] - lm[1])
                else:
                    vf = abs(lm[0] - lm[1]) + abs(lm[1] - lm[2]) + abs(lm[2] - lm[0])
                # recompute Var as in analyse
                labof = {}
                act = []
                r = len(starts)
                lab_at = lambda x: labs[max(i for i in range(r) if starts[i] <= x)]
                Var = sum(abs((lam_i(lab_at(b)) if lab_at(b) else 0) - (lam_i(lab_at((b - 1) % M)) if lab_at((b - 1) % M) else 0))
                          for b in starts)
                if Var != vf: varbad += 1
        print(kind, {k: v for k, v in stats.items() if v not in (0,) or k in ('THM_VIOL', 'THM_VIOL2')}, 'Var-formula mismatches', varbad)
    # (c) uniform-form arithmetic
    th = THETA
    c4 = c_r(4); c3 = c_r(3); c2 = c_r(2)
    print('c_2, c_3, c_4 =', c2, c3, c4, '  13*c_4 =', 13 * c4, ' 2*c_4 =', 2 * c4, ' 17.8*c_4 =', 17.8 * c4)
    # max of Var/dmax for (321) with lambda_a in [-d, theta d]:  vertices
    best = 0
    for v in itertools.product((-1.0, th), repeat=3):
        l1, l2, l3 = v
        best = max(best, abs(l1 - l2) + abs(l2 - l3) + abs(l3) + abs(l1))
    print('(321): sup Var/dmax =', best, '= 4+2theta =', 4 + 2 * th, ' => 2Var+dmax <', (2 * best + 1), 'dmax;  c_4*(that) =', c4 * (2 * best + 1))
    best3 = 0
    for v in itertools.product((-1.0, th), repeat=3):
        l1, l2, l3 = v
        best3 = max(best3, abs(l1 - l2) + abs(l2 - l3) + abs(l3 - l1))
    print('CAB/BCA: sup Var/dmax =', best3, ' c_3*(2Var/d+1) =', c3 * (2 * best3 + 1), ';  k=2: c_2*(2*2(1+th)+1) =', c2 * (4 * (1 + th) + 1))
    # does  D >= 200 d + 31 log2 D + 274  imply  D >= c4 (2 log2 D + 17.8 + 13 d) ?  (report's chain)
    cex = None
    for d in range(3, 10 ** 6, 97):
        D = 200 * d + 31 * log2(200 * d) + 274
        D = float(int(D) + 1)
        while D < 200 * d + 31 * log2(D) + 274: D += 1
        if D < c4 * (2 * log2(D) + 17.8 + 13 * d):
            cex = (d, D); break
    print('report chain (13 dmax): first (dmax, D) with e.g.-form true but main form false:', cex)
    # corrected chain: Var < (4+2theta) dmax, both regimes
    d, D = cex
    print('   check of that point: e.g.-form lhs-rhs = %.3f ; report main form rhs-D = %.3f ; corrected main form D-rhs = %.3f'
          % (D - (200 * d + 31 * log2(D) + 274), c4 * (2 * log2(D) + 17.8 + 13 * d) - D,
             D - c4 * (2 * log2(D) + 17.8 + (2 * best + 1) * d)))
    print('corrected chain termwise: c4*(9+4th) = %.4f <= 200, 2c4 = %.4f <= 31, 17.8 c4 = %.4f <= 274'
          % (c4 * (2 * best + 1), 2 * c4, 17.8 * c4))
    # Rhin regime: L0 <= 14.3 log2 D - 1.4, D > 1.5e150510: D - 174.5 d >= 0.127 D >= c4*(14.3 log2 D) since log2 D tiny vs D
    print('Rhin regime: need 0.1275*D >= c4*14.3*log2 D for D>2^500000: lhs log2 = %.1f, rhs = %.1f'
          % (log2(0.1275) + 500000, log2(c4 * 14.3 * 500000)))

if __name__ == '__main__':
    main()
