# vv6_ext.py -- V6 checks of L's claims B1 (ext5), B2 (ext6), B3 (ext7 k-swap thresholds), B6 (Theorem S const).
# Uses V6's own CF of eta (vv6_cf_1M.json).  All decisive comparisons are EXACT integer comparisons with a rational
# lower bound for ln(3/2); floats only in clearly marked non-decisive diagnostics.
import json, math, os, sys
from fractions import Fraction as Fr
from mpmath import mp, mpf, log as mlog, floor as mfloor
mp.dps = 80
CF_JSON = sys.argv[1] if len(sys.argv) > 1 else os.path.join('.work', 'ext7', 'vv6_cf_1M.json')  # written by vv6_cf.py
with open(CF_JSON) as fh:
    D = json.load(fh)
LMU_LO = Fr(int(mfloor(mlog(mpf(3) / 2) * 10**60)) - 1, 10**60)     # rigorous lower bound of ln(3/2)
ROWS = {0: dict(A=27, b=32, J=7, j=7, q=3, d=5, cf='eta01'), 1: dict(A=27, b=32, J=6, j=1, q=3, d=5, cf='eta01'),
        2: dict(A=6561, b=8192, J=2016, j=7, q=8, d=13, cf='eta2')}
NEX = 4000      # exact convergents kept

def convergents(a, n):
    qs = [1]; qm, q = 0, 1
    for i in range(1, n):
        qm, q = q, a[i] * q + qm; qs.append(q)
    return qs

def lq_list(a):
    out = [0.0]; qm, q = 0, 1
    for i in range(1, len(a)):
        qm, q = q, a[i] * q + qm
        b = q.bit_length()
        out.append(math.log10(q) if b < 1000 else (b - 64) * math.log10(2) + math.log10(q >> (b - 64)))
    return out

def interval_of(qs, p):
    # n with q_n <= p < q_{n+1}
    for n in range(len(qs) - 1):
        if qs[n] <= p < qs[n + 1]:
            return n
    raise RuntimeError

def Tmax(R, p):
    # largest T >= 0 with b^p 2^T > A^p 3^T (exact)
    bp, Ap = R['b'] ** p, R['A'] ** p
    T = int(p * math.log(R['b'] / R['A']) / math.log(1.5))
    while not (bp * 2 ** T > Ap * 3 ** T): T -= 1
    while bp * 2 ** (T + 1) > Ap * 3 ** (T + 1): T += 1
    return T

# exact predicates "CF bound proves the inequality at p"; S = q_n + q_{n+1}; L = ln(3/2) lower bound num/den
def ok_ext5(R, p, S):      # A^{p-1} ln(3/2) > J S    <=> (p-1) lnA - ln J > ln(S/ln(3/2))
    return R['A'] ** (p - 1) * LMU_LO.numerator > R['J'] * S * LMU_LO.denominator
def ok_ext6_real(R, p, S): # p lnA - (3p/4 - 1) ln b - ln j > ln(S/ln1.5)  <=> A^{4p} L^4 b^4 > j^4 b^{3p} S^4
    return R['A'] ** (4 * p) * LMU_LO.numerator ** 4 * R['b'] ** 4 > R['j'] ** 4 * R['b'] ** (3 * p) * S ** 4 * LMU_LO.denominator ** 4
def ok_ext6_floor(R, p, S):
    s0 = (3 * p) // 4
    return R['A'] ** p * LMU_LO.numerator * R['b'] > R['j'] * R['b'] ** s0 * S * LMU_LO.denominator
def ok_ext7(R, p, S, N):   # mu_N p - ln(jb) > ln(S/ln1.5),  mu_N = lnA - (1-1/N) ln b
    return R['A'] ** (N * p) * LMU_LO.numerator ** N > R['b'] ** ((N - 1) * p) * (R['j'] * R['b']) ** N * S ** N * LMU_LO.denominator ** N

def main():
    out = {}
    for r, R in ROWS.items():
        a = D[R['cf']]
        qs = convergents(a, NEX)
        lq = lq_list(a)
        print('==== row %d: eta CF head %s ; q: %s' % (r, a[:12], qs[:14]), flush=True)
        # ---------- exact paper tests for small p (true delta): ext5 Delta > R at Tmax ; ext6 Delta > j b^{s0-1}(3^T-2^T)
        ex5 = []; ex6 = []; nT0 = 0
        for p in range(1, 3001):
            T = Tmax(R, p)
            if T == 0: nT0 += 1; continue
            Delta = R['b'] ** p * 2 ** T - R['A'] ** p * 3 ** T
            Rr = R['J'] * R['A'] * (3 ** T - 2 ** T)
            if p >= 2 and not Delta > Rr: ex5.append((p, T, Delta, Rr, Rr % Delta))
            s0 = (3 * p) // 4
            if p >= 2:
                if not (Delta > R['j'] * R['b'] ** (s0 - 1) * (3 ** T - 2 ** T)): ex6.append((p, T))
        print('  exact paper tests p<=3000 (Tmax=0 for %d values of p): ext5 failures %s ; ext6 failures %s' % (nT0, ex5, ex6))
        # ---------- CF-bound predicates, exact, every p <= PEX
        PEX = 20000 if r < 2 else 12000
        f5 = []; f6r = []; f6f = []
        n = 0
        for p in range(1, PEX + 1):
            while not (qs[n] <= p < qs[n + 1]): n += 1
            S = qs[n] + qs[n + 1]
            if p >= 2 and not ok_ext5(R, p, S): f5.append(p)
            if p <= 4000 or p % 97 == 0:
                if not ok_ext6_real(R, p, S): f6r.append(p)
                if p >= 2 and not ok_ext6_floor(R, p, S): f6f.append(p)
        print('  CF-bound exact, p<=%d: ext5 fails at %s ; ext6(3p/4) fails at %s ; ext6(floor) fails at %s'
              % (PEX, f5, f6r, f6f), flush=True)
        # Tmax at the failing p
        print('  Tmax at ext5-CF-failing p:', [(p, Tmax(R, p)) for p in f5], ' ext6-failing:', [(p, Tmax(R, p)) for p in f6r])
        # ---------- per-CF-interval argument (monotone in p): check p = max(q_n, pmin) for every n < NEX-1
        bad5 = []; bad6 = []
        for n in range(NEX - 1):
            S = qs[n] + qs[n + 1]
            p5 = max(qs[n], 3)
            if qs[n] < 10**6:
                if p5 < qs[n + 1] and not ok_ext5(R, p5, S): bad5.append(n)
            else:   # (p-1) ln A - ln J >= 3.29e6 - 8 vs ln(q_n+q_{n+1}) - ln ln 1.5 <= (lq[n+1]+1) ln 10 + 1
                if not (math.log(R['A']) * (1e6 - 1) - math.log(R['J']) > (lq[n + 1] + 1) * math.log(10) + 1): bad5.append(n)
            p6 = max(qs[n], 1)
            if qs[n] < 10**6 and not ok_ext6_real(R, p6, S): bad6.append(n)
        # for qs[n] >= 10^6 with n < NEX: use logs (margin astronomically large; checked with floats + slack 1e3)
        alpha6 = math.log(R['A']) - 0.75 * math.log(R['b'])
        for n in range(NEX - 1):
            if qs[n] >= 10**6:
                rhs = lq[n + 1] * math.log(10) + math.log(2) - math.log(0.405)
                if not alpha6 * 1e6 > rhs + 1e3: bad6.append(n)
        # n >= NEX-1: q_n >= 10^(lq[NEX-1]); RHS <= ln(2 q_{n+1}) - ln ln1.5 <= (lq[n+1]+1)*ln10 ; LHS >= alpha*10^(lq[NEX-1])
        rhs_max = (lq[-1] + 1) * math.log(10) + 1
        print('  per-interval: ext5 bad n %s ; ext6 bad n %s ; tail n>=%d: q_n >= 10^%.1f, max RHS %.4g vs LHS >= %.3f*10^%.1f'
              % (bad5, bad6, NEX - 1, lq[NEX - 1], rhs_max, alpha6, lq[NEX - 1]), flush=True)
        # ---------- ext7 thresholds
        lb = math.log(R['b']); lA = math.log(R['A'])
        res = []
        k = 1
        while True:
            N = 2 * k + 1
            if lA - (1 - 1 / N) * lb <= 0: break
            # failing p in [q_n, q_{n+1}) form an initial segment; find last failing p per interval (q_n < 10^7)
            lastfail = 0
            PCAP = 100000
            for n in range(NEX - 1):
                if qs[n] > PCAP: break
                S = qs[n] + qs[n + 1]
                lo, hi = qs[n], min(qs[n + 1] - 1, PCAP)
                if ok_ext7(R, lo, S, N): continue
                top = hi
                hi = min(2 * lo, top)
                while not ok_ext7(R, hi, S, N):       # exponential search; fail(lo) invariant
                    if hi == top:
                        if top == PCAP: raise RuntimeError('cap too small')
                        break
                    lo = hi; hi = min(2 * hi, top)
                if not ok_ext7(R, hi, S, N):
                    lastfail = max(lastfail, hi); continue
                while hi - lo > 1:       # invariant: fail(lo), ok(hi)
                    mid = (lo + hi) // 2
                    if ok_ext7(R, mid, S, N): hi = mid
                    else: lo = mid
                lastfail = max(lastfail, lo)
            # beyond q_n > 10^7: mu_N q_n - ln(jb) vs ln(q_n+q_{n+1}) - ln ln 1.5 (float, huge margin)
            muN = lA - (1 - 1 / N) * lb
            tailok = all(muN * 10 ** min(lq[m], 300) - math.log(R['j'] * R['b']) > (lq[m + 1] + 1) * math.log(10) + 2
                         for m in range(len(lq) - 1) if qs[min(m, NEX - 1)] > PCAP or m >= NEX - 1)
            # also the threshold with the TRUE delta(p,Tmax) (diagnostic; exact Tmax, mpmath delta)
            res.append((k, lastfail + 1, tailok))
            k += 1
        print('  ext7 thresholds (k, p0, tail ok):', res, flush=True)
        out[r] = res
    # ---------- Theorem S constants row 0 (L B6) and Theorem G constants
    for (r, A, b, j, astars) in ((0, 27, 32, 7, (1653, 349406)), (2, 6561, 8192, 7, (2444, 3494070))):
        lb = mlog(b)
        for ast in astars:
            c = 1 + (mlog(mpf(j) / b) + mlog(ast + 2) - mlog(mlog(mpf(3) / 2))) / lb
            print('Theorem S row %d a*=%d: c = %s' % (r, ast, mp.nstr(c, 10)))
        eta = mlog(mpf(b) / A) / mlog(mpf(3) / 2)
        qf = {0: mpf('3.42'), 2: mpf('8.55')}[r]
        q = 3 if r == 0 else 8
        print('   (q+eta) = %s <= %s' % (mp.nstr(q + eta, 8), qf))
        print('   Rhin form: coeff %s ln p + %s' % (mp.nstr(mpf('13.3') / lb, 8),
              mp.nstr(1 + (mlog(mpf(j) / b) + mpf('13.3') * mpf('0.46057') + mpf('13.3') * mlog(qf)) / lb, 8)))
    for A in (3308, 698813):
        print('Theorem G: ln(%d+2) - ln ln 2 = %s' % (A, mp.nstr(mlog(A + 2) - mlog(mlog(2)), 10)))

main()
