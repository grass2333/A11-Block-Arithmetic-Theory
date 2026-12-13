"""Segments (notes/SEG_segments.md): rigorous (mpmath.iv) constants of Theorem SEG, the unconditional m0(p)
table, P*(m), the Laurent tail, the effect of Lemma 0 (n- = 0), the corollary using only MIX(ii)
(every three-row word with p <= 22291 is nonintegral, notes/B_mixed_rows.md), the alternating
(2,0)/falling family, and Theorem SEG-B.
usage: python3 -B vs3_constants.py        mpmath
"""
import sys, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vs3_F import *
from mpmath import mp

PMIX = 22292          # MIX(ii): every cycle over rows {0,1,2} (any increases) has p >= 22292


def show(name, x):
    print('%-10s [%s, %s]' % (name, mpf(x.a), mpf(x.b)))


def m0_at(p, include_zero=False):
    """largest m with F(m, Lambda(p)) < p (F increasing in m)."""
    pv = iv.mpf(p)
    Lam = Lam_CF(pv)
    lo, hi = 1, 2
    while Fm(hi, C_of(hi, Lam), include_zero=include_zero) < pv.a:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Fm(mid, C_of(mid, Lam), include_zero=include_zero) < pv.a:
            lo = mid
        else:
            hi = mid
    return lo


def Pstar(m, include_zero=False):
    lo, hi = 1, 10 ** 30
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Fm(m, C_of(m, Lam_CF(iv.mpf(mid))), include_zero=include_zero) < mid:
            hi = mid
        else:
            lo = mid
    return hi


def FB(m, ell, p, corrected, Lam=None):
    """SEG-B bound, rigorous upper end.  corrected=True adds the all-rising-blocks term theta01*C_B'."""
    lnXi = iv.mpf('0.222') * ell + iv.log(iv.mpf('0.4878') * ell * (iv.mpf('8.5476') * ell + iv.mpf('2.5'))) \
        + iv.mpf('13.824')
    if Lam is None:
        Lam = Lam_CF(iv.mpf(p))
    CB = iv.log(2 * iv.mpf(m)) + lnXi + Lam
    CBp = CB + iv.mpf('7.18') * ell
    R = CBp * (iv.exp((m - 1) * w01) - 1)
    if corrected:
        R = R + CBp * th01
    v = m * (iv.mpf('1.585') * ell + (CB + R) / (5 * L2))
    return mpf(v.b)


def FB_slope(m):
    """d/dLambda of the corrected SEG-B bound: m (e^{(m-1) w01} + theta01)/ln 32 (Lambda enters C_B, C_B')."""
    return mpf((m * (iv.exp((m - 1) * w01) + th01) / (5 * L2)).b)


def main():
    print('--- basic constants')
    for n, v in (('g01', g01), ('g2', g2), ('|g21|', g21), ('g(0,1)', g01_1), ('theta01', th01),
                 ('theta2', th2), ('w01', w01), ('1/w01', 1 / w01), ('eta2', ETA2), ('Dmax', DMAX)):
        show(n, v)
    print('8 + eta2 < 8.5476:', (8 + ETA2).b < mpf('8.5476'))
    print('|g(0,1)| > |g21|:', (-g01_1).a > g21.b)
    print('Lambda bound for delta >= 1/2:', mpf((-iv.log(1 - iv.exp(iv.mpf(-0.5)))).b))
    for Cs in (5.85, 20, 50):
        v = w2(iv.mpf(Cs))
        print('w2(Cs=%s) = %s  < w01: %s' % (Cs, mpf(v.b), v.b < w01.a))
    print('theta2*(1+ln326.2/5.85) < theta01:', (th2 * (1 + LN326 / iv.mpf('5.85'))).b < th01.a)
    print('additive constant ln Dmax + ln 8.5476 + 14.074 + ln 5 =',
          mpf((iv.log(DMAX) + iv.log(iv.mpf('8.5476')) + iv.mpf('14.074') + L5).b))

    print('\n--- unconditional m0(p) table (Lambda via Theorem G(a)); "Lemma0" = whether n- = 0 is also < p at m0')
    tab = {12: 435, 13: 480, 15: 570, 20: 796, 30: 1248, 50: 2156, 100: 4435, 1000: 45619,
           10000: 457855, 150509: 6894382}
    for e in sorted(tab):
        p = iv.mpf(10) ** e
        Lam = Lam_CF(p)
        lo, hi = 2, 10 ** 7
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if Fm(mid, C_of(mid, Lam)) < p.a:
                lo = mid
            else:
                hi = mid
        z = Fsplit(C_of(lo, Lam), lo, 0, 0) < p.a
        print('  p=1e%-6d m0=%-8d stated=%-8d match=%s  (n-=0 bound also < p at m0: %s)  m0/ln p=%.4f'
              % (e, lo, tab[e], lo == tab[e], z, lo / (e * math.log(10))))
    pT = iv.mpf(10) ** 150509
    print('  CF range at p=1e150509: Q <= 8.5476e150509 < 10^150510.9:',
          (iv.log10(iv.mpf('8.5476')) + 150509).b < 150510.9)

    print('\n--- unconditional P*(m): least P with F(m,Lambda(P)) < P, and slope(m) < P* (n- >= 1, Lemma 0)')
    PS = {2: 13, 3: 22, 4: 31, 5: 40, 6: 50, 8: 73, 10: 98, 15: 175, 20: 277, 30: 585, 50: 2003,
          100: 29722, 200: 5355910, 300: 930979686, 400: 158934733686, 500: 26783361863616}
    for m in sorted(PS):
        P = Pstar(m)
        s = slope(m)
        ok = Fm(m, C_of(m, Lam_CF(iv.mpf(P)))) < P and not (Fm(m, C_of(m, Lam_CF(iv.mpf(P - 1)))) < P - 1)
        print('  m=%-4d P*=%-16d stated=%-16d match=%s slope=%.3e slope<P*:%s edge-ok:%s'
              % (m, P, PS[m], P == PS[m], s, s < P, ok))
    print('  without Lemma 0 (n- = 0 included): P*(m) for m = 2..5:', [Pstar(m, True) for m in range(2, 6)])
    m = 500
    LT = Lam_Laurent(pT)
    FT = Fm(m, C_of(m, LT), include_zero=True)
    Q = iv.mpf('8.5476') * pT
    dF = slope(m, include_zero=True) * mpf((56 * (iv.log(4 * Q) + iv.mpf('0.38')) / pT).b)
    print('  Laurent tail: p = 1e150509, Lambda <= %.5e, F(500) <= %.5e (log10 %.2f); dF/dp <= 10^%.1f < 1'
          % (LT.b, FT, math.log10(FT), float(mp.log10(dF))))

    print('\n--- corollary using MIX(ii) only: every cycle has p >= %d' % PMIX)
    mS = m0_at(PMIX)
    mSz = m0_at(PMIX, include_zero=True)
    Lam = Lam_CF(iv.mpf(PMIX))
    for mm in (mS - 1, mS, mS + 1):
        print('  m=%d: F(m, Lambda(%d)) <= %.6e  < P: %s' % (mm, PMIX, Fm(mm, C_of(mm, Lam)), Fm(mm, C_of(mm, Lam)) < PMIX))
    print('  m_mix = %d (n- = 0 also bounded up to %d); slope(m_mix) = %.4e < P: %s; P*(m_mix) = %d, P*(m_mix+1) = %d'
          % (mS, mSz, slope(mS), slope(mS) < PMIX, Pstar(mS), Pstar(mS + 1)))

    print('\n--- alternating (2,0)-run / falling segments (n2+ = n- = n, n01+ = 0) at p >= %d' % PMIX)
    n = 1
    while Fsplit(C_of(2 * (n + 1), Lam), 0, n + 1, n + 1) < PMIX:
        n += 1
    for nn in (n, n + 1):
        print('  n=%d (m=%d): F <= %.6e  < P: %s' % (nn, 2 * nn, Fsplit(C_of(2 * nn, Lam), 0, nn, nn),
                                                    Fsplit(C_of(2 * nn, Lam), 0, nn, nn) < PMIX))
    Cs = Cstar(C_of(2 * n, Lam))
    e = iv.exp(n * w2(Cs))
    sA = mpf((e * (1 / g01 + 1 / g21)).b)
    print('  slope bound (n=%d) <= %.4e < P: %s' % (n, sA, sA < PMIX))

    print('\n--- Theorem SEG-B (block powers, |v| <= ell), rigorous iv, with the all-rising correction; m0 = 1 means none')
    for ell in (1, 2, 5, 10, 20, 50, 100, 1000, 10000):
        res = []
        for P in (PMIX, 10 ** 20):
            mm = 1                      # 1 = no m >= 2 excluded
            while FB(mm + 1, ell, P, True) < P:
                mm += 1
            mu = 1
            while FB(mu + 1, ell, P, False) < P:
                mu += 1
            res.append((mm, mu, FB_slope(mm) < P))
        print('  ell=%-6d m0(p>=%d) = %d (uncorrected %d, slope<P: %s)   m0(1e20) = %d (uncorrected %d, slope<P: %s)'
              % (ell, PMIX, res[0][0], res[0][1], res[0][2], res[1][0], res[1][1], res[1][2]))
    FT = FB(720, 10000, None, True, Lam=LT)
    dF = FB_slope(720) * mpf((56 * (iv.log(4 * Q) + iv.mpf('0.38')) / pT).b)
    print('  Laurent tail: p = 1e150509, m = 720, ell = 10^4: bound <= %.4e (log10 %.1f); dF/dp <= 10^%.1f < 1'
          % (FT, math.log10(FT), float(mp.log10(dF))))
    print('  1.585*g2 <= 7.18*theta01:', (iv.mpf('1.585') * g2).b <= (iv.mpf('7.18') * th01).a,
          ' log2 3 <= 1.585:', LOG23.b <= 1.585, ' g2 <= 0.222:', g2.b <= 0.222,
          ' e^{g2 (ell-1)} <= e^{0.222 ell} iff ell <= g2/(g2 - 0.222) =', mpf((g2 / (g2 - iv.mpf('0.222'))).a))
    print('  0.3073 >= 2016/6561:', mpf(2016) / 6561 <= mpf('0.3073'), ' 0.4878 >= 0.3073/(1-1/e):',
          (iv.mpf('0.3073') / (1 - iv.exp(iv.mpf(-1)))).b <= mpf('0.4878'))
    print('  T_v bound: (g2*ell+1)/ln1.5 <= 0.5476 ell + 2.47 :',
          ((g2 + 1 / iv.mpf(10 ** 9)) / (L3 - L2)).b <= mpf('0.5476'), (1 / (L3 - L2)).b <= 2.47)


main()
