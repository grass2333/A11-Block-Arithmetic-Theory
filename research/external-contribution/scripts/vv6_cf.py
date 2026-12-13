# vv6_cf.py -- V6 independent rigorous CF of x = log2 3 and of eta01, eta2.
# Different log algorithm from L: Machin-type formulas
#   ln2 = 14 acoth31 + 10 acoth49 + 6 acoth161,  ln3 = 22 acoth31 + 16 acoth49 + 10 acoth161
#   (acoth k = (1/2) ln((k+1)/(k-1)); 16/15, 25/24, 81/80).
# acoth k = sum_{n>=0} 1/((2n+1) k^(2n+1)).  At scale 2^P: t_n = floor(2^P/k^(2n+1)) exactly (nested floors),
# u_n = t_n // (2n+1) satisfies E_n/(2n+1) - 2 < u_n <= E_n/(2n+1); stop at t_N = 0 (E_N < 1):
# tail sum_{n>=N} E_n/(2n+1) < E_N * k^2/(k^2-1) < 2.  So 2^P acoth k in [S, S + 2N + 2].
import sys, os, json, math, time

def acoth_bounds(k, P):
    t = (1 << P) // k
    k2 = k * k
    S = 0; n = 0
    while t:
        S += t // (2 * n + 1)
        n += 1
        t //= k2
    return S, S + 2 * n + 2

def common_cf(an, ad, bn, bd):
    out = []
    while ad > 0 and bd > 0:
        qa, ra = divmod(an, ad)
        qb, rb = divmod(bn, bd)
        if qa != qb or ra == 0 or rb == 0:
            break
        out.append(qa)
        an, ad, bn, bd = ad, ra, bd, rb
    return out

def log10_int(z):
    b = z.bit_length()
    if b < 1000:
        return math.log10(z)
    return (b - 64) * math.log10(2) + math.log10(z >> (b - 64))

def convs(a):
    # q_n (n>=0) with q_{-1}=0, q_0=1 ; returns list of log10 q_n and exact q for first nexact
    lq = []; qm, q = 0, 1
    lq.append(0.0)
    for i in range(1, len(a)):
        qm, q = q, a[i] * q + qm
        lq.append(log10_int(q))
    return lq

def main():
    P = int(sys.argv[1]); out = sys.argv[2]
    t0 = time.time()
    L31, U31 = acoth_bounds(31, P)
    L49, U49 = acoth_bounds(49, P)
    L161, U161 = acoth_bounds(161, P)
    l2lo = 14 * L31 + 10 * L49 + 6 * L161; l2hi = 14 * U31 + 10 * U49 + 6 * U161
    l3lo = 22 * L31 + 16 * L49 + 10 * L161; l3hi = 22 * U31 + 16 * U49 + 10 * U161
    print('series', round(time.time() - t0, 1), flush=True)
    # x in [l3lo/l2hi, l3hi/l2lo]
    xl = (l3lo, l2hi); xh = (l3hi, l2lo)
    res = {'P': P}
    ax = common_cf(xl[0], xl[1], xh[0], xh[1])[:-2]
    print('x cf', len(ax), round(time.time() - t0, 1), flush=True)
    res['x'] = ax
    for name, c, d in (('eta01', 5, 3), ('eta2', 13, 8)):
        # eta(N/M) = (cM - dN)/(N - M), decreasing in x
        lo = (c * xh[1] - d * xh[0], xh[0] - xh[1])
        hi = (c * xl[1] - d * xl[0], xl[0] - xl[1])
        a = common_cf(lo[0], lo[1], hi[0], hi[1])[:-2]
        res[name] = a
        print(name, len(a), round(time.time() - t0, 1), flush=True)
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    with open(out, 'w') as fh:
        json.dump(res, fh)
    print('done', round(time.time() - t0, 1))

if __name__ == '__main__':
    main()
