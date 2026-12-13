# V2: CNT-a constants (B2 step 8(2)).
# integral primitive word => p <= Y* q^L + n^L ; L = floor(log_n(p/2)) => Y* >= q (p/2)^E, E = 1 + log_n(1/q)
# Y* <= (J/A) mu^D p/delta  =>  D >= [ (E-1) ln p - E ln 2 + ln(A q/J) + ln(delta) ] / ln mu
#   delta >= ln mu/((a*+2) p)  or  delta >= ln mu  (T <= Tmax-1)
import mpmath as mp
mp.mp.dps = 30
lmu = mp.log(mp.mpf(3) / 2)
cases = [
    ('row 0  0/1', 27, 32, 7, 2, mp.mpf(3) / 64, 1653),
    ('row 1  0/1', 27, 32, 6, 2, mp.mpf(3) / 64, 1653),
    ('row 2  0/1', 6561, 8192, 2016, 2, mp.mpf(3) / (2 * 8192), 2444),
    ('rows{0,1} (r,t), t in {0,1}', 27, 32, 7, 4, mp.mpf(3) / 32, 1653),
]
for name, A, b, J, n, q, astar in cases:
    E = 1 + mp.log(1 / q) / mp.log(n)
    base = -E * mp.log(2) + mp.log(A * q / J)
    a_cf = (E - 2) / lmu
    c_cf = (base + mp.log(lmu) - mp.log(astar + 2)) / lmu
    a_m = (E - 1) / lmu
    c_m = (base + mp.log(lmu)) / lmu
    print('%-30s E=%s  CF: D >= %s ln p %s   |  T<=Tmax-1: D >= %s ln p %s'
          % (name, mp.nstr(E, 6), mp.nstr(a_cf, 9), mp.nstr(c_cf, 8), mp.nstr(a_m, 9), mp.nstr(c_m, 8)))
# sanity: brute check of the step  "p <= Y* q^L + n^L at L=floor(log_n(p/2))  =>  Y* >= q (p/2)^E"
bad = 0
for name, A, b, J, n, q, astar in cases:
    E = 1 + mp.log(1 / q) / mp.log(n)
    for p in list(range(2, 5000)) + [10**k for k in range(4, 200)]:
        L = 0
        while n**(L + 1) <= mp.mpf(p) / 2: L += 1
        Ymin = (p - n**L) / q**L      # smallest Y* compatible with the counting inequality
        if Ymin < q * (mp.mpf(p) / 2)**E * (1 - mp.mpf(10)**-20): bad += 1
print('step check violations:', bad)
# unbounded letters exponent (rows 0,1): (b/2)^L with L = ln(p/2)/1.78
H = lambda x: -x * mp.log(x) - (1 - x) * mp.log(1 - x)
print('2.7*H(1/2.7) =', mp.nstr(2.7 * H(1 / mp.mpf(2.7)), 6), ' exponent ln16/1.78 =', mp.nstr(mp.log(16) / 1.78, 6),
      ' a(delta>=log mu) =', mp.nstr(mp.log(16) / 1.78 / lmu, 6), ' a(CF) =', mp.nstr((mp.log(16) / 1.78 - 1) / lmu, 6))
