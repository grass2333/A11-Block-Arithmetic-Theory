"""vv9_stmt.py -- V9: the literal finite statement of A4 at P = 33 / 2^32, plus robustness in t and Amax:
for 2 <= Q <= 65, 18 <= e <= 116: no convergent p/k (both CF expansions) of 3^Q/2^e with odd k, odd g,
g k <= Amax and g^2 k (2^e p - 3^Q k) < 2^{e-t}."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv9_leg import gen
for (Amax, t) in [(6500953, 16), (6500953, 15), (6500953, 14), (1 << 24, 16), (6500953, 12)]:
    c, n = gen(2, 65, 18, 116, Amax, t)
    print("Amax=%d t=%d: CF problems %d, candidates %d %s" % (Amax, t, n, len(c), sorted(set((x[0], x[1]) for x in c))[:12]))
    sys.stdout.flush()
