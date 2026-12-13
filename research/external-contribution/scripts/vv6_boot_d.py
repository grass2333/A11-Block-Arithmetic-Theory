import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vv6_boot as B
for (dlo, dhi) in ((B.LMU, math.inf), (0.1, B.LMU), (0.01, 0.1)):
    t = time.time()
    eps = min(dhi, B.LL2)
    G, hist = B.gstar(dlo, eps, ('R', 'L'), st=0.05, H0=55.0)
    Y1 = G * math.exp(dlo) / math.expm1(dlo) * (1 + 1e-9)
    print('delta in [%.6g, %.6g]: eps<=%.4g G* <= %.5f  Y1 <= %.5f  (%.0fs) iterates %s'
          % (dlo, dhi, eps, G, Y1, time.time() - t, ['%.4f' % x for x in hist]), flush=True)
